#!/usr/bin/env python3
"""Fold the isolated ribozyme with RhoFold+ and score it against the cryo-EM map.

Everything else in this project is secondary structure: which bases pair which.
This step asks a different question -- does a modern deep-learning *3D* model
get the fold of this ribozyme right?  It is the same yardstick used throughout,
PDB 7EZ0, but now in three dimensions.

  stage 1   pull chain N of 7EZ0 (canonical intron 22-408, 387 nt, no gaps) and
            write its sequence out as the input FASTA.
  stage 2   RhoFold+ (ml4bio/RhoFold, single-sequence mode) predicts a model.
  stage 3   superpose the prediction on the cryo-EM chain over C1' atoms
            (Kabsch), and report RMSD, RNA TM-score, per-residue deviation,
            a per-helix breakdown, and how the predicted secondary structure
            compares with the experimental one.

    python3 rhofold_compare.py --prepare          # stage 1
    python3 rhofold_compare.py --score <out_dir>  # stage 3
"""
from __future__ import annotations

import argparse
import json
import os

import numpy as np

from constructs import INTRON, V01416_OFFSET

CIF = "refs/7EZ0.cif"
OUTDIR = "results/rhofold"
SPAN = (22, 408)            # the residues 7EZ0 resolves, canonical numbering


# --------------------------------------------------------------------------- #
# the cryo-EM chain
# --------------------------------------------------------------------------- #
def read_cif(path=CIF, asym="A"):
    """{canonical residue number: {atom name: (x, y, z)}}, plus the sequence."""
    hdr, rows, inloop = [], [], False
    for line in open(path):
        if line.startswith("_atom_site."):
            hdr.append(line.strip().split(".", 1)[1])
            inloop = True
            continue
        if inloop:
            if line.startswith("#"):
                break
            rows.append(line.split())
    I = {k: i for i, k in enumerate(hdr)}
    res: dict[int, dict[str, tuple]] = {}
    name: dict[int, str] = {}
    for r in rows:
        if r[I["label_asym_id"]] != asym or r[I["group_PDB"]] != "ATOM":
            continue
        n = int(r[I["auth_seq_id"]])
        res.setdefault(n, {})[r[I["label_atom_id"]].strip('"')] = (
            float(r[I["Cartn_x"]]), float(r[I["Cartn_y"]]), float(r[I["Cartn_z"]]))
        name[n] = r[I["label_comp_id"]]
    return res, name


def cryoem_sequence():
    res, name = read_cif()
    lo, hi = SPAN
    ks = [k for k in sorted(res) if lo <= k <= hi]
    assert ks == list(range(lo, hi + 1)), "the modelled span has gaps"
    seq = "".join(name[k] for k in ks)
    ref = INTRON[lo - V01416_OFFSET - 1: hi - V01416_OFFSET]
    assert seq == ref, "cryo-EM sequence does not match the canonical intron"
    return seq, ks, res


def prepare():
    os.makedirs(OUTDIR, exist_ok=True)
    seq, ks, _ = cryoem_sequence()
    fa = f"{OUTDIR}/ribozyme.fasta"
    with open(fa, "w") as fh:
        fh.write(f">tetrahymena_intron_{SPAN[0]}_{SPAN[1]}\n{seq}\n")
    print(f"{len(seq)} nt, canonical {SPAN[0]}-{SPAN[1]}  ->  {fa}")
    return fa


# --------------------------------------------------------------------------- #
# superposition and scoring
# --------------------------------------------------------------------------- #
def kabsch(P, Q):
    """Rotation+translation taking P onto Q (both n x 3)."""
    pc, qc = P.mean(0), Q.mean(0)
    H = (P - pc).T @ (Q - qc)
    U, _, Vt = np.linalg.svd(H)
    d = np.sign(np.linalg.det(Vt.T @ U.T))
    R = Vt.T @ np.diag([1.0, 1.0, d]) @ U.T
    return R, qc - R @ pc


def _d0(L):
    """RNA TM-score normalisation length (Zhang's RNA-align)."""
    return max(0.6 * np.sqrt(max(L - 0.5, 0.0)) - 2.5, 0.3)


def tm_from_dev(dev, L):
    d0 = _d0(L)
    return float(np.sum(1.0 / (1.0 + (dev / d0) ** 2)) / L)


def tm_superpose(P, Q, seeds=(1, 2, 4, 8, 16)):
    """Superposition that maximises the TM-score, TM-align style.

    A plain least-squares fit over all atoms is dragged around by the few
    nucleotides a failed prediction throws far away, so it understates how much
    of the fold is right.  This searches seed fragments instead, grows each by
    keeping whatever falls inside a distance cutoff, and reports the best.
    """
    n = len(P)
    d0 = _d0(n)
    best = (-1.0, None, None, None)
    for frac in seeds:
        L0 = max(n // frac, 4)
        for start in range(0, n - L0 + 1, max(L0 // 2, 1)):
            idx = np.arange(start, start + L0)
            for cut in (d0 + 1.0, d0 + 3.0, d0 + 6.0):
                sel = idx
                for _ in range(20):
                    if len(sel) < 4:
                        break
                    R, t = kabsch(P[sel], Q[sel])
                    dev = np.linalg.norm((R @ P.T).T + t - Q, axis=1)
                    new = np.where(dev < cut)[0]
                    if len(new) < 4 or (len(new) == len(sel)
                                        and np.array_equal(new, sel)):
                        break
                    sel = new
                if len(sel) < 4:
                    continue
                R, t = kabsch(P[sel], Q[sel])
                dev = np.linalg.norm((R @ P.T).T + t - Q, axis=1)
                tm = tm_from_dev(dev, n)
                if tm > best[0]:
                    best = (tm, R, t, dev)
    if best[1] is None:
        R, t = kabsch(P, Q)
        dev = np.linalg.norm((R @ P.T).T + t - Q, axis=1)
        return tm_from_dev(dev, n), R, t, dev
    return best


def unplaced(coords, max_link=9.0):
    """Residues whose chain links to BOTH neighbours are impossible.

    A real RNA has ~6 A between consecutive C1' atoms.  When a prediction fails
    it usually throws a handful of nucleotides to absurd coordinates; those are
    not 'wrong by X angstrom', they are simply not placed.
    """
    ks = sorted(coords)
    P = np.array([coords[k] for k in ks])
    d = np.linalg.norm(P[:-1] - P[1:], axis=1)
    out = []
    for i, k in enumerate(ks):
        links = [x for x in (d[i - 1] if i else None, d[i] if i < len(d) else None)
                 if x is not None]
        if links and min(links) > max_link:
            out.append(k)
    return out


def radius_of_gyration(P):
    P = np.asarray(P)
    return float(np.sqrt(((P - P.mean(0)) ** 2).sum(1).mean()))


def read_pdb_c1(path):
    """{residue number: {atom: xyz}} from a predicted PDB."""
    res = {}
    for line in open(path):
        if not line.startswith("ATOM"):
            continue
        n = int(line[22:26])
        a = line[12:16].strip()
        res.setdefault(n, {})[a] = (float(line[30:38]), float(line[38:46]),
                                    float(line[46:54]))
    return res


def read_ct(path):
    """Base pairs from a .ct file, as 1-based (i, j) with i < j."""
    pairs = set()
    with open(path) as fh:
        next(fh)
        for line in fh:
            f = line.split()
            if len(f) < 6:
                continue
            i, j = int(f[0]), int(f[4])
            if j and i < j:
                pairs.add((i, j))
    return pairs


def score(out_dir, span=SPAN, tag=None, write_viewer=True):
    seq, ks, cryo = cryoem_sequence()
    lo = span[0]
    sub = [k for k in ks if span[0] <= k <= span[1]]
    pdb = f"{out_dir}/relaxed_1000_model.pdb"
    if not os.path.exists(pdb):
        pdb = f"{out_dir}/unrelaxed_model.pdb"
    pred = read_pdb_c1(pdb)

    common = [k for k in sub if (k - lo + 1) in pred
              and "C1'" in pred[k - lo + 1] and "C1'" in cryo[k]]
    P = np.array([pred[k - lo + 1]["C1'"] for k in common])
    Q = np.array([cryo[k]["C1'"] for k in common])

    broken = unplaced({k: pred[k - lo + 1]["C1'"] for k in common})
    tm, R, t, dev = tm_superpose(P, Q)
    core = dev < 10.0

    npz = f"{out_dir}/results.npz"
    conf = None
    if os.path.exists(npz):
        z = np.load(npz)
        if "plddt" in z:
            conf = np.asarray(z["plddt"]).ravel()

    res = {
        "tag": tag or os.path.basename(out_dir),
        "n_residues": len(common),
        "span": list(span),
        "pdb": os.path.basename(pdb),
        "rmsd_all": float(np.sqrt((dev ** 2).mean())),
        "rmsd_core": float(np.sqrt((dev[core] ** 2).mean())) if core.any() else None,
        "n_core": int(core.sum()),
        "tm_score": float(tm),
        "median_dev": float(np.median(dev)),
        "frac_within_5A": float((dev < 5).mean()),
        "frac_within_10A": float((dev < 10).mean()),
        "n_unplaced": len(broken),
        "unplaced": broken[:60],
        "rg_cryoem": radius_of_gyration(Q),
        "rg_pred": radius_of_gyration(P),
        "per_residue": {int(k): float(d) for k, d in zip(common, dev)},
    }
    if conf is not None and len(conf) >= len(common):
        res["plddt_mean"] = float(np.mean(conf[:len(common)]))
        res["plddt"] = {int(k): float(conf[i]) for i, k in enumerate(common)}

    ct = f"{out_dir}/ss.ct"
    if os.path.exists(ct):
        from reference_structure import build_reference
        ref = build_reference()
        exp = {(p.i, p.j) for p in ref.nested
               if span[0] <= p.i <= span[1] and span[0] <= p.j <= span[1]}
        got = {(i + lo - 1, j + lo - 1) for i, j in read_ct(ct)}
        tp = len(exp & got)
        pr = tp / len(got) if got else 0.0
        rc = tp / len(exp) if exp else 0.0
        res["ss"] = {"n_pred": len(got), "n_exp": len(exp), "tp": tp,
                     "precision": pr, "recall": rc,
                     "f1": 2 * pr * rc / (pr + rc) if pr + rc else 0.0}
        res["helices"] = []
        for h in ref.helices:
            pos = [q for q in sorted(h.positions()) if q in res["per_residue"]]
            if not pos:
                continue
            hp = {(p.i, p.j) for p in h.pairs}
            res["helices"].append({
                "name": h.name, "n_pairs": len(hp),
                "recovered": len(hp & got),
                "median_dev": float(np.median([res["per_residue"][q] for q in pos])),
            })

    os.makedirs(OUTDIR, exist_ok=True)
    name = f"{OUTDIR}/compare{'' if tag is None else '_' + tag}.json"
    json.dump(res, open(name, "w"), indent=1)

    if write_viewer:
        # backbone only: the viewer draws a trace, and a full-atom model would
        # add megabytes to the report for nothing.
        keep = ("P", "C1'", "C4'", "O3'")
        suffix = "" if tag is None else "_" + tag
        # the nucleotides the model threw hundreds of angstrom away are left out
        # of the picture: keeping them makes the viewer zoom out to nothing.
        drop = set(broken)
        with open(f"{OUTDIR}/pred_fit{suffix}.pdb", "w") as fh:
            for k in sorted(pred):
                n = k + lo - 1
                if not (span[0] <= n <= span[1]) or n in drop:
                    continue
                for at in keep:
                    if at not in pred[k]:
                        continue
                    v = R @ np.array(pred[k][at]) + t
                    fh.write(_pdb_line(at, INTRON[n - V01416_OFFSET - 1], n, v))
        if not os.path.exists(f"{OUTDIR}/cryoem.pdb"):
            with open(f"{OUTDIR}/cryoem.pdb", "w") as fh:
                for k in ks:
                    for at in keep:
                        if at in cryo[k]:
                            fh.write(_pdb_line(at, INTRON[k - V01416_OFFSET - 1],
                                               k, np.array(cryo[k][at])))

    print(f"  {res['tag']}: {res['n_residues']} nt")
    print(f"    TM-score (RNA)    {res['tm_score']:.3f}")
    print(f"    RMSD, all         {res['rmsd_all']:.1f} A")
    print(f"    median deviation  {res['median_dev']:.1f} A")
    print(f"    within 5 / 10 A   {res['frac_within_5A']*100:.0f}% / "
          f"{res['frac_within_10A']*100:.0f}%")
    print(f"    nucleotides not placed at all   {res['n_unplaced']}")
    print(f"    radius of gyration  pred {res['rg_pred']:.1f} A vs "
          f"real {res['rg_cryoem']:.1f} A")
    if "plddt_mean" in res:
        print(f"    RhoFold's own confidence (pLDDT)  {res['plddt_mean']:.2f}")
    if "ss" in res:
        s_ = res["ss"]
        print(f"    2D vs cryo-EM     P {s_['precision']:.2f}  R {s_['recall']:.2f}"
              f"  F1 {s_['f1']:.2f}  ({s_['tp']}/{s_['n_exp']} pairs)")
    return res


_SER = [0]


def _pdb_line(atom, base, resi, v):
    _SER[0] += 1
    nm = atom if len(atom) >= 4 else f" {atom:<3s}"
    return (f"ATOM  {_SER[0]%100000:5d} {nm:<4s} {base:>3s} A{resi:4d}    "
            f"{v[0]:8.3f}{v[1]:8.3f}{v[2]:8.3f}  1.00  0.00\n")


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--prepare", action="store_true")
    ap.add_argument("--score", metavar="OUT_DIR")
    ap.add_argument("--span", nargs=2, type=int, default=None)
    ap.add_argument("--tag", default=None)
    ap.add_argument("--no-viewer", action="store_true")
    a = ap.parse_args()
    if a.prepare:
        prepare()
    if a.score:
        score(a.score, tuple(a.span) if a.span else SPAN, a.tag,
              write_viewer=not a.no_viewer)
