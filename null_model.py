#!/usr/bin/env python3
"""Step 6 — random-payload null model: the base rate of interference.

The question Step 4 cannot answer alone: if Nina's GFP payload disturbs the
core, is that unusual, or does *any* payload of that length do it?  Without a
null, "the payload interferes" means nothing.

Three arms, for each reporter payload (Bla now; GFP when Nina's sequence is
supplied):
  1. random    — matched length and GC, no coding constraint (the base rate).
  2. synonymous — codon shuffles preserving the protein exactly (the design
                  space Nina can actually build in).
  3. dinuc     — Altschul-Erikson dinucleotide shuffles (composition vs order).

Plus a length sweep (random payload, 100-800 nt): how much of any effect is
length alone?  Longer payloads have more opportunity to pair into the core.

Per variant we recompute core integrity (a) and interference (b) on the
assembled AB state, holding the ribozyme core and the functional LALB clamp
fixed, varying only the payload.  Output: null distributions + the percentile /
z-score of the real construct (and Nina) against each arm.

Compute note: this sandbox has few cores; N defaults low so a demonstration run
finishes in minutes.  Pass --n 500 (and more cores) for the full null.  Results
are checkpointed to results/ so a partial run is still usable.
"""
from __future__ import annotations

import argparse
import csv
import os
import random
from multiprocessing import Pool

import numpy as np

import RNA
from constructs import (BLA, RZ5_RZ156, RZ3, SPLIT, RZ_SPAN, Segment, Construct,
                        _clamp_sense, revcomp)
import fold_and_score as fs

CODON_TABLE = {}  # filled below
SYN = {}          # amino acid -> list of codons


def _build_codon_tables():
    bases = "TCAG"
    aas = ("FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG")
    codons = [a + b + c for a in bases for b in bases for c in bases]
    for cod, aa in zip(codons, aas):
        CODON_TABLE[cod] = aa
        SYN.setdefault(aa, []).append(cod)


_build_codon_tables()


# --------------------------------------------------------------------------- #
# Payload shufflers (operate on DNA strings; split at the reporter splice site)
# --------------------------------------------------------------------------- #
def gc_fraction(s: str) -> float:
    return (s.count("G") + s.count("C")) / len(s)


def random_matched(seq: str, rng: random.Random) -> str:
    """Random sequence of the same length and (expected) GC content."""
    gc = gc_fraction(seq)
    out = []
    for _ in range(len(seq)):
        if rng.random() < gc:
            out.append(rng.choice("GC"))
        else:
            out.append(rng.choice("AT"))
    return "".join(out)


def synonymous_shuffle(seq: str, rng: random.Random) -> str:
    """Replace each codon with a random synonymous codon; protein preserved."""
    assert len(seq) % 3 == 0, "payload must be codon-aligned for synonymous arm"
    out = []
    for k in range(0, len(seq), 3):
        cod = seq[k : k + 3]
        aa = CODON_TABLE.get(cod, None)
        if aa is None or aa == "*":
            out.append(cod)
        else:
            out.append(rng.choice(SYN[aa]))
    return "".join(out)


def dinucleotide_shuffle(seq: str, rng: random.Random) -> str:
    """Altschul-Erikson dinucleotide-preserving shuffle (Eulerian-path method)."""
    # build edge lists
    nbrs = {b: [] for b in set(seq)}
    for a, b in zip(seq, seq[1:]):
        nbrs[a].append(b)
    last = seq[-1]
    # choose a random last-edge arborescence toward `last`
    for _ in range(100):
        intree = {last}
        nxt = {}
        ok = True
        for v in nbrs:
            if v == last:
                continue
            path = []
            u = v
            while u not in intree:
                path.append(u)
                u = rng.choice(nbrs[u])
            for w in path:
                intree.add(w)
                nxt[w] = u
                u = w
        # verify last-edges don't form a cycle (guaranteed by construction)
        edges = {v: list(nbrs[v]) for v in nbrs}
        # remove one occurrence of the chosen last edge from each v!=last
        try:
            for v, w in nxt.items():
                edges[v].remove(w)
        except ValueError:
            continue
        for v in edges:
            rng.shuffle(edges[v])
        for v, w in nxt.items():
            edges[v].append(w)
        # walk the Eulerian path from seq[0]
        res = [seq[0]]
        cur = seq[0]
        try:
            for _ in range(len(seq) - 1):
                nb = edges[cur].pop(0)
                res.append(nb)
                cur = nb
            return "".join(res)
        except IndexError:
            continue
    return seq  # fallback (rare)


SHUFFLERS = {"random": random_matched, "synonymous": synonymous_shuffle,
             "dinuc": dinucleotide_shuffle}


# --------------------------------------------------------------------------- #
# Variant construct + scoring
# --------------------------------------------------------------------------- #
def make_variant(payload_dna: str, split: int) -> Construct:
    """Assemble a construct whose reporter payload is `payload_dna`, split at
    `split`, with the fixed rz core and the functional LALB clamp."""
    rna = payload_dna.upper().replace("T", "U")
    rep5 = Segment("reporter5", rna[:split])
    rep3 = Segment("reporter3", rna[split:])
    a_tail = _clamp_sense("L")
    half_a = [rep5, Segment("rz5", RZ5_RZ156, intron_from=RZ_SPAN[0]),
              Segment("clamp", a_tail)]
    half_b = [Segment("clamp", revcomp(a_tail)),
              Segment("rz3", RZ3, intron_from=SPLIT[1]), rep3]
    return Construct("variant", half_a, half_b, note="null variant")


def score_variant(payload_dna: str, split: int) -> dict:
    c = make_variant(payload_dna, split)
    fold = fs.fold_state(c, "AB", c.states()["AB"])
    ci = fs.metric_core_integrity(fold)["_overall"]
    intf = fs.metric_interference(fold)
    p2 = fs.metric_p2(fold)
    return {"core_nested": ci["nested_mean_bpp"], "core_overall": ci["mean_bpp"],
            "interference_mean": intf["mean"], "interference_max": intf["max"],
            "p2_bpp": p2["mean_bpp"], "mfe": fold.mfe, "len": len(payload_dna)}


def _worker(args):
    arm, seed, payload, split = args
    rng = random.Random(seed)
    variant = SHUFFLERS[arm](payload, rng)
    r = score_variant(variant, split)
    r["arm"] = arm
    r["seed"] = seed
    return r


# --------------------------------------------------------------------------- #
PAYLOADS = {"Bla": (BLA, 156)}   # GFP added at runtime if Nina's seq is loaded


def run_arms(payload_name, payload, split, n, procs, outdir):
    jobs = []
    for arm in SHUFFLERS:
        if arm == "synonymous" and len(payload) % 3 != 0:
            continue
        for k in range(n):
            jobs.append((arm, hash((payload_name, arm, k)) & 0xFFFFFFFF, payload, split))
    path = os.path.join(outdir, f"null_{payload_name}.csv")
    rows = []
    with Pool(procs) as pool:
        for i, r in enumerate(pool.imap_unordered(_worker, jobs, chunksize=1)):
            r["payload"] = payload_name
            rows.append(r)
            if (i + 1) % 10 == 0:
                _write(path, rows)
                print(f"    {payload_name}: {i+1}/{len(jobs)}", flush=True)
    _write(path, rows)
    return rows


def length_sweep(lengths, reps, procs, outdir, split_frac=0.18):
    """Random payloads of varying length; interference vs length."""
    jobs = []
    base_gc = gc_fraction(BLA)
    for L in lengths:
        for k in range(reps):
            jobs.append(("random", hash(("sweep", L, k)) & 0xFFFFFFFF,
                         _rand_seq(L, base_gc, k), int(L * split_frac) // 3 * 3))
    path = os.path.join(outdir, "null_length_sweep.csv")
    rows = []
    with Pool(procs) as pool:
        for i, r in enumerate(pool.imap_unordered(_worker_fixed, jobs, chunksize=1)):
            rows.append(r)
            if (i + 1) % 10 == 0:
                _write(path, rows)
                print(f"    sweep: {i+1}/{len(jobs)}", flush=True)
    _write(path, rows)
    return rows


def _rand_seq(L, gc, seed):
    rng = random.Random(seed)
    return "".join(rng.choice("GC") if rng.random() < gc else rng.choice("AT")
                   for _ in range(L))


def _worker_fixed(args):
    arm, seed, payload, split = args
    r = score_variant(payload, split)   # payload already generated
    r["arm"] = "length_sweep"
    r["seed"] = seed
    return r


def _write(path, rows):
    if not rows:
        return
    keys = sorted({k for r in rows for k in r})
    with open(path, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=keys)
        w.writeheader()
        w.writerows(rows)


def summarize(rows, real_value, field="core_nested"):
    """Percentile and z-score of `real_value` against each arm's distribution."""
    out = {}
    arms = sorted({r["arm"] for r in rows})
    for arm in arms:
        vals = np.array([r[field] for r in rows if r["arm"] == arm and r[field] == r[field]])
        if len(vals) == 0:
            continue
        pct = float((vals < real_value).mean() * 100)
        z = float((real_value - vals.mean()) / (vals.std() + 1e-9))
        out[arm] = {"n": len(vals), "mean": float(vals.mean()), "std": float(vals.std()),
                    "real": real_value, "percentile": pct, "z": z}
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--n", type=int, default=60, help="variants per arm (full = 500)")
    ap.add_argument("--procs", type=int, default=max(1, os.cpu_count() - 1))
    ap.add_argument("--sweep-reps", type=int, default=20)
    ap.add_argument("--no-sweep", action="store_true")
    ap.add_argument("--outdir", default="results")
    args = ap.parse_args()
    os.makedirs(args.outdir, exist_ok=True)

    # pull the real construct's core value from the cached series, if present
    real = {}
    try:
        cache = fs.load_cache()
        real["Bla(LALB)"] = cache["constructs"]["LALB"]["states"]["AB"]["core_nested"]
    except Exception:
        pass

    # GFP payload if Nina supplied it
    from constructs import NINA_INPUT
    if NINA_INPUT.get("gfp_cds"):
        PAYLOADS["GFP"] = (NINA_INPUT["gfp_cds"].upper().replace("U", "T"),
                           NINA_INPUT.get("gfp_split", len(NINA_INPUT["gfp_cds"]) // 2))

    all_rows = {}
    for name, (payload, split) in PAYLOADS.items():
        print(f"  arm sweep for payload {name} (len {len(payload)}, split {split}), "
              f"n={args.n}/arm, procs={args.procs}")
        rows = run_arms(name, payload, split, args.n, args.procs, args.outdir)
        all_rows[name] = rows
        rv = real.get(f"{name}(LALB)")
        if rv is not None:
            print(f"    real {name} core_nested={rv:.3f}; position in each arm:")
            for arm, s in summarize(rows, rv).items():
                print(f"      {arm:11s} null mean={s['mean']:.3f}+/-{s['std']:.3f} "
                      f"-> real at {s['percentile']:.0f}th pct, z={s['z']:+.2f}")

    if not args.no_sweep:
        print("  length sweep (random payloads 100-800 nt):")
        lengths = [100, 200, 300, 400, 500, 600, 700, 800]
        sweep = length_sweep(lengths, args.sweep_reps, args.procs, args.outdir)
        by_len = {}
        for r in sweep:
            by_len.setdefault(r["len"], []).append(r["interference_mean"])
        print("    length  mean_interference  mean_core_nested")
        core_by_len = {}
        for r in sweep:
            core_by_len.setdefault(r["len"], []).append(r["core_nested"])
        for L in sorted(by_len):
            print(f"      {L:4d}    {np.mean(by_len[L]):.3f}             "
                  f"{np.nanmean(core_by_len[L]):.3f}")
    print("done. checkpoints in", args.outdir)


if __name__ == "__main__":
    main()
