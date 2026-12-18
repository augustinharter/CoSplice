#!/usr/bin/env python3
"""Does the IGS have more than one place to cut?

A group I intron chooses its 5' splice site by pairing its IGS with the 5' exon
(the P1 helix).  Any other stretch of the exon that the same IGS can pair -- with
a U at the cut and a G.U wobble on it -- is a candidate *cryptic* splice site.
Cutting there would ligate the 3' exon onto the wrong place and give a dead
protein, which looks exactly like "no fluorescence".

Two measurements, not one:

  isolated  the duplex free energy of the IGS against each candidate window, so
            the designed site and its best rival can be compared on their own.
  in context  the base-pair probability of each register inside the folded ON
            state (Half A & mCherry & Half B), which is the one that counts:
            a rival site 300 nt from the anchor may be unreachable in practice.

    python3 cryptic_p1.py   ->  results/cryptic_p1.json
"""
from __future__ import annotations

import json
import os

import numpy as np
import RNA

import fold_and_score as fs
from constructs import INTRON
from sensors import build_rendr15, build_srau

OUT = "results/cryptic_p1.json"
PAIRS_OK = {("A", "U"), ("U", "A"), ("G", "C"), ("C", "G"), ("G", "U"), ("U", "G")}


def parts(c):
    ex5 = next(s.seq for s in c.half_a if s.role == "reporter5")
    k = max((n for n in range(3, 40) if ex5[-n:] == INTRON[:n]), default=0)
    exon = ex5[:len(ex5) - k]
    off = 0
    for seg in c.half_b:
        if seg.role == "igs":
            break
        off += len(seg.seq)
    return exon, off + 11, c.seq_b()[off + 11:off + 17]   # IGS = canonical 22..27


def candidates(exon, igs, min_bp=4):
    """Every cut with a G.U wobble on it and at least min_bp of P1."""
    out = []
    for cut in range(6, len(exon)):
        if {exon[cut], igs[0]} != {"G", "U"}:
            continue
        n = 0
        while (n < 8 and cut - n >= 0 and n < len(igs)
               and (exon[cut - n], igs[n]) in PAIRS_OK):
            n += 1
        if n >= min_bp:
            w = exon[max(0, cut - 11):cut + 1]
            out.append({"cut_nt": cut + 1, "bp": n, "exon": exon[cut - n + 1:cut + 1],
                        "dG": float(RNA.duplexfold(w, igs).energy),
                        "context": exon[max(0, cut - 9):cut + 7]})
    out.sort(key=lambda r: (-r["bp"], r["dG"]))
    return out


def in_context(c, exon, igs_off, cands, arm):
    """Base-pair probability of each candidate register in the folded ON state."""
    strands = [c.seq_a(), c.target, c.seq_b()]
    roles = ["a", "t", "b"]
    f = fs.fold_state(c, "AB_target", strands, strand_roles=roles)
    ba, bb = f.cut_points[0], f.cut_points[2]
    for r in cands:
        n, cut = r["bp"], r["cut_nt"] - 1
        ps = [float(f.P(ba + cut - m, bb + igs_off + m)) for m in range(n)]
        r["bpp"] = float(np.mean(ps))
        r["bpp_pairs"] = ps
    return f.mfe


def main():
    os.makedirs("results", exist_ok=True)
    res = {}
    for nm, c in (("SRau50", build_srau(50)), ("RENDR15", build_rendr15())):
        exon, igs_off, igs = parts(c)
        cands = candidates(exon, igs)
        mfe = in_context(c, exon, igs_off, cands, 50)
        designed = len(exon)
        for r in cands:
            r["designed"] = (r["cut_nt"] == designed)
        res[nm] = {"igs": igs, "exon_nt": designed, "mfe": mfe, "candidates": cands}
        print(f"== {nm}   IGS 5'-{igs}-3'   designed cut after nt {designed}")
        for r in cands[:6]:
            tag = "DESIGNED" if r["designed"] else "cryptic "
            print(f"   {tag} nt {r['cut_nt']:4d}  {r['bp']} bp  {r['exon']:8s} "
                  f"dG {r['dG']:6.2f}   in-context bpp {r['bpp']:.3f}   {r['context']}")
        best_c = next((r for r in cands if not r["designed"]), None)
        des = next(r for r in cands if r["designed"])
        if best_c:
            marg = best_c["dG"] - des["dG"]
            print(f"   margin over the best rival: {marg:+.2f} kcal/mol "
                  f"(~{np.exp(marg / 0.6163):.0f}x in favour of the designed site), "
                  f"and in context {des['bpp']:.3f} vs {best_c['bpp']:.3f}")
        print()
    json.dump(res, open(OUT, "w"), indent=1)
    print(f"wrote {OUT}")


if __name__ == "__main__":
    main()
