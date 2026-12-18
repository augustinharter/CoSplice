#!/usr/bin/env python3
"""Why does RENDR15's P1 not form in the model?

P1 scores 0.038 in the RENDR15 ON state and 0.994 in SRau50's, which is the
wrong way round: RENDR15 is the published, working sensor.  This script finds
the cause by knocking pieces out one at a time and refolding.

Three suspects, in the order they were tested:

  the exon's near-repeat   the grafted sfGFP carries GUGACC at nt 184-189 and
                           the designed P1 target CUGACCU at 193-199, so the
                           IGS has two places to read.  Rewritten silently
                           (Val-Thr GUG ACC -> GUA ACA), which cannot change
                           the protein.
  the P1 loop              P1_loop_03 sits immediately 5' of the IGS on the
                           same molecule.  Deleted.
  both

    python3 p1_why.py   ->  results/p1_why.json
"""
from __future__ import annotations

import json
import os

import numpy as np
import RNA

import fold_and_score as fs
from constructs import Construct, Segment
from guide_sweep import p1_anchor, p1_concat, splice_site
from sensors import build_rendr15, build_srau

OUT = "results/p1_why.json"
LOOP_NT = 11                      # P1_loop_03 is 11 nt, then the 6-nt IGS
DECOY = (183, 189, "GUAACA")      # exon slice to rewrite, and the silent codons


def offs(half, role):
    o = 0
    for s in half:
        if s.role == role:
            return o
        o += len(s.seq)
    raise KeyError(role)


def variant(c, exon=None, drop_loop=0):
    """The same construct with the 5' exon replaced and/or the P1 loop removed."""
    a = [Segment(s.role, exon if (exon and s.role == "reporter5") else s.seq)
         for s in c.half_a]
    b = [Segment(s.role, s.seq[drop_loop:] if s.role == "igs" else s.seq)
         for s in c.half_b]
    v = Construct(c.name + "_var", a, b)
    v.target = c.target
    return v


def seg_of(half, local):
    o = 0
    for s in half:
        if local < o + len(s.seq):
            return f"{s.role}[{local - o}]"
        o += len(s.seq)
    return "?"


def measure(name, v, census=False):
    """P1, the splice site, and optionally who holds each P1 base instead."""
    anchor = p1_anchor(v)
    assert anchor is not None, name
    j, i, n = anchor
    u, _ = splice_site(v)
    roles = ["a", "t", "b"]
    f = fs.fold_state(v, "AB_target", [v.seq_a(), v.target, v.seq_b()],
                      strand_roles=roles)
    ba, bt, bb = f.cut_points
    sym = f._sym()
    p1 = float(np.mean([f.P(*p) for p in p1_concat(v, f, anchor, roles)]))
    oA = offs(v.half_a, "reporter5")
    col = ba + oA + u
    row = np.asarray(sym[col]).ravel().copy()
    row[col] = 0.0
    out = {"label": name, "bp": n, "p1": p1, "splice_paired": float(row.sum())}

    if census:
        sidx = np.array([f.concat2strand.get(q, -1) for q in range(f.N + 1)])
        bases = [ba, bt, bb]
        oB = offs(v.half_b, "igs")

        def top(c0, k=3):
            r = np.asarray(sym[c0]).ravel().copy()
            r[c0] = 0.0
            hits = []
            for q in np.argsort(r)[::-1][:k]:
                if r[q] < 0.02:
                    break
                st = int(sidx[q])
                who = roles[st]
                loc = int(q) - bases[st]
                where = (seg_of(v.half_a, loc) if who == "a" else
                         seg_of(v.half_b, loc) if who == "b" else f"target[{loc}]")
                hits.append({"where": where, "p": float(r[q])})
            return {"paired": float(r.sum()), "partners": hits}

        ex = next(s.seq for s in v.half_a if s.role == "reporter5")
        B = v.seq_b()
        out["exon_census"] = [dict(base=ex[j + m], pos=j + m,
                                   **top(ba + oA + j + m)) for m in range(n)]
        out["igs_census"] = [dict(base=B[oB + i + m], pos=i + m,
                                  **top(bb + oB + i + m)) for m in range(n)]
    print(f"  {name:38s} P1 {p1:.3f}   splice site paired {out['splice_paired']:.2f}",
          flush=True)
    return out


def main():
    os.makedirs("results", exist_ok=True)
    res = {}

    c = build_rendr15()
    ex = next(s.seq for s in c.half_a if s.role == "reporter5")
    lo, hi, new = DECOY
    mut = ex[:lo] + new + ex[hi:]
    assert len(mut) == len(ex)

    igs = next(s.seq for s in c.half_b if s.role == "igs")
    res["parts"] = {
        "igs": igs[LOOP_NT:LOOP_NT + 6],
        "p1_loop": igs[:LOOP_NT],
        "exon_tail": ex[-20:],
        "designed_site": ex[-6:],
        "decoy_site": ex[lo:hi],
        "decoy_rewritten": new,
        "dG_designed": float(RNA.duplexfold(ex[-6:], igs[LOOP_NT:LOOP_NT + 6]).energy),
        "dG_decoy": float(RNA.duplexfold(ex[lo:hi], igs[LOOP_NT:LOOP_NT + 6]).energy),
        "dG_loop_vs_site": float(RNA.duplexfold(ex[-6:], igs[:LOOP_NT]).energy),
    }

    print("RENDR15, ON state:")
    res["RENDR15"] = [
        measure("as built", c, census=True),
        measure("5′ exon's near-repeat rewritten silently", variant(c, exon=mut)),
        measure("P1 loop deleted", variant(c, drop_loop=LOOP_NT), census=True),
        measure("both", variant(c, exon=mut, drop_loop=LOOP_NT)),
    ]
    print("SRau50, ON state (the control):")
    s = build_srau(50)
    res["SRau50"] = [
        measure("as built", s),
        measure("P1 loop deleted", variant(s, drop_loop=LOOP_NT)),
    ]
    json.dump(res, open(OUT, "w"), indent=1)
    print(f"\nwrote {OUT}")


if __name__ == "__main__":
    main()
