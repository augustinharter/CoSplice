#!/usr/bin/env python3
"""Why do the P4-P6 helices and P7 survive in the 2006 design but not in
RENDR / SRau50?

The helix comparison (helix_compare.py) shows the split already in *Half B on
its own*, before the target or the other half is anywhere near.  So the cause
is inside Half B.  Half B differs between the designs in three ways: the 3'
exon it carries (bla vs sfGFP), where the intron starts (44 vs 28), and
whether the IGS sits on this half.

Two tests, both on Half B alone:

  partners  for every ribozyme base in a lost helix, which segment of Half B
            its most likely partner is in.  If the 3' exon is eating the
            P4-P6 domain, that is where the partners go.
  swaps     rebuild Half B with the other design's 3' exon, and with no 3'
            exon at all.  If the helices come back, the exon is the cause.

    python3 helix_cause.py   ->  results/helix_cause.json
"""
from __future__ import annotations

import json
import os
from collections import Counter

import numpy as np

import fold_and_score as fs
from constructs import Construct, Segment
from sensors import build_cbc, build_rendr15, build_srau

OUT = "results/helix_cause.json"
LOST = ["P4", "H111_209", "H116_205", "H127_195", "H131_192", "H136_182",
        "H220_253", "P7"]


def seg_of(half, local):
    """Which segment of a half a local index falls in."""
    o = 0
    for s in half:
        if local < o + len(s.seq):
            return s.role
        o += len(s.seq)
    return "?"


def helices_of(c, half_b=None):
    """Fold Half B alone and return per-helix bpp plus the fold.

    A variant half is folded as its own Construct, so the intron coordinate map
    matches the strand that is actually handed to ViennaRNA.
    """
    if half_b is not None:
        c = Construct(c.name + "_var", [], list(half_b))
    b = "".join(s.seq for s in c.half_b)
    f = fs.fold_state(c, "B_alone", [b])
    core = fs.metric_core_integrity(f)
    return {k: v["mean_bpp"] for k, v in core.items() if k != "_overall"}, f, core


def partner_census(c, f):
    """For each ribozyme base in a lost helix, where does its partner sit?"""
    by_helix, _, _ = fs._ref_pair_set()
    i2c = f.intron2concat()
    sym = f._sym()
    out = {}
    for h in LOST:
        cols = sorted({i2c[i] for (i, j) in by_helix.get(h, [])
                       for i in (i, j) if i in i2c})
        cnt, unp = Counter(), 0.0
        for col in cols:
            row = np.asarray(sym[col]).ravel().copy()
            row[col] = 0
            tot = row.sum()
            if tot < 0.5:
                unp += 1
                continue
            best = int(np.argmax(row))
            cnt[seg_of(c.half_b, best - f.cut_points[0])] += 1
        out[h] = {"partners": dict(cnt), "mostly_unpaired": unp, "n": len(cols)}
    return out


def main():
    os.makedirs("results", exist_ok=True)
    cbc, ren, sra = build_cbc(200), build_rendr15(), build_srau(50)
    bla3 = next(s.seq for s in cbc.half_b if s.role == "reporter3")
    gfp3 = next(s.seq for s in sra.half_b if s.role == "reporter3")

    def variant(c, exon):
        """Half B with its 3' exon replaced (None removes it)."""
        out = []
        for s in c.half_b:
            if s.role == "reporter3":
                if exon is None:
                    continue
                out.append(Segment("reporter3", exon))
            else:
                out.append(s)
        return out

    cases = [
        ("CBC200  Half B as built (bla 3' exon)", cbc, None, "same"),
        ("CBC200  with sfGFP 3' exon instead", cbc, gfp3, "swap"),
        ("CBC200  with no 3' exon at all", cbc, "drop", "none"),
        ("SRau50  Half B as built (sfGFP 3' exon)", sra, None, "same"),
        ("SRau50  with bla 3' exon instead", sra, bla3, "swap"),
        ("SRau50  with no 3' exon at all", sra, "drop", "none"),
        ("RENDR15 Half B as built (sfGFP 3' exon)", ren, None, "same"),
        ("RENDR15 with no 3' exon at all", ren, "drop", "none"),
    ]
    res = {"lost": LOST, "cases": []}
    for label, c, exon, kind in cases:
        hb = None if exon is None else variant(c, None if exon == "drop" else exon)
        hel, f, core = helices_of(c, hb)
        row = {"label": label, "construct": c.name, "kind": kind,
               "helices": {h: float(hel.get(h, np.nan)) for h in LOST},
               "overall": float(core["_overall"]["nested_mean_bpp"]),
               "len": f.N}
        if hb is None:
            row["partners"] = partner_census(c, f)
        res["cases"].append(row)
        print(f"{label:44s} n={f.N:5d} overall={row['overall']:.3f}  " +
              " ".join(f"{h}={row['helices'][h]:.2f}" for h in LOST), flush=True)

    json.dump(res, open(OUT, "w"), indent=1)
    print(f"\nwrote {OUT}")
    for row in res["cases"]:
        if "partners" in row:
            print(f"\n{row['label']} -- where the lost helices' bases go instead")
            for h, v in row["partners"].items():
                print(f"   {h:>9s}  n={v['n']:3d}  unpaired={v['mostly_unpaired']:.0f}  "
                      f"{v['partners']}")


if __name__ == "__main__":
    main()
