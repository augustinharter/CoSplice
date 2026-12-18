#!/usr/bin/env python3
"""Helix-by-helix comparison of the three designs against the cryo-EM structure.

The ON-state heatmap shows helices that form in one design and not another.
This asks what those differences mean, by adding the two controls the heatmap
was missing:

  bare        the Tetrahymena intron folded entirely on its own, nothing else
              in the tube.  This is the best ViennaRNA can do on this molecule,
              so a cryo-EM helix that is absent here is a limit of the model,
              not a fault of any design.
  B alone     each sensor's Half B folded on its own (the half that carries the
              ribozyme), i.e. before the target or the other half is involved.

Every helix named here is present in the cryo-EM structure (7EZ0 / 7EZ2); the
names come from that structure.  So the question is never "is the helix real",
only "does the model reproduce it, and does reproducing it track whether the
sensor works".

    python3 helix_compare.py   ->  results/helix_compare.json
"""
from __future__ import annotations

import json
import os
import pickle

import numpy as np

import fold_and_score as fs
from constructs import Construct, RZ_SPAN, Segment, icanon

OUT = "results/helix_compare.json"
# does the construct splice in the lab?
WORKS = {"CBC60": "no", "CBC110": "yes", "CBC200": "yes",
         "RENDR15": "yes", "SRau50": "no", "SRau50_110": "no", "SRau50_200": "no"}


def bare_helices():
    """The intron on its own: the model's own ceiling, helix by helix."""
    seq = icanon(*RZ_SPAN)
    c = Construct("bare", [Segment("rz3", seq, intron_from=RZ_SPAN[0])], [])
    f = fs.fold_state(c, "A_alone", [seq])
    core = fs.metric_core_integrity(f)
    return ({k: v["mean_bpp"] for k, v in core.items() if k != "_overall"},
            core["_overall"]["nested_mean_bpp"])


def main():
    d = pickle.load(open("results/sensors.pkl", "rb"))
    bare, bare_overall = bare_helices()
    ks = ["CBC60", "CBC110", "CBC200", "RENDR15", "SRau50"]
    hel = [h for h in bare if not np.isnan(bare[h])]

    on = {k: d[k]["rows"]["AB_target"]["helices"] for k in ks}
    alone = {k: d[k]["rows"]["B_alone"]["helices"] for k in ks}

    rows = []
    for h in hel:
        v_on = {k: float(on[k].get(h, np.nan)) for k in ks}
        v_al = {k: float(alone[k].get(h, np.nan)) for k in ks}
        b = float(bare[h])
        yes = [v_on[k] for k in ks if WORKS[k] == "yes"]
        no = [v_on[k] for k in ks if WORKS[k] == "no"]
        if b < 0.5 and max(v_on.values()) < 0.5:
            verdict = "model never forms it"
        elif min(v_on.values()) >= 0.5:
            verdict = "forms in every design"
        elif min(yes) >= 0.5 and max(no) < 0.5:
            verdict = "tracks working designs"
        elif max(yes) < 0.5 and min(no) >= 0.5:
            verdict = "tracks broken designs"
        else:
            verdict = "splits the designs, not the outcome"
        rows.append({"helix": h, "bare": b, "on": v_on, "b_alone": v_al,
                     "verdict": verdict})

    out = {"bare_overall": bare_overall, "works": WORKS, "sensors": ks, "rows": rows}
    os.makedirs("results", exist_ok=True)
    json.dump(out, open(OUT, "w"), indent=1)

    w = max(len(r["helix"]) for r in rows)
    print(f"bare ribozyme, nested mean bpp = {bare_overall:.3f}\n")
    print(f"{'helix':>{w}s} {'bare':>5s} " +
          " ".join(f"{k:>8s}" for k in ks) + "   verdict")
    for r in rows:
        print(f"{r['helix']:>{w}s} {r['bare']:5.2f} " +
              " ".join(f"{r['on'][k]:8.2f}" for k in ks) + f"   {r['verdict']}")
    print()
    from collections import Counter
    for v, n in Counter(r["verdict"] for r in rows).most_common():
        print(f"  {n:2d}  {v}")
    print(f"\nwrote {OUT}")


if __name__ == "__main__":
    main()
