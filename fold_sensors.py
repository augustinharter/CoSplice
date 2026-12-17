#!/usr/bin/env python3
"""Fold the three sensing constructs (and the SRau50 arm-length series) with
ViennaRNA and score them in one common frame.  Writes results/sensors.pkl.

States folded per sensor
  A_alone     half A by itself            (is the guide free before it meets anything?)
  B_alone     half B by itself            (is the ribozyme core intact on its own?)
  AB          both halves, no target      -> the OFF state
  AB_target   both halves + target RNA    -> the ON state

Metrics, all in canonical 414-nt intron numbering
  core        mean base-pair probability over the 113 nested cryo-EM core pairs
  p2          P2 stem-loop reconstitution
  interf      mean probability that a core nucleotide pairs OUTSIDE the core
  grip_a/b    fraction of each antisense arm's bases paired to the target
  bridge      expected number of base pairs A<->target plus B<->target
  ab_direct   expected number of base pairs A<->B (half-to-half, no target)
  igs_avail   probability the IGS is NOT hijacked by something other than the exon
  f1          agreement of the MFE fold with the cryo-EM core (sens/PPV/F1)
"""
from __future__ import annotations

import os
import pickle
import sys
import time

import numpy as np

import fold_and_score as fs
from sensors import all_sensors

OUT = "results/sensors.pkl"


def guide_grip(fold, construct):
    """Per-arm: expected pairs to the target, and fraction of the arm engaged."""
    if fold.state != "AB_target":
        return {}
    sym = fold._sym()
    sidx = np.array([fold.concat2strand.get(k, -1) for k in range(fold.N + 1)])
    tgt_mask = sidx == 2
    out = {}
    for strand, half, key in (("a", construct.half_a, "a"), ("b", construct.half_b, "b")):
        base = fold.cut_points[0 if strand == "a" else 1]
        off = 0
        for s in half:
            if s.role == "guide":
                cols = [base + off + k for k in range(len(s.seq))]
                per = np.array([float(sym[c, tgt_mask].sum()) for c in cols])
                out[key] = {"len": len(s.seq),
                            "to_target": float(per.sum()),
                            "frac_to_target": float(per.mean()),
                            "frac_paired_any": float(np.mean(
                                [float(sym[c, 1:].sum()) for c in cols]))}
                break
            off += len(s.seq)
    return out


def bridging(fold):
    """Expected inter-strand pairs: A<->B, A<->target, B<->target."""
    sym = fold._sym()
    sidx = np.array([fold.concat2strand.get(k, -1) for k in range(fold.N + 1)])
    m = {i: sidx == i for i in (0, 1, 2)}
    g = lambda i, j: float(sym[np.ix_(m[i], m[j])].sum()) if m[i].any() and m[j].any() else 0.0
    return {"ab": g(0, 1), "at": g(0, 2), "bt": g(1, 2)}


def score(construct, folds):
    rows = {}
    for st, f in folds.items():
        if st == "target_alone":
            continue
        core = fs.metric_core_integrity(f)
        interf = fs.metric_interference(f)
        p1 = fs.metric_p1(f, construct)
        row = {
            "core": core["_overall"]["nested_mean_bpp"],
            "p2": core.get("P2", {}).get("mean_bpp", float("nan")),
            "p3": core.get("P3", {}).get("mean_bpp", float("nan")),
            "p4": core.get("P4", {}).get("mean_bpp", float("nan")),
            "p7": core.get("P7", {}).get("mean_bpp", float("nan")),
            "interf": interf["mean"],
            "interf_max": interf["max"],
            "igs_avail": p1.get("igs_available", float("nan")),
            "mfe": f.mfe, "efe": f.efe, "n": f.N,
            "track": interf["track"],
            "helices": {k: v["mean_bpp"] for k, v in core.items() if k != "_overall"},
        }
        row.update({f"bridge_{k}": v for k, v in bridging(f).items()})
        row.update(guide_grip(f, construct))
        # agreement with the cryo-EM core, from the MFE fold
        pred = fs.dotbracket_to_pairs(f.mfe_struct, f.concat2intron)
        _, nested, _ = fs._ref_pair_set()
        present = set(f.concat2intron.values())
        ref_in = {(i, j) for (i, j) in nested if i in present and j in present}
        row["agree"] = fs.metric_agreement(pred, ref_in)
        rows[st] = row
    return rows


def main():
    os.makedirs("results", exist_ok=True)
    sensors = all_sensors()
    want = sys.argv[1:] or list(sensors)
    cache = pickle.load(open(OUT, "rb")) if os.path.exists(OUT) else {}
    for name in want:
        if name in cache:
            print(f"[skip] {name} (cached)"); continue
        c = sensors[name]
        t0 = time.time()
        folds = {}
        for st, strands in c.states().items():
            if st == "target_alone":
                continue
            ts = time.time()
            folds[st] = fs.fold_state(c, st, strands)
            print(f"  {name:11s} {st:10s} N={folds[st].N:5d} "
                  f"mfe={folds[st].mfe:9.1f}  {time.time()-ts:5.1f}s", flush=True)
        cache[name] = {"rows": score(c, folds), "note": c.note,
                       "sites": getattr(c, "sites", None),
                       "lens": {"a": len(c.seq_a()), "b": len(c.seq_b()),
                                "target": len(c.target)},
                       "segments": {
                           "a": [(s.role, len(s.seq)) for s in c.half_a],
                           "b": [(s.role, len(s.seq)) for s in c.half_b]},
                       "mfe_struct": {st: f.mfe_struct for st, f in folds.items()},
                       "cut_points": {st: f.cut_points for st, f in folds.items()}}
        pickle.dump(cache, open(OUT, "wb"))
        print(f"[done] {name} in {time.time()-t0:.0f}s -> {OUT}", flush=True)


if __name__ == "__main__":
    main()
