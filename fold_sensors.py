#!/usr/bin/env python3
"""Fold the three sensing constructs (and the SRau50 arm-length series) with
ViennaRNA and score them in one common frame.  Writes results/sensors.pkl.

States folded per sensor
  A_alone     half A by itself            (is the guide free before it meets anything?)
  B_alone     half B by itself            (is the ribozyme core intact on its own?)
  AB          both halves, no target      -> the OFF state
  AB_target   both halves + target RNA    -> the ON state

STRAND ORDER.  The ON state is folded as A & target & B, not A & B & target.
The multi-strand model is nested: with the halves adjacent, the two
guide:target duplexes cross and only one of them can form, so the fold
reports an arbitrary winner and an artificially broken assembly.  Putting the
target between the halves makes the intended architecture representable.
Pass --legacy-order to reproduce the old (wrong) arrangement for comparison.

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
LEGACY_OUT = "results/sensors_legacy_order.pkl"


def state_strands(c, st, legacy=False):
    """(strands, roles) for a state. ON puts the target BETWEEN the halves."""
    a, b = c.seq_a(), c.seq_b()
    if st == "A_alone":
        return [a], ["a"]
    if st == "B_alone":
        return [b], ["b"]
    if st == "AB":
        return [a, b], ["a", "b"]
    if legacy:
        return [a, b, c.target], ["a", "b", "t"]
    return [a, c.target, b], ["a", "t", "b"]


def guide_grip(fold, construct, roles):
    """Per-arm: expected pairs to the target, and fraction of the arm engaged."""
    if fold.state != "AB_target" or "t" not in roles:
        return {}
    sym = fold._sym()
    sidx = np.array([fold.concat2strand.get(k, -1) for k in range(fold.N + 1)])
    tgt_mask = sidx == roles.index("t")
    out = {}
    for strand, half, key in (("a", construct.half_a, "a"), ("b", construct.half_b, "b")):
        base = fold.cut_points[roles.index(strand)]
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


def bridging(fold, roles):
    """Expected inter-strand pairs: A<->B, A<->target, B<->target."""
    sym = fold._sym()
    sidx = np.array([fold.concat2strand.get(k, -1) for k in range(fold.N + 1)])
    idx = {r: roles.index(r) for r in set(roles)}
    def g(r1, r2):
        if r1 not in idx or r2 not in idx:
            return 0.0
        m1, m2 = sidx == idx[r1], sidx == idx[r2]
        return float(sym[np.ix_(m1, m2)].sum()) if m1.any() and m2.any() else 0.0
    return {"ab": g("a", "b"), "at": g("a", "t"), "bt": g("b", "t")}


def score(construct, folds, roles_by_state):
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
        roles = roles_by_state[st]
        row.update({f"bridge_{k}": v for k, v in bridging(f, roles).items()})
        row.update(guide_grip(f, construct, roles))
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
    argv = [a for a in sys.argv[1:] if a != "--legacy-order"]
    legacy = "--legacy-order" in sys.argv
    out = LEGACY_OUT if legacy else OUT
    sensors = all_sensors()
    want = argv or list(sensors)
    cache = pickle.load(open(out, "rb")) if os.path.exists(out) else {}
    for name in want:
        if name in cache:
            print(f"[skip] {name} (cached)"); continue
        c = sensors[name]
        t0 = time.time()
        folds, roles_by_state = {}, {}
        for st in ("A_alone", "B_alone", "AB", "AB_target"):
            strands, roles = state_strands(c, st, legacy)
            roles_by_state[st] = roles
            ts = time.time()
            folds[st] = fs.fold_state(c, st, strands, strand_roles=roles)
            print(f"  {name:11s} {st:10s} N={folds[st].N:5d} "
                  f"mfe={folds[st].mfe:9.1f}  {time.time()-ts:5.1f}s", flush=True)
        cache[name] = {"rows": score(c, folds, roles_by_state), "note": c.note,
                       "order": "legacy A&B&T" if legacy else "A&T&B",
                       "sites": getattr(c, "sites", None),
                       "lens": {"a": len(c.seq_a()), "b": len(c.seq_b()),
                                "target": len(c.target)},
                       "segments": {
                           "a": [(s.role, len(s.seq)) for s in c.half_a],
                           "b": [(s.role, len(s.seq)) for s in c.half_b]},
                       "mfe_struct": {st: f.mfe_struct for st, f in folds.items()},
                       "cut_points": {st: f.cut_points for st, f in folds.items()}}
        pickle.dump(cache, open(out, "wb"))
        print(f"[done] {name} in {time.time()-t0:.0f}s -> {out}", flush=True)


if __name__ == "__main__":
    main()
