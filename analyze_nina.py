#!/usr/bin/env python3
"""Place Nina's SRau50 construct on the validated 2006 yardstick.

Nina's design (parsed in constructs.build_nina) is a trans-splicing sensor with
an INTACT ribozyme on Half B, split sfGFP across the two exons, and two antisense
guides that bind adjacent sites on the mCherry target to co-localise the halves:

  Half A : [sfGFP 5' exon]-[guide A -> mCherry]
  Half B : [guide B -> mCherry]-[IGS]-[ribozyme 27-414]-[sfGFP 3' exon]

So the questions differ slightly from the 2006 clamp series:
  (1) does the ribozyme core fold intact on Half B (core integrity)?
  (2) does mCherry binding DISRUPT the core (ON vs OFF)?
  (3) do BOTH guides actually engage mCherry (co-localisation = assembly)?
  (4) is the IGS free to form P1 with the sfGFP 5' splice site (trans)?
"""
from __future__ import annotations

import numpy as np

import fold_and_score as fs
from constructs import build_nina, build_2006_series


def guide_target(fold, construct):
    """Co-localisation: for each guide segment, the expected number of base pairs
    to the target strand, and the fraction of the guide so paired."""
    sym = fold._sym()
    sidx = np.array([fold.concat2strand.get(k, -1) for k in range(fold.N + 1)])
    tgt_mask = sidx == 2
    out = {}
    # walk segments to locate each guide's concat range
    for strand, segs, base_strand in (("a", construct.half_a, 0),
                                       ("b", construct.half_b, 1)):
        base = fold.cut_points[base_strand]
        off = 0
        for s in segs:
            if s.role == "guide":
                lo = base + off
                idx = np.zeros(fold.N + 1, dtype=bool)
                idx[lo:lo + len(s.seq)] = True
                exp = float(sym[np.ix_(idx, tgt_mask)].sum())
                paired = float(sym[idx][:, 1:].sum())
                out[f"guide_{strand}"] = {
                    "len": len(s.seq), "to_target": exp,
                    "frac_to_target": exp / len(s.seq),
                    "frac_paired_any": paired / len(s.seq)}
            off += len(s.seq)
    return out


def trans_p1(fold, construct):
    """IGS (Half B) : sfGFP 5' splice site (Half A) — P1 forms in trans here, so
    unlike the cis 2006 case it IS representable.  Report expected pairs between
    the IGS segment and the 3' end of the sfGFP 5' exon."""
    sym = fold._sym()
    # IGS segment on half B
    baseB = fold.cut_points[1]; off = 0; igs = None
    for s in construct.half_b:
        if s.role == "igs":
            igs = (baseB + off, baseB + off + len(s.seq))
        off += len(s.seq)
    # sfGFP 5' exon 3' end on half A (last 20 nt of reporter5)
    baseA = fold.cut_points[0]; rep5 = construct.half_a[0]
    exon3 = (baseA + len(rep5.seq) - 20, baseA + len(rep5.seq))
    if igs is None:
        return {"igs_to_exon": float("nan")}
    ig = np.zeros(fold.N + 1, dtype=bool); ig[igs[0]:igs[1]] = True
    ex = np.zeros(fold.N + 1, dtype=bool); ex[exon3[0]:exon3[1]] = True
    return {"igs_to_exon_pairs": float(sym[np.ix_(ig, ex)].sum()),
            "igs_paired_any": float(sym[ig][:, 1:].sum()) / (igs[1] - igs[0])}


def main():
    nina = build_nina()
    if nina is None:
        print("Nina's sequences not found in data/ — nothing to do."); return
    la = build_2006_series()["LALB"]

    # reference points
    cache = fs.load_cache()
    la_core = cache["constructs"]["LALB"]["states"]["AB"]["core_nested"]

    print("=" * 70)
    print("NINA (SRau50) — folded states and metrics")
    print("=" * 70)
    folds = {}
    rows = {}
    for st in ("B_alone", "AB", "AB_target"):
        f = fs.fold_state(nina, st, nina.states()[st])
        folds[st] = f
        ci = fs.metric_core_integrity(f)["_overall"]
        intf = fs.metric_interference(f)
        p2 = fs.metric_p2(f)
        rows[st] = {"core": ci["nested_mean_bpp"], "p2": p2["mean_bpp"],
                    "interf": intf["mean"], "interf_max": intf["max"],
                    "track": intf["track"]}
        print(f"  {st:11s} core_integrity={ci['nested_mean_bpp']:.3f}  "
              f"P2={p2['mean_bpp']:.3f}  interference(mean/max)={intf['mean']:.3f}/{intf['max']:.3f}")

    print(f"\n  reference: LALB (works) core_integrity={la_core:.3f}; "
          f"core noise floor = 0.07")
    print(f"  Nina ON-state core is {rows['AB_target']['core']:.3f} vs LALB {la_core:.3f} "
          f"(Δ={la_core-rows['AB_target']['core']:+.3f})")

    print("\n  Co-localisation (do both guides bind mCherry in the ON state?)")
    gt = guide_target(folds["AB_target"], nina)
    for k, v in gt.items():
        print(f"    {k}: {v['frac_to_target']*100:4.0f}% of its {v['len']} nt paired to mCherry "
              f"(expected {v['to_target']:.1f} bp)")

    print("\n  P1 in trans (IGS : sfGFP 5' splice site)")
    for st in ("AB", "AB_target"):
        tp = trans_p1(folds[st], nina)
        print(f"    {st:11s} IGS→exon pairs={tp['igs_to_exon_pairs']:.3f}  "
              f"IGS paired(any)={tp['igs_paired_any']:.3f}")

    print("\n  ON vs OFF: does mCherry binding disrupt the core?")
    d_core = rows["AB"]["core"] - rows["AB_target"]["core"]
    d_p2 = rows["AB"]["p2"] - rows["AB_target"]["p2"]
    print(f"    core {rows['AB']['core']:.3f} -> {rows['AB_target']['core']:.3f} (Δ{-d_core:+.3f})")
    print(f"    P2   {rows['AB']['p2']:.3f} -> {rows['AB_target']['p2']:.3f} (Δ{-d_p2:+.3f})")
    print(f"    interference {rows['AB']['interf']:.3f} -> {rows['AB_target']['interf']:.3f}")

    import pickle, os
    os.makedirs("results", exist_ok=True)
    pickle.dump({"rows": rows, "guide_target": gt}, open("results/nina.pkl", "wb"))
    print("\n  saved results/nina.pkl")


if __name__ == "__main__":
    main()
