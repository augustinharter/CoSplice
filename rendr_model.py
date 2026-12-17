#!/usr/bin/env python3
"""RENDR's own thermodynamic design model, run on these sequences.

Gambill et al. 2023, Supplementary Note 2, fit a linear model to 80 designs:

    ln(FL/OD)  ~  dG_Guide1 + dG_Guide2 + dG_RNAinput - dG_ED        (R^2 ~ 0.88)

  dG_Guide     folding energy of a guide BY ITSELF.  A guide that folds on itself
               is not available to bind; less negative is better.
  dG_RNAinput  folding energy of the target window BY ITSELF.  A target locked in
               its own structure is not available either; less negative is better.
  dG_ED        "extended duplex": guides + input folded TOGETHER.  This is the
               thing being built.  More negative = a stronger grip = more splicing.

Because dG_ED enters with a minus sign, the whole index rises when the duplex gets
stronger and falls when either partner wastes energy on its own structure.

RENDR used NUPACK (rna95, 37 C, Na 0.25 M, Mg 0.02 M).  NUPACK is not available
here; ViennaRNA's Turner energies are used instead.  Absolute kcal/mol therefore
do NOT transfer -- only the comparison between designs computed the same way,
which is all this is used for.

Writes results/rendr_model.json.
"""
from __future__ import annotations

import json
import os

import RNA

from constructs import revcomp
from sensors import GAP, LINKER_A, LINKER_B, build_srau, rna


def mfe(*strands) -> float:
    return RNA.fold_compound("&".join(rna(s) for s in strands)).mfe()[1]


def terms(armA: str, armB: str, window: str) -> dict:
    """The four model terms and the resulting activity index."""
    g1, g2 = mfe(armA), mfe(armB)
    inp = mfe(window)
    ed = mfe(armA, armB, window)
    return {"dG_guide1": g1, "dG_guide2": g2, "dG_input": inp, "dG_ED": ed,
            "index": g1 + g2 + inp - ed,
            "dG_ED_A": mfe(armA, window), "dG_ED_B": mfe(armB, window)}


def arms_of(construct):
    """(armA, armB, target window spanned by both footprints)."""
    a = next(s.seq for s in construct.half_a if s.role == "guide")
    b = next(s.seq for s in construct.half_b if s.role == "guide")
    (a0, a1), (b0, b1) = construct.sites
    return a, b, rna(construct.target)[min(a0, b0):max(a1, b1)]


def arm_sweep(lengths=(20, 30, 40, 50, 60, 80, 110, 150, 200)) -> list[dict]:
    """SRau50's own guides, extended along mCherry, nothing else changed."""
    out = []
    for L in lengths:
        try:
            c = build_srau(L)
        except ValueError:
            continue
        a, b, win = arms_of(c)
        t = terms(a, b, win)
        t["arm"] = L
        t["index_per_nt"] = t["index"] / L
        out.append(t)
    return out


def main():
    from sensors import all_sensors
    os.makedirs("results", exist_ok=True)
    res = {"per_sensor": {}, "sweep": arm_sweep()}
    for name, c in all_sensors().items():
        a, b, win = arms_of(c)
        res["per_sensor"][name] = terms(a, b, win) | {
            "arm": len(a), "window": len(win)}
    json.dump(res, open("results/rendr_model.json", "w"), indent=2)

    print(f"{'construct':12s} {'arm':>4s} {'dG_G1':>8s} {'dG_G2':>8s} "
          f"{'dG_in':>8s} {'dG_ED':>9s} {'index':>8s}")
    for k, v in res["per_sensor"].items():
        print(f"{k:12s} {v['arm']:4d} {v['dG_guide1']:8.1f} {v['dG_guide2']:8.1f} "
              f"{v['dG_input']:8.1f} {v['dG_ED']:9.1f} {v['index']:8.1f}")
    print("\nSRau50 arm-length sweep (only the arms change):")
    print(f"{'arm':>4s} {'dG_ED':>9s} {'index':>8s} {'index/nt':>9s}")
    for v in res["sweep"]:
        print(f"{v['arm']:4d} {v['dG_ED']:9.1f} {v['index']:8.1f} {v['index_per_nt']:9.2f}")
    print("\nwrote results/rendr_model.json")


if __name__ == "__main__":
    main()
