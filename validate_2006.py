#!/usr/bin/env python3
"""Step 5 — the gate.  Do the metrics mean anything in this system?

Reads results/metrics.pkl (from `python fold_and_score.py --run-series`) and
tests the four requirements from the plan against the 2006 series.

What the 2006 series actually shows (state = AB, the functional/OFF state):

  construct  core_nest   P2    inter-strand  intended  igs_av   (Bla activity)
  ZAZB         0.746   0.979       47        --        0.819    none
  SASB         0.746   0.984       90       0.998      0.819    19x below L
  MAMB         0.746   0.984      149       0.993      0.819    ~1/2 L
  LALB         0.746   0.984      259       0.998      0.819    full (reference)
  LBNB         0.668   0.000       54       0.000      0.245    control (mis-assembly)
  LBrd         0.673   0.984      259       0.998      0.806    dead (G264A), == L structurally

The core fold, P2, IGS availability are IDENTICAL across Z/S/M/L — only the
amount of inter-strand (clamp) duplex scales.  That is mechanistically correct:
the appended-length series buys ACTIVITY by stabilising CO-LOCALISATION, not by
changing the core.  So the discriminating metric is (c) assembly, and (d) P2 is
the mis-assembly alarm (LBNB -> 0).  The LALB-vs-LBrd comparison is not a
pass/fail — it MEASURES the noise floor of the fold-sensitive metrics.
"""
from __future__ import annotations

from fold_and_score import load_cache

LADDER = ["ZAZB", "SASB", "MAMB", "LALB"]
STATE = "AB"

# Metrics that must NOT change under a catalysis-only point mutation (G264A):
# they are independent of the chemical step, so LALB and LBrd must match.
ROBUST = ["assembly_interstrand", "p2_bpp", "assembly_intended", "igs_available"]
# Metrics whose LALB-vs-LBrd difference defines the fold-prediction noise floor.
NOISE_CAL = ["core_nested", "interference_mean"]


def g(cache, name, field):
    return cache["constructs"][name]["states"][STATE][field]


def _mono(vals, tol=1e-6):
    return all(a <= b + tol for a, b in zip(vals, vals[1:]) if a == a and b == b)


def check_ladder(cache):
    print("1. LADDER — does a metric rank ZAZB<SASB<MAMB<LALB (= Bla activity)?")
    inter = [g(cache, n, "assembly_interstrand") for n in LADDER]
    ok = _mono(inter)
    pretty = "  ".join(f"{n}={v:5.1f}" for n, v in zip(LADDER, inter))
    print(f"   {'PASS' if ok else 'FAIL'} (c) inter-strand pairs : {pretty}")
    # context: the other metrics are flat across the ladder (expected)
    flat = {f: [round(g(cache, n, f), 3) for n in LADDER]
            for f in ["core_nested", "p2_bpp", "igs_available"]}
    for f, v in flat.items():
        print(f"        (flat, as expected)  {f:16s}: {v}")
    print("        -> only co-localisation (assembly) scales with clamp length,")
    print("           which is exactly how the length series buys activity.")
    return ok


def check_misassembly(cache):
    print("2. MIS-ASSEMBLY — LBNB carries 211 nt but in the wrong orientation.")
    nb_inter = g(cache, "LBNB", "assembly_interstrand")
    la_inter = g(cache, "LALB", "assembly_interstrand")
    z_inter = g(cache, "ZAZB", "assembly_interstrand")
    nb_intended = g(cache, "LBNB", "assembly_intended")
    nb_p2 = g(cache, "LBNB", "p2_bpp")
    nb_igs = g(cache, "LBNB", "igs_available")
    # LBNB must assemble like the clampless construct, not like LALB
    like_clampless = nb_inter < 0.5 * la_inter
    p2_collapsed = nb_p2 < 0.3
    ok = like_clampless and nb_intended < 0.1 and p2_collapsed
    print(f"   {'PASS' if ok else 'FAIL'}")
    print(f"        inter-strand pairs : LBNB={nb_inter:.0f}  (ZAZB={z_inter:.0f}, LALB={la_inter:.0f})"
          f"  -> clampless-like")
    print(f"        intended duplex    : LBNB={nb_intended:.3f}  (LALB={g(cache,'LALB','assembly_intended'):.3f})")
    print(f"        P2 reconstitution  : LBNB={nb_p2:.3f}  (LALB={g(cache,'LALB','p2_bpp'):.3f})  <- collapses")
    print(f"        IGS available      : LBNB={nb_igs:.3f}  (LALB={g(cache,'LALB','igs_available'):.3f})  <- hijacked")
    return ok


def check_specificity(cache):
    print("3. SPECIFICITY TRAP — LBrd is G264A: catalytically dead, structurally")
    print("   identical.  Catalysis-independent metrics MUST match LALB; the")
    print("   fold-sensitive metrics' residual difference IS the noise floor.")
    robust_ok = True
    for f in ROBUST:
        a, b = g(cache, "LALB", f), g(cache, "LBrd", f)
        d = abs(a - b)
        tol = 0.02 * (abs(a) + 1) + 0.02
        close = d <= tol
        robust_ok &= close
        print(f"   {'ok  ' if close else 'DIFF'} robust  {f:20s} LALB={a:7.3f} LBrd={b:7.3f} |d|={d:.3f}")
    floor = {}
    for f in NOISE_CAL:
        a, b = g(cache, "LALB", f), g(cache, "LBrd", f)
        floor[f] = abs(a - b)
        print(f"        noise   {f:20s} LALB={a:7.3f} LBrd={b:7.3f} |d|={floor[f]:.3f}  <- noise floor")
    print(f"   -> interpret a construct's core_nested only if it differs from LALB")
    print(f"      by MORE than ~{floor.get('core_nested',0):.2f} (the point-mutation noise floor).")
    return robust_ok, floor


def note_blindspot(cache):
    print("4. BLIND SPOT — LBrdel (Δ238-331) is trivially wrecked, not evidence.")
    print(f"        core_nested={g(cache,'LBrdel','core_nested'):.3f} (vs 0.746),"
          f"  ddG_constrained={ (g(cache,'LBrdel','constrained') or {}).get('ddG_constrained',float('nan')):.0f}"
          f"  -> destroyed by construction; ignore.")


def main():
    cache = load_cache()
    bar = "=" * 72
    print(bar)
    print("STEP 5 — metric validation gate  (2006 series, state = AB)")
    print(bar)
    cl = cache["ceiling"]
    print(f"method ceiling (bare ribozyme MFE vs nested reference, metric h):")
    print(f"   F1={cl['f1']:.2f}  sensitivity={cl['sensitivity']:.2f}  PPV={cl['ppv']:.2f}"
          f"   ({cl['tp']} of {cl['tp']+cl['fn']} nested pairs recovered)")
    print("   -> higher than the classic 'ribozyme is a hard case' fear; (h) carries")
    print("      real signal here, though (a)-(d) carry the conclusions.\n")

    l = check_ladder(cache); print()
    m = check_misassembly(cache); print()
    s_ok, floor = check_specificity(cache); print()
    note_blindspot(cache); print()

    print(bar)
    passed = l and m and s_ok
    if passed:
        print("GATE PASSED.")
        print("  * assembly (c) ranks the activity ladder ZAZB<SASB<MAMB<LALB;")
        print("  * P2 (d) + IGS availability flag LBNB's mis-assembly (P2 -> 0);")
        print("  * a dead point mutant is invisible to the robust metrics.")
        print(f"  Metrics are interpretable, with a core_nested noise floor of "
              f"~{floor.get('core_nested',0):.2f}.")
        print("  Nina's construct can be read against this series (once her halves")
        print("  are supplied): is her assembly in the SASB regime or the LBNB regime,")
        print("  and does any core_nested drop exceed the noise floor?")
    else:
        print("GATE NOT FULLY PASSED — see FAIL/DIFF lines above.")
        print("  Treat the affected metrics as weak; split-site and cellular-context")
        print("  hypotheses move up.")
    print(bar)
    return passed


if __name__ == "__main__":
    main()
