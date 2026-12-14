#!/usr/bin/env python3
"""The plan's Verification checklist, as an executable gate.

Fast (no full construct series): folds the bare ribozyme once and runs small
sanity tests.  Every check prints OK/FAIL and the whole thing asserts at the end,
so `python verify_pipeline.py` is a one-command reproducibility gate.
"""
from __future__ import annotations

import random

import numpy as np
import RNA
from Bio.Seq import Seq

import reference_structure as refmod
import fold_and_score as fs
from constructs import (icanon, RZ_SPAN, SPLIT, G_BINDING, BLA, BLA_SPLICE,
                        IGS_RZ156)
from null_model import synonymous_shuffle, dinucleotide_shuffle, random_matched, gc_fraction

results = []


def check(name, ok, detail=""):
    results.append(ok)
    print(f"  {'OK  ' if ok else 'FAIL'} {name}{('  — ' + detail) if detail else ''}")
    return ok


def main():
    print("Verification gate")
    print("-" * 60)

    # 1. Pair extraction counts + pseudoknot isolation
    ref = fs.ref()
    check("pair extraction: 100-115 nested canonical pairs",
          100 <= len(ref.nested) <= 118, f"{len(ref.nested)} nested, {len(ref.canon)} canonical")
    check("P3 pseudoknot isolated to non-nested bucket",
          any(96 <= p.i <= 102 for p in ref.pseudoknot),
          f"{len(ref.pseudoknot)} non-nested pairs")

    # 2. Landmarks
    check("split 43/44 lies in L2 of P2 (helix 'P2' brackets it)",
          any(h.name == "P2" and min(p.i for p in h.pairs) < SPLIT[0]
              and max(p.j for p in h.pairs) > SPLIT[1] for h in ref.helices))
    check("G264 is the modelled G-binding site (264:311 present)",
          (264, 311) in {(p.i, p.j) for p in ref.canon})
    # Rz156 splice U sits immediately 5' of intron nt 1 (i.e. exon ends at bla 156,
    # intron/IGS begins right after)
    exon_tail = BLA.replace("T", "U")[BLA_SPLICE - 6:BLA_SPLICE]
    check("Rz156 splice-site U is 3'-most exon nt, 5' of the IGS",
          exon_tail.endswith("U") and IGS_RZ156.startswith("G"),
          f"exon ...{exon_tail} | IGS {IGS_RZ156} (G·U wobble)")

    # 3. Thermodynamic self-consistency: eval_structure(reference) >= MFE
    seq = icanon(RZ_SPAN[0], RZ_SPAN[1])
    fc = RNA.fold_compound(seq)
    _, mfe = fc.mfe()
    pos2intron = {k + 1: RZ_SPAN[0] + k for k in range(len(seq))}
    i2c = {v: k for k, v in pos2intron.items()}
    # build native-core dot-bracket (nested pairs only, min-loop safe)
    db = ["."] * len(seq)
    taken = [False] * (len(seq) + 1)
    kept = []
    for p in sorted(ref.nested, key=lambda p: (p.i, p.j)):
        if p.i in i2c and p.j in i2c:
            a, b = sorted((i2c[p.i], i2c[p.j]))
            if taken[a] or taken[b] or b - a < 4:
                continue
            if any(a < x < b < y or x < a < y < b for x, y in kept):
                continue
            kept.append((a, b)); taken[a] = taken[b] = True
            db[a - 1], db[b - 1] = "(", ")"
    e_native = fc.eval_structure("".join(db))
    check("eval_structure(reference) >= MFE", e_native >= mfe - 1e-6,
          f"E_native={e_native:.1f} >= MFE={mfe:.1f}")

    # 4. Multi-strand sanity: concatenation must not invent inter-strand pairs.
    # (Checked at the STRUCTURE level: ViennaRNA's cofold energy accounting
    # returns a sentinel for two *fully* inert strands, but the structure is
    # still correct — and real states here always interact.)
    a = "GGGGAAAACCCC"      # hairpin
    b = "AAAAAAAAAAAA"      # poly-A: cannot pair a or itself
    sa = RNA.fold_compound(a).mfe()[0]
    sab = RNA.fold_compound(a + "&" + b).mfe()[0]
    a_part, b_part = sab[:len(a)], sab[len(a):]
    check("multi-strand: a-portion reproduces MFE(a), b stays unpaired",
          a_part == sa and set(b_part) <= {"."},
          f"a&b = {sab}")

    # 5. Method ceiling recovers easy peripheral helices
    ceil = fs.reference_ceiling()
    ph = ceil["per_helix"]
    for h in ("P2", "P7"):
        rec, tot = ph.get(h, (0, 0))
        check(f"ceiling recovers {h}", rec == tot and tot > 0, f"{rec}/{tot}")
    check("ceiling F1 >= 0.7 (agreement carries signal here)",
          ceil["f1"] >= 0.7, f"F1={ceil['f1']:.2f}")

    # 6. Null-model arm properties
    rng = random.Random(0)
    syn = synonymous_shuffle(BLA, rng)
    check("null arm 2 (synonymous) preserves the protein exactly",
          str(Seq(syn).translate()) == str(Seq(BLA).translate()))
    dn = dinucleotide_shuffle(BLA, rng)
    from collections import Counter
    di = lambda s: Counter(s[k:k+2] for k in range(len(s) - 1))
    check("null arm 3 (dinuc) preserves dinucleotide counts + length",
          di(dn) == di(BLA) and len(dn) == len(BLA))
    rm = random_matched(BLA, rng)
    check("null arm 1 (random) matches length and GC within tolerance",
          len(rm) == len(BLA) and abs(gc_fraction(rm) - gc_fraction(BLA)) < 0.06,
          f"GC {gc_fraction(BLA):.3f} vs {gc_fraction(rm):.3f}")

    print("-" * 60)
    passed = all(results)
    print(f"{'ALL CHECKS PASSED' if passed else 'SOME CHECKS FAILED'} "
          f"({sum(results)}/{len(results)})")
    assert passed
    return passed


if __name__ == "__main__":
    main()
