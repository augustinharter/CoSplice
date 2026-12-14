# Findings — secondary-structure triage of the split ribozyme sensor

Run `python report.py` for the visual version (`results/report.html`). This is the
plain-text summary.

## Bottom line

The structure metrics are **validated** against the 2006 β-lactamase series, and the
single most discriminating quantity is **assembly / co-localisation** — exactly the axis
Nina's two short antisense guides change relative to the 2006 construct's appended clamp.
That points at **guide design**, not core interference, as the first thing to check.
Core interference is measurable too, but only down to a ~0.07 noise floor.

Nina's own halves and the mCherry target are **not yet in the repo**, so this is the
yardstick, ready for her sequences to be dropped onto it.

## What was validated (Step 5 gate — PASSED)

| Test | Result |
|---|---|
| **Ladder** — does a metric rank ZAZB < SASB < MAMB < LALB (= measured Bla activity)? | **Yes**, assembly (expected inter-strand pairs): 47 → 90 → 149 → 259. Core fold, P2, IGS availability are *identical* across the four — only co-localisation scales with clamp length. |
| **Mis-assembly** — LBNB carries 211 nt in the wrong orientation. | **Caught**: inter-strand pairs fall to 54 (≈ clampless ZAZB's 47), P2 reconstitution collapses 0.98 → **0.00**, IGS availability crashes 0.82 → **0.25**. |
| **Specificity trap** — LBrd (G264A) is catalytically dead but structurally identical to LALB. | **Invisible** to the robust metrics (assembly, P2, IGS, ΔΔG all match). Its only movement — core integrity drifting 0.746 → 0.673 — **is** the noise floor: 0.07. |
| **Blind spot** — LBrdel (Δ238–331). | Trivially wrecked (core 0.39, ΔΔG 72), as expected; uninformative by design. |

Method ceiling (metric h): folding the bare ribozyme recovers **100/113** nested reference
pairs, **F1 = 0.82** — higher than the usual "ribozyme is a hard case" fear, so the
agreement metric carries real signal here.

## Null model (Step 6 — the base rate of interference)

Folding ~500 payload variants (random / synonymous-codon / dinucleotide-shuffle, matched
to the real β-lactamase CDS) answers "is the real payload unusual?":

| arm | null mean core integrity | real Bla sits at |
|---|---|---|
| random (length + GC matched) | 0.751 ± 0.051 | **47th percentile** (z = −0.09) |
| synonymous (protein preserved) | 0.751 ± 0.079 | **42nd percentile** (z = −0.06) |
| dinucleotide shuffle | 0.754 ± 0.060 | **43rd percentile** (z = −0.13) |

**The real payload is entirely typical.** Core integrity ≈ 0.75 is just the base rate for
*any* sequence of this length and composition — so for the construct that works (LALB), a
typical payload is fine. This is strong evidence that payload *sequence* interference is not
the lever, and it reframes the question toward assembly / guide design.

The length sweep (random payloads, 100–800 nt) shows interference rising with length
(≈ 0.055 at 100 nt → ≈ 0.09 at 600–800 nt), so part of any payload effect is length alone —
a **shorter or differently-split payload** is the structural knob, not a different sequence.

## Key scientific caveats (stated, not hidden)

1. **P1 is invisible to this method.** In a *cis* construct the 5′ exon and the IGS are
   contiguous, so the P1 duplex would need a ~0-nt hairpin loop — ViennaRNA cannot represent
   it. Metric (e) was redefined as **IGS availability** (is the guide sequestered?), which is
   measurable and actionable.
2. **Ensemble dilution.** Absolute per-helix core integrity in the full ~1.7 kb construct is
   depressed by the ~700 nt reporter — even working LALB shows the long-range P4/P5 closure as
   a minority ensemble member (P4 ≈ 0 assembled, though it forms in the isolated fragment and
   the bare ribozyme). **Read construct metrics relative to LALB, not as absolutes.**
3. **Tertiary blindness.** No tertiary contacts (incl. the L2–P5 contact that makes the 43/44
   split delicate), no Mg²⁺, no co-transcriptional folding, no competing cellular RNAs.
4. **2006 clamp sequences are reconstructed** from the paper's DsRed2-region recipe, not
   transcribed (network to NCBI/RCSB is blocked here). The gate passing is the evidence the
   reconstruction is faithful enough to use.

## To place Nina's construct on the yardstick

Add her Half A, Half B and mCherry target to `NINA_INPUT` in `constructs.py`
(or `load_nina_from(fasta_a, fasta_b, fasta_target)`), then:

```bash
python fold_and_score.py --run-series
python validate_2006.py
python report.py
```

The two questions it answers:
1. Is her **assembly** in the SASB regime (weak but real) or the **LBNB regime**
   (mis-assembled, P2 → 0)?
2. Does her **core integrity** drop by more than the 0.07 noise floor, and if so **where**
   (the interference track, Fig 5)?
