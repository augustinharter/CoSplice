# Findings — secondary-structure triage of the split ribozyme sensor

Run `python report.py` for the visual version (`results/report.html`). This is the
plain-text summary.

## Bottom line

The structure metrics are **validated** against the 2006 β-lactamase series, and the
single most discriminating quantity is **assembly / co-localisation** — exactly the axis
Nina's two short antisense guides change relative to the 2006 construct's appended clamp.
That points at **guide design**, not core interference, as the first thing to check.
Core interference is measurable too, but only down to a ~0.07 noise floor.

Nina's own halves and the mCherry target are **now on the yardstick** (see "Nina's
construct" below). Short version: the ribozyme core survives, but **guide A barely grips
its target (37% paired vs guide B's 89%)**, and when mCherry does bind it **dents the P2
stem (0.95 → 0.65)** — so the two first things to check are guide-A design and whether
target binding is meant to touch the core at all.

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

## Nina's construct (SRau50L4 / SRau50R4 + mCherry)

Her sequences were parsed directly (`analyze_nina.py` → `results/nina.pkl`), not assumed.
**The architecture is not a 43/44 split ribozyme at all** — it is the RENDR layout:

- **Half A (SRau50L4)** = sfGFP 5′ exon (≈res 1–115) + **guide A** (≈20 nt antisense to mCherry).
- **Half B (SRau50R4)** = **guide B** (≈20 nt antisense to mCherry) + a 16-nt re-engineered
  IGS + the **intact** *Tetrahymena* ribozyme (canonical 27–414, nothing split out of the
  core) + sfGFP 3′ exon.
- **mCherry** is the RNA **target** the two guides are supposed to clamp onto, bringing the
  two halves together so the ribozyme reassembles and splices GFP back in frame.

GFP reconstitution checks out: Half A GFP + Half B GFP3′ splice to a continuous in-frame
protein ending in the correct sfGFP C-terminus (`…LGMDELYK*`). The reporter is fine.

What the folding says (read AB → AB+target):

| quantity | Half B alone | A+B assembled | A+B + mCherry | reading |
|---|---|---|---|---|
| ribozyme core integrity | 0.656 | 0.678 | 0.652 | survives throughout (above the 0.07 floor) |
| **P2 reconstitution** | 0.95 | 0.95 | **0.65** | **mCherry binding dents P2** |
| interference index | 0.13 | 0.10 | **0.20** | target binding **doubles** core noise |
| **guide A → mCherry** | — | — | **37% paired** | **weak grip — primary suspect** |
| guide B → mCherry | — | — | **89% paired** | grips well |

**Things to check, in priority order:**
1. **Insulate guide A (context, not sequence).** 37% vs 89% is lop-sided — but the guide
   *sequence* is correct (see RENDR check below): it is a clean 100% reverse-complement of
   mCherry. Guide A is **sequestered by the sfGFP 5′ exon it is fused to**, so it can't reach
   the target. Add a short spacer / restructure between the exon and guide A; don't re-pick the
   target window.
2. **Split-site choice (highest leverage).** SRau50 uses RENDR's **split-15**, the shallowest
   functional site — the catalytic core stays whole on Half B, so the OFF state leaks. Test a
   **deeper split** (one that physically breaks the core) for a tighter ON/OFF.
3. **Target-into-core bleed.** mCherry binding pulls P2 down 0.95 → 0.65 and broadens
   interference across P5/P6 and P7/P8. A deeper split or a spacer between guide B and the IGS
   may insulate the core.

Re-run after any sequence change:
```bash
python analyze_nina.py && python rendr_compare.py && python report.py
```

### SRau50 vs RENDR, at the sequence level (now that we have the supplementary)

`rendr_compare.py` lines Nina's sequences up against RENDR's Supplementary Tables:

- **SRau50 is built from RENDR's own parts.** The ribozyme is RENDR's `Ribozyme` verbatim
  (+1 nt lead-in), the IGS carries RENDR's `P1_loop_03`, and the guides are bracketed by
  RENDR's `Stem_01`/`Stem_02` 6-bp toehold. It is RENDR's **split-15 toehold design (pJEC759)**
  with the guides retargeted to mCherry.
- **The guide design follows RENDR's recipe exactly.** Both guides are clean reverse-complements
  of adjacent mCherry windows (nt 297–347 and 352–402) with the prescribed **5-nt gap**
  (Note 1, rule 3). So the weak guide-A engagement is a *folding/context* problem, not a design
  error.
- **Two deviations from validated RENDR:** split-15 is the **shallowest** site (leakier OFF than
  the deeper splits), and sfGFP is split at **≈res 116**, ~50 residues past RENDR's **Y66
  chromophore** split (which keeps both halves dark alone — tighter OFF).
- **RENDR's ΔG model** (`ln(FL/OD) ~ ΔG_G1 + ΔG_G2 + ΔG_input − ΔG_ED`, Note 2) on Nina's
  sequences: the guide·mCherry duplex is strong (ΔG_ED ≈ −139 kcal/mol — the term that drives
  activation), so the sequence-level design is sound; the limitation is co-localisation in the
  folded context, consistent with the structure analysis and with the 2006 lesson.

## Three approaches compared (answering "compare to the way they do it here")

Three ways to make a *Tetrahymena* group I ribozyme fire only on a trigger:

| | **FEBS 2006** (Hasegawa & Rao) | **RENDR 2023** (Gambill et al.) | **Nina — SRau50** |
|---|---|---|---|
| ribozyme | **split at 43/44** (L2 loop) into two fragments | **split** at an engineered site (e.g. 15/153/252/347/402) | **intact** (not split) — sits whole on Half B |
| what co-localises the pieces | appended **sense⇄antisense DsRed duplexes that pair *each other*** | two guides that each base-pair a separate **RNA input** | two guides that base-pair the **mCherry input** |
| trigger | **none** — it is a constitutive two-piece ribozyme; the clamp is always on | the **RNA input** (sense the input → splice) | the **mCherry RNA** (sense mCherry → splice) |
| what sets activity | **clamp length**: ZA/ZB(0) < SA/SB(42) < MA/MB(101) < **LA/LB(211)**, 46× over control | thermodynamics: `ln(FL/OD) ~ ΔG_G1+ΔG_G2+ΔG_input−ΔG_ED` (R²≈0.88) | (to be measured) — guides onto mCherry |
| IGS | re-engineered **onto the substrate** (GCCGCU) | standard, on the ribozyme | 16-nt re-engineered IGS on Half B |
| reporter | β-lactamase (Bla) spliced back together | **sfGFP split at Y66** | sfGFP, split ≈res 115 |

The key design distinction for Nina:

- **2006 is the yardstick, not the template.** Its two halves clamp *each other* with a long
  appended duplex — there is no "input"; it is always-on, and the paper's whole result is
  that **longer clamp = more activity** (that is exactly the assembly axis this repo's gate
  validated on). It tells you *how strong a co-localising duplex needs to be* (their best was
  211 nt), which is the quantitative warning for a sensor that must co-localise with only
  ~20-nt guides.
- **RENDR is the template Nina is actually using.** Guides bind an **input RNA** (not each
  other), the ribozyme reassembles only when the input is present, and GFP reads it out.
  Nina's SRau50 is a RENDR-style sensor with **mCherry as the input**.
- So the right comparison is **Nina ↔ RENDR**, with **2006 as the calibration** for "is the
  co-localisation strong enough?" By the 2006 scale, two ~20-nt guides are *far* shorter than
  their 211-nt winner — which is consistent with this repo's finding that **guide A's 37% grip
  is the weak link**, and with the general rule that short guides give weak assembly.

### On "extract the original sequences from the paper"

- **2006 (FEBS):** the paper gives the **recipe** (Rz156 = *Tetrahymena* intron in TEM-1 *bla*;
  split 43/44; clamps from DsRed cDNA nt 61–90 / 61–149 / 61–259; IGS = GCCGCU on substrate),
  not a sequence table. The repo **reconstructs** the clamps from that recipe (`constructs.py`),
  and the Step-5 gate passing is the evidence the reconstruction is faithful.
- **RENDR (Nat Commun 2023):** the **supplementary** (now provided) has the full sequences in
  Supplementary Tables 1–5. These are parsed in `rendr_compare.py` and lined up against SRau50
  (see the section above): SRau50 reuses RENDR's `Ribozyme`, `P1_loop_03`, and `Stem_01/Stem_02`
  parts — it is RENDR's split-15 design retargeted to mCherry.
