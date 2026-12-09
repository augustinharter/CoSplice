# Secondary-structure triage of Nina's split Tetrahymena ribozyme sensor

## Context

Nina has built an RNA sensor from the *Tetrahymena thermophila* group I intron, in the
architecture you confirmed:

```
Half A : [GFP 5' part ... U]-[ribozyme 5' fragment]-[guide A]
Half B : [guide B]-[ribozyme 3' fragment]-[GFP 3' part]
Target : ================ mCherry mRNA ================
                      |guideA|      |guideB|
```

mCherry mRNA is a scaffold, not a substrate: it co-localizes the two halves, the ribozyme
core reassembles, P1 forms at the chosen U in GFP, and trans-splicing joins GFP 5' to
GFP 3'. It currently does not work. Candidate causes from the meeting: a bad split site,
interference from other cellular RNAs, or the target/payload interfering with the ribozyme
fold.

This plan addresses the third — the `#bestcase` sanity check from the notes: predict
secondary structure for the 2006 construct and for Nina's, compare both to the ribozyme's
experimentally determined structure, and test whether Nina's construct has payload/target
interference where the published one does not.

### What the Hasegawa & Rao 2006 PDF changes

Reading it shifts the plan in three ways.

**1. The reporter is β-lactamase, not GFP.** Rz156 is the group I intron inserted into the
coding sequence of TEM-1 β-lactamase cDNA (Hasegawa et al. 2003 *PNAS* 100:14892). Bla I
and Bla II are the 5' and 3' fragments. Nina's design is the same architecture with Bla
swapped for GFP — the mapping is exact, so the 2006 construct is a genuine positive control.

**2. Nina's guides replace an appended duplex whose length is the single biggest
determinant of activity.** The paper's whole result is a length series:

| Construct | Appended nt | Source | Bla activity |
|---|---|---|---|
| ZA/ZB | 0 (only the 10 reserved P2 bp) | — | none / trace band only |
| SA/SB | 42 | DsRed cDNA nt 61–90 | 19× below LA/LB |
| MA/MB | 101 | DsRed cDNA nt 61–149 | ~½ of LA/LB |
| LA/LB | 211 | DsRed cDNA nt 61–259 | 0.93 nM/min/µg, 46× over control |

(DsRed numbering has A of the initiation codon as nt 1; the appended lengths exceed the
cited ranges by ~12 nt of restriction/linker sequence.)

**This yields a concrete, testable hypothesis for Nina's failure.** Typical antisense guides
are 20–40 nt. Two guides of that size put her in the SA/SB regime or worse — and worse is
likely, because her two guides form *two separate duplexes at two sites on mCherry*, not one
continuous duplex across the split. Geometrically that resembles LBNB, the paper's
mis-assembly control, more than it resembles LA/LB. The paper also notes that SA/SB's 42 bp
is thermodynamically more than enough for stable complexation yet still splices poorly, so
"the appended nucleotides may involve more than just aiding the complex association" —
binding energy alone does not buy activity.

**3. The paper hands us a validation set with a built-in specificity trap.** Before the
metrics are pointed at Nina's construct they must reproduce the known ordering
ZA/ZB < SA/SB < MA/MB < LA/LB, flag **LBNB** (carries LA's 211 nt in *sense* orientation, so
it cannot assemble correctly), and — critically — **fail to distinguish LB from LBrd**.
LBrd is a single point mutation, G264A in the guanosine-binding site: catalytically dead,
structurally identical. A structure metric that "explains" LBrd's failure is measuring
noise. This is the test that tells us whether the whole approach is informative.

### Two corrections to the meeting notes

- **`6bp stem pairs`** is almost certainly the IGS, not an appended stem: the paper states
  splicing "requires a uridine at the 5' splice site, which forms a critical wobble base
  pair with a guanine of the 6-base internal guiding sequence." That pairs directly with
  `split point U (wobble pair)` as one design axis — the P1 duplex. In Rz156 the IGS is
  re-engineered to `GCCGCU` to match the Bla insertion site (Scheme 1), so Nina's IGS must
  likewise match her chosen U in GFP. Worth confirming with her; the alternative reading
  (the appended inter-fragment stem) is possible but the paper's inter-fragment pairing is
  10 bp, not 6.
- **The split version has been tested since 2006.** Gambill et al. 2023, *Nat Commun* 14:543
  — "RENDR" ([PMC9892565](https://pmc.ncbi.nlm.nih.gov/articles/PMC9892565/)) — is exactly
  Nina's architecture: split Tetrahymena ribozyme, two halves co-localized by a native input
  RNA, output protein split across the exons. It supplies a **419-variant split-site
  library** screened by FACS (functional sites: 15, 153, 252, 347, 402; **site 15 won**,
  93-fold dynamic range; P9 enriched, P4–P6 and P3–P7 largely intolerant), split-sfGFP at
  **codon Y66** with the ribozyme inserted immediately downstream of a uracil, a guide-length
  series, a fitted model (`ln(FL/OD) ~ ΔG_guideA + ΔG_guideB + ΔG_input − ΔG_ED`, R²=0.882,
  NUPACK 4.0.0.27), full sequences in Supplementary Tables 1–5, code at
  `github.com/aos2/7_Plug_and_play_RNA_Detection`, reads under SRA PRJNA922232. Caveat: it is
  bacterial (*E. coli*, *V. natriegens*, *S. oneidensis*); mammalian cells are future work
  only. If Nina is in mammalian cells, that gap is itself a candidate explanation — and the
  2006 work, which did succeed in COS-7 cells, is then the better reference.

## Environment findings (verified)

- `/mnt/vast/workspaces/DAL_RNA/ah/th` is empty; nothing to reuse.
- Running on `login-02` of an HPC cluster, 32 cores, with **Slurm** (`sbatch`/`squeue`/`sinfo`)
  available. Steps 1–5 are cheap and interactive. Step 6 is the only expensive part
  (~500 variants × 3 arms × a length sweep, each a partition-function fold over 1–2 kb);
  it is embarrassingly parallel, so write it to run either locally with `multiprocessing`
  or as a Slurm array, with per-variant results checkpointed to `results/` so a partial run
  is still usable. Decide which at the time — a login node should not burn 32 cores for hours.
- `RNAfold` CLI is **2.4.7**, Python bindings are **2.7.2**. Only the Python API handles
  ≥3 strands: `RNA.fold_compound("a&b&c")` returns MFE and a partition function, while
  `RNAcofold` 2.4.7 fails with `ERROR: more than one cut-point in input`.
  **Do everything through the Python API; do not shell out to the CLI.**
- Reachable: RCSB (HTTP 200), NCBI E-utilities (200), Europe PMC, PyPI. Present: `Bio`,
  `numpy`, `pandas`, `matplotlib`, `RNA`. Absent but pip-installable: `rnapolis`, `forgi`,
  `barnaba`. No NUPACK, no DSSR, no Infernal.

## Step 0 — Make this repo portable to a cloud session

The work is moving to a Claude Code cloud session (claude.ai/code), which is repo-based.
Nothing here needs the cluster: all inputs are public (RCSB, GenBank, the two papers) and
`ViennaRNA` + `rnapolis` are pip-installable.

1. `git init` in `/mnt/vast/workspaces/DAL_RNA/ah/th`; identity is already configured.
2. Copy the plan in as `PLAN.md` so the cloud session inherits the full context — the
   Hasegawa & Rao extraction, the RENDR findings, the metric design — without re-deriving it.
3. Add `requirements.txt` (`ViennaRNA`, `rnapolis`, `biopython`, `numpy`, `pandas`,
   `matplotlib`), a `.gitignore` for `data/` and `results/`, and a stub `README.md`.
4. Commit and push to a new GitHub repo. No `gh` on this cluster, so create the repo in the
   browser and `git remote add origin … && git push -u origin main`.
5. Start the cloud session on that repo with: *"read PLAN.md and start at Step 1."*

**Verify in the cloud sandbox before anything else:** outbound network to
`files.rcsb.org` and `eutils.ncbi.nlm.nih.gov`, and that `pip install ViennaRNA` yields a
build whose Python API accepts `RNA.fold_compound("a&b&c")` (≥2.5). If the sandbox is
offline, vendor `7EZ0.cif`, `7EZ2.cif` and the GenBank records into the repo from here first.

## Step 1 — Sequences

`data/` for fetched material (own directory, treated as untrusted; scripts live elsewhere),
`constructs.py` for assembly.

| What | Source |
|---|---|
| Reference ribozyme, apo | PDB **7EZ0**, 384 nt, L-21 ScaI — `GGAGGGAAAAGUUAUCAGG…` |
| Reference, substrate-bound | PDB **7EZ2**, 390 nt L-16 ScaI + S1 `UCGUAACC` + S2 `CCCUCU` |
| 414-nt intron | GenBank **V01416** — the numbering frame |
| TEM-1 *bla* CDS | GenBank; locate the Rz156 insertion site |
| DsRed cDNA | GenBank (pDsRed2, Clontech) — appended sequences, nt 61–90 / 61–149 / 61–259 |
| Nina's Half A, Half B, mCherry target | you will paste |

Fix one convention: **414-nt intron numbering**. L-21 ScaI begins at intron nt 22, so its
first six nucleotides are the IGS (22–27). Landmarks to assert against: split point 43/44
(L2 of the P2 stem–loop); other insertion sites tried, 27, 95, 312; G-binding site **G264**;
the LBrdel deletion 238–331. Every construct carries an explicit map to intron coordinates.

**Pinning Rz156's insertion site in Bla:** Scheme 1 shows the 5' exon ending `…agccggu`
paired to IGS `GCCGCU`. Search the TEM-1 *bla* CDS for `AGCCGGT` — the match fixes the
insertion point and the splice-site U directly, no guessing. If it is ambiguous or absent,
fall back to the Hasegawa 2003 *PNAS* paper (PMC, free) for the Rz156 map.

Reconstruct and label: **ZA/ZB, SA/SB, MA/MB, LA/LB, LBNB, LBrd(G264A)**, plus Nina's halves.

## Step 2 — Reference secondary structure

`reference_structure.py`:

1. Extract base pairs from `7EZ0.cif` (and `7EZ2.cif`) with **`rnapolis`** (`barnaba`
   fallback). Keep canonical WC + G·U; keep non-canonical pairs in a separate bucket.
2. **Partition into a nested subset and the non-nested remainder.** The group I core is
   pseudoknotted (P3/P7); ViennaRNA cannot represent those pairs and they must never be
   scored as predictor misses. Report them separately, always.
3. Build an independent **P1–P9.2 helix table** in intron numbering and cross-check it
   pair-by-pair against the 7EZ0 set. Print disagreements rather than silently resolving
   them. Every reference pair carries a helix label so all metrics report per helix.

## Step 3 — Folding

`fold_and_score.py`. Per construct: MFE, MEA, ensemble free energy, base-pair probability
matrix (`fc.pf()`, `fc.bpp()`). States, for each of the 2006 constructs and Nina's:

1. 5' fragment alone; 3' fragment alone — should *not* contain an assembled core.
2. `5' & 3'` — the OFF state (for the 2006 constructs this is the functional state; the
   appended duplex is intramolecular to the pair).
3. `5' & 3' & target` — Nina's ON state (no equivalent in the 2006 series).
4. Target alone — guide-site accessibility.

Plus the bare reference ribozyme as the method control.

## Step 4 — Metrics

In descending order of how much I trust them here:

- **(a) Core integrity.** Mean base-pair probability over reference core pairs, per helix.
  Compare reference-alone → LA/LB → MA/MB → SA/SB → ZA/ZB → Nina OFF → Nina ON. A drop in
  Nina's ON state is the quantitative claim of interference.
- **(b) Interference index.** Per core nucleotide, the probability it pairs with a partner
  *outside* the core (payload, guides, target). Plotted along the sequence this localizes the
  offending region — the actionable output.
- **(c) Assembly.** Probability that the two fragments are joined at all, and that the
  joining duplex is the intended one: for the 2006 series the appended sense/antisense
  duplex; for Nina the two guide footprints on mCherry. LBNB must score as mis-assembled.
- **(d) P2 reconstitution.** Probability that the P2 stem–loop re-forms across the 43/44
  split. This is the mechanistic quantity the appended-length series is manipulating, so it
  is where the Z→S→M→L ladder should show up most cleanly.
- **(e) P1 formation.** Probability that the splice-site U pairs with its IGS partner as the
  G·U wobble, in each state. No P1, no splicing, whatever else the fold looks like.
- **(f) Constrained-folding cost.** Enforce native core pairs via `fc.hc_add_bp`;
  ΔΔG = ΔG_constrained − ΔG_MFE. Robust because it does not require ViennaRNA to *find* the
  native fold unaided.
- **(g) Guide/append accessibility.** Unpaired probabilities over the guide footprints on
  mCherry via `RNA.pfl_fold` / `probs_window` — scores the `guide position on target` and
  `guide length` axes.
- **(h) Agreement with the reference.** Sensitivity / PPV / F1 on *nested* reference pairs,
  plus a per-helix recovery table.

**Run (h) on the bare reference ribozyme first.** The Tetrahymena ribozyme is a classic hard
case for thermodynamic folding; that number is this method's ceiling. If it is low — likely
— then (h) is diagnostics only and (a)–(f) carry the conclusions. Say so in the report
rather than quoting a weak F1 as though it meant something.

## Step 5 — Validate the metrics before trusting them

The gate. Compute (a)–(h) across the 2006 series and require:

1. **Ladder:** (c) and (d) rank ZA/ZB < SA/SB < MA/MB < LA/LB, matching measured Bla activity.
2. **Mis-assembly:** LBNB scores low on (c) despite carrying 211 nt, same as LA.
3. **Specificity trap:** LB and LBrd (G264A) are **indistinguishable** on every metric. If
   they are not, the metrics are reading noise.
4. **Known blind spot:** LBrdel (Δ238–331) will look structurally wrecked — correctly, but
   trivially. Not evidence of anything.

If 1–3 hold, the metrics mean something and Nina's numbers are interpretable. If they do
not, report that and stop; the honest conclusion is then that secondary structure alone does
not discriminate in this system, and the split-site and cellular-context hypotheses move up.

**Caveat to state regardless:** L2's importance is largely *tertiary* — it makes a loop–loop
contact with P5 (Lehnert et al. 1996), and the paper's own surprise was that an insertion
there was tolerated at all. ViennaRNA cannot see that contact. A secondary-structure
pipeline is structurally blind to the main reason the 43/44 split site is delicate.

## Step 6 — Random-payload null model

`null_model.py`. This is the notes' sanity check, and it is doing more work than it looks
like: it establishes the **base rate of interference**. Without it, finding that Nina's GFP
payload disturbs the core means nothing — every payload of that length might.

Three arms, N ≈ 500 each, run for **both** the GFP payload and the Bla payload so we can
tell whether Bla merely got lucky or GFP is genuinely unusual:

1. **Fully random sequences, matched length and GC.** How often does an arbitrary sequence
   of this length interfere at all? This is the null the other two are read against. No
   coding constraint — the payload is treated purely as a length of RNA.
2. **Synonymous-codon shuffles** of the real payload. Preserves the protein exactly, so this
   is the *actionable* design space: if a synonymous variant is predicted clean, it is
   something Nina can actually build.
3. **Dinucleotide shuffles**, to separate composition bias from arrangement.

Also sweep payload **length** (e.g. 100–800 nt of random sequence) and plot interference
against it. Longer payloads have more opportunity to pair into the core, so part of any
effect may be length alone — and Bla (~860 nt) and GFP (~720 nt) are not the same size. If
the curve explains Nina's result, the fix is a shorter or differently split payload, not a
different sequence.

Recompute (a)–(f) per variant → null distributions. Report percentile / z-score for Nina's
construct and for LA/LB against each arm.

This answers "are ViennaRNA predictions consistent across random payloads" and the sharper
question: is Nina's construct *unusually* bad, or merely typical — in which case the failure
lies elsewhere and the split-site and cellular-context hypotheses move up.

## Step 7 — Output

`report.py` → `results/`: one TSV of all metrics per construct per state, plus a per-helix
BPP heatmap across constructs, the interference-index track, null histograms with the real
constructs marked, and arc diagrams of predicted vs reference.

The headline deliverable for Nina is a direct answer to: does her construct lose core
integrity relative to LA/LB, and if so, where — and does her guide design put her in the
SA/SB regime or the LBNB regime?

## Files

```
data/                      fetched references (own directory, untrusted)
constructs.py              sequences + coordinate maps + the 2006 series
reference_structure.py     PDB -> base pairs -> helix-labelled reference
fold_and_score.py          folding + metrics (a)-(h)
validate_2006.py           Step 5 gate
null_model.py              synonymous-codon null
report.py                  tables + figures
results/
```

## Verification

- **Positive control:** fold the 384-nt L-21 ScaI alone; the per-helix table must recover the
  easy peripheral helices (P2, P2.1, P5a–c, P6, P9). If those fail, the metric code is
  wrong, not the biology.
- **Pair extraction:** expect ~100–110 canonical pairs from 7EZ0 over 384 nt, with the P3/P7
  pseudoknot landing in the non-nested bucket. Both reference sources must agree on the helix
  table.
- **Landmarks:** assert intron position 43/44 falls in L2, G264 in the G-binding site, and
  the reconstructed Rz156 splice-site U sits immediately 5' of intron nt 1.
- **Thermodynamic self-consistency:** `fc.eval_structure(reference)` ≥ MFE, always.
- **Multi-strand sanity:** `"a&b"` reproduces single-strand results for non-interacting strands.
- **Null model:** synonymous-shuffle variants (arm 2) must translate to the same protein —
  assert, don't assume. Arms 1 and 3 must match the target length and GC within tolerance.
- **End to end:** Step 5's three criteria are the real test.

## Deferred

- **ML representation** (`#ml considerations`): the per-helix BPP vector plus the interference
  track is a natural feature set for ranking candidates. Not built here, but Step 5 is
  precisely the validation any learned scorer would also need.
- **NUPACK** would give multi-strand complex concentrations and let us reproduce the RENDR
  model directly. Optional; ViennaRNA's Python API covers the 3-strand case.
- **Limits, to state in the report:** no tertiary contacts, no Mg²⁺, no co-transcriptional
  folding, no competing cellular RNAs. Interference computed here tells Nina which region to
  re-design; it is not evidence of the failure mechanism.
