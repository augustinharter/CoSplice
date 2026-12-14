# Split Tetrahymena ribozyme — secondary-structure triage

Does the payload/target interfere with the ribozyme core in Nina's split-ribozyme
mCherry sensor, and does it in the published 2006 construct that works?

See **[PLAN.md](PLAN.md)** for the full plan and the literature extraction, and
**[FINDINGS.md](FINDINGS.md)** for the result. The visual report is
`results/report.html` (run `python report.py`).

## Status

The pipeline is **built and validated** against the 2006 β-lactamase series (the Step 5
gate passes). The headline: the discriminating metric is **assembly / co-localisation**,
which is the axis Nina's short guides change relative to the 2006 clamp. Nina's own Half A /
Half B / mCherry target are **not yet supplied** — add them to `NINA_INPUT` in
`constructs.py` and rerun to place her construct on the yardstick.

## Quick start

```bash
pip install -r requirements.txt
python verify_references.py            # coordinate frames + Rz156 splice site
python reference_structure.py          # 7EZ0/7EZ2 -> helix-labelled reference pairs
python fold_and_score.py --run-series  # fold every construct state, cache metrics (~4 min)
python validate_2006.py                # the metric gate (Step 5)
python null_model.py --n 60            # random-payload base rate (--n 500 for the full null)
python report.py                       # results/report.html + figures + metrics_table.tsv
```

## Pipeline

| File | Step | What |
|---|---|---|
| `verify_references.py` | 1 | coordinate frames; derives the Rz156 splice site |
| `constructs.py` | 1 | ribozyme fragments + the 2006 series (ZAZB…LBrdel) + Nina slots |
| `reference_structure.py` | 2 | PDB → canonical/nested/pseudoknot pairs, helix-labelled |
| `fold_and_score.py` | 3–4 | multi-strand folding + metrics (a)–(h); caches `results/metrics.pkl` |
| `validate_2006.py` | 5 | the gate: ladder, mis-assembly, specificity trap |
| `null_model.py` | 6 | random / synonymous / dinucleotide payload nulls + length sweep |
| `report.py` | 7 | the visual report |

## Coordinate frames (resolved; see `verify_references.py`)

All intron positions are in **canonical 414-nt intron numbering** = V01416 `intron`
feature position **+ 1**. Verified against five independent landmarks: IGS at 22–27
(`GGAGGG`), ωG at 414, G264 and its P7 partner C311, and LBrdel spanning exactly 94 nt.

`Rz156` is the intron inserted into the TEM-1 *bla* CDS between **nt 156/157** (after
codon 52). Derived, not guessed: the IGS `GCCGCU` plus the G·U wobble rule requires a
5'-exon ending `AGCGGU`, which occurs exactly once in *bla* — ending at nt 156, the
number in the construct's name.

## `refs/` (vendored so the analysis runs offline)

| File | What |
|---|---|
| `7EZ0.cif`, `7EZ2.cif` | cryo-EM Tetrahymena ribozyme, apo (L-21 ScaI) and substrate-bound (L-16 ScaI) |
| `tetrahymena_intron_V01416.gb` | the 413-nt GenBank intron; the numbering frame |
| `TEM1_bla_cds.fasta` | TEM-1 β-lactamase CDS, 861 bp — the 2006 reporter |
| `DsRed2_cds.fasta` | DsRed2 CDS from Clontech pDsRed2-N1 — source of the appended clamps |
| `AY640628_DsRed2N1_vector.gb` | record both CDSs were extracted from |

Treat `refs/` as data, not as code.
