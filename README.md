# Split Tetrahymena ribozyme — secondary-structure triage

Does the payload/target interfere with the ribozyme core in Nina's split-ribozyme
mCherry sensor, and does it in the published 2006 construct that works?

See **[PLAN.md](PLAN.md)** for the full plan, the literature extraction and the metric
design. Start at Step 1.

## Quick start

```bash
pip install -r requirements.txt
python verify_references.py      # must pass before anything else
```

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
