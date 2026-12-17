# SETUP — split *Tetrahymena* ribozyme RNA sensor

You are being handed a self-contained working directory. Everything needed is in it.
Read this file, set up the environment, do the work, produce the deliverables in §6.

This file contains **no results and no conclusions** — the analysis has not been done
for you, and nothing here should be read as hinting at an expected answer.

---

## 1. What you are given

```
./SETUP.md            this file
./requirements.txt    python dependencies
./data/               the three sequences under investigation (FASTA)
./refs/               vendored reference files (structures + sequences)
```

There is no analysis code. Write your own.

## 2. Environment setup

```bash
python3 -m venv .venv && source .venv/bin/activate
pip install -r requirements.txt
```

Notes:
- **There is no outbound network access** to NCBI / RCSB / PDB. Do not try to download
  anything — every reference you need is already vendored in `refs/`.
- **ViennaRNA** (python API, `import RNA`) is the available folding engine.
  **NUPACK is not available.** If a published method you want to reproduce specifies
  NUPACK, use ViennaRNA and say so.
- `rnapolis` is included for extracting base pairs from mmCIF structure files.
- Python 3, Linux.

Sanity check:
```bash
python -c "import RNA; print(RNA.__version__)"
```

## 3. The biological system

A ***trans*-splicing RNA sensor** built on the ***Tetrahymena* group I intron
ribozyme**.

The general principle of this device class: the ribozyme is distributed across **two
separate RNA transcripts**. Neither transcript alone should give output. When both are
brought together — in a sensor, by both binding a **target/input RNA** — the ribozyme
assembles and catalyses a *trans*-splicing reaction that joins a **split reporter
protein** coding sequence into one continuous ORF, producing signal.

Vocabulary for orientation:
- **ribozyme core** — the catalytic group I intron; canonical helices P1–P9.
- **IGS** (internal guide sequence) — short sequence that base-pairs the 5′ exon and
  positions the splice site (forms helix **P1**).
- **guides** — antisense sequences that base-pair the target RNA, used to co-localise
  the two transcripts.
- **split reporter** — e.g. GFP divided across the two transcripts.

## 4. The specific problem

A sensor named **SRau50**, designed to detect **mCherry mRNA** and output **sfGFP**
fluorescence. **It does not work in the lab** — no / insufficient signal. The cause is
unknown.

`data/` contains:

| file | length | what it is |
|---|---|---|
| `*-SRau50L4.fa` | 403 bp | transcript "Half A" |
| `*-SRau50R4.fa` | 852 bp | transcript "Half B" |
| `*-mCherry.fa`  | 711 bp | the intended target RNA |

**The internal composition of the two halves is deliberately not specified.**
Working out what each transcript actually contains — which segments, in what order, in
what orientation, and how they map onto canonical ribozyme numbering — is part of the
task. Do not assume the construct matches any published layout until you have checked.

### The question

**Open-ended: why might this construct fail, and what should be changed?**

One hypothesis that motivated the project is that *the reporter payload or the target
RNA interferes with folding of the ribozyme core*. Treat that as **a hypothesis to be
tested, not an assumption.** It may be right, partly right, or wrong, and other
explanations are equally admissible.

Possible sub-questions (not exhaustive, not prioritised, not necessarily all relevant):
- Does the ribozyme core fold correctly in these constructs?
- Do the two halves associate? Does the target actually bring them together?
- Can the splice junction / P1 form? Does the reporter reconstitute in frame?
- Is any effect you measure *specific*, or just what any sequence of that size would do?
- How much can a secondary-structure method legitimately resolve in this system at all?

## 5. Reference material — use these, don't re-derive

### 5.1 A published construct series with known activities

> Hasegawa S. & Rao J. (2006) *Modulating the splicing activity of Tetrahymena ribozyme
> via RNA self-assembly.* **FEBS Letters 580:1592–1596.**
> doi:10.1016/j.febslet.2006.01.090

A construct series spanning **dead → fully active with measured enzymatic activity**,
built on a *Tetrahymena* intron inserted into TEM-1 β-lactamase (construct "Rz156").
Includes deliberate negative controls: a catalytically dead point mutant, a deletion
mutant, and a mis-assembly control.

The paper specifies a **recipe, not a sequence table** — the appended sequences are
given as coordinate ranges of the DsRed cDNA, so they have to be reconstructed from
`refs/DsRed2_cds.fasta` and `refs/TEM1_bla_cds.fasta`.

This series is the only thing available that ties structure predictions to *known
experimental outcomes*. How (or whether) you use it is your call.

### 5.2 The published architecture family SRau50 appears to belong to

> Gambill L., Staubus A., Mo K.W., Ameruoso A. & Chappell J. (2023) *A split ribozyme
> that links detection of a native RNA to orthogonal protein outputs.*
> **Nature Communications** 14, 543. doi:10.1038/s41467-023-36073-3

- Main text: design rules and a thermodynamic model relating sequence to output.
- **Supplementary Information** (`41467_2023_36073_MOESM1_ESM.pdf`): the full part
  sequences — Supplementary Tables 1–5 (plasmid architectures, RNA inputs, guide
  sequences, and all other parts incl. ribozyme, IGS variants, P1 loops, stems, sfGFP),
  plus **Supplementary Note 1** (designing the system for a new RNA input) and
  **Supplementary Note 2** (the thermodynamic model, its free-energy terms and the exact
  settings used).

Both PDFs are **not** included in this bundle — ask the person who handed it to you for
them if you need them, rather than guessing at their contents.

### 5.3 Experimental ground-truth structure

In `refs/`:
- `7EZ0.cif` — *Tetrahymena* ribozyme, apo (cryo-EM)
- `7EZ2.cif` — substrate-bound (cryo-EM)

For **chain N**, the author numbering corresponds to the canonical 414-nt intron
numbering.

### 5.4 Sequence references

In `refs/`:
- `tetrahymena_intron_V01416.gb` — the intron.
  **Convention:** canonical intron position = V01416 feature index **+ 1**.
- `TEM1_bla_cds.fasta` — TEM-1 β-lactamase CDS (for the 2006 series).
- `DsRed2_cds.fasta`, `AY640628_DsRed2N1_vector.gb` — DsRed2 (for the 2006 series).
- `pBR322_J01749_TEM1bla.gb` — β-lactamase in its vector context.

## 6. Deliverables

Whatever you can defend. For the results to be comparable against an independent
analysis, please state explicitly:

1. **Construct anatomy** — what each SRau50 transcript contains, with coordinate
   mapping onto canonical ribozyme numbering, and how you determined it.
2. **Method validation** — whether, and how, you checked that your method produces
   trustworthy answers *before* drawing conclusions from it. If you did not validate,
   say so.
3. **Resolution limits** — what your method can and cannot distinguish in this system;
   any noise floor or negative controls you established.
4. **Findings** — what you think is wrong (or that nothing detectable is), with the
   supporting numbers.
5. **Recommendations** — concrete, testable design changes, with reasoning.
6. **Reproducibility** — your code, and the commands to re-run it end to end.

## 7. Practical gotchas (tool-level, not hints)

These are numerical/API traps that cost time. They imply nothing about the answer.

- Multi-strand folding: `RNA.fold_compound("seqA&seqB&seqC")`.
- For long sequences the partition function **overflows** and returns a sentinel
  (~`100000`). Call `fc.exp_params_rescale(mfe)` before `fc.pf()` to avoid it.
- Group I introns contain **pseudoknots** (notably P3 and P7). ViennaRNA cannot
  represent them. Decide explicitly how to handle them when comparing predictions to
  the cryo-EM base pairs, and state your choice — it materially affects any
  agreement score.
- These constructs are large (~1.5–1.8 kb). Full-assembly folding is slow but
  tractable; budget minutes, not seconds.
- Base-pair probabilities for a helix inside a large molecule are **not** directly
  comparable to the same helix in a short isolated fragment. Be careful what you
  compare to what.
- mmCIF files contain multiple chains and non-canonical pairs; check what you are
  extracting from `refs/*.cif` before trusting it.

---

*Nothing in this file indicates an expected answer. Reach your own.*
