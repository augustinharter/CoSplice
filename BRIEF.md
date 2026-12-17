# Project brief — split *Tetrahymena* ribozyme RNA sensor

This file states the problem and the available resources **only**. It deliberately
contains no analysis, no results and no conclusions, so it can be handed to an
independent analyst (human or model) whose output can then be compared against ours.

---

## 1. The biological system

A *trans*-splicing RNA sensor based on the ***Tetrahymena* group I intron ribozyme**.

The general idea of this class of device: the ribozyme is distributed across **two
separate RNA transcripts**. Neither transcript alone should produce output. When the
two are brought together — in a sensor, by both binding a **target/input RNA** — the
ribozyme assembles and performs a *trans*-splicing reaction that joins a **split
reporter protein** coding sequence back into one continuous ORF, producing signal.

Key sub-parts of such constructs, for orientation:
- **ribozyme core** — the catalytic group I intron. Canonical helices P1–P9.
- **IGS** (internal guide sequence) — short sequence that base-pairs the 5′ exon and
  positions the splice site (forms helix **P1**).
- **guides** — antisense sequences that base-pair the target/input RNA, used to
  co-localise the two transcripts.
- **split reporter** — e.g. GFP divided between the two transcripts.

## 2. The specific construct under investigation

A sensor named **SRau50**, designed by a colleague (Nina), intended to detect
**mCherry mRNA** and produce **sfGFP** fluorescence. **It does not work in the lab**
(no/insufficient signal). The cause is unknown.

Three sequences are provided (FASTA, in `data/`, not committed to git):

| file | length | what it is |
|---|---|---|
| `*-SRau50L4.fa` | 403 bp | transcript "Half A" |
| `*-SRau50R4.fa` | 852 bp | transcript "Half B" |
| `*-mCherry.fa`  | 711 bp | the intended target RNA |

The internal composition of the two halves is **not specified here on purpose** —
determining what each half actually contains (which segments, in which order, in which
orientation, and how they map onto the canonical ribozyme numbering) is part of the
task.

## 3. The question

**Open-ended: why might this construct fail, and what should be changed?**

One hypothesis that motivated the work was that *the payload (reporter) or the target
RNA interferes with the folding of the ribozyme core*. That is a hypothesis to be
tested, **not** an assumption — it may be right, partly right, or wrong, and other
explanations are equally admissible.

Useful sub-questions (not exhaustive, not prioritised):
- Does the ribozyme core fold correctly in these constructs?
- Do the two halves actually associate? Does the target bring them together?
- Is the splice junction/P1 able to form? Does the reporter reconstitute in frame?
- Is any observed effect specific, or just what any sequence of this size would do?
- How much can a secondary-structure method legitimately tell you here at all?

## 4. Reference material (use these — don't re-derive)

**Positive/negative control series — the one published dataset with known activities:**

> Hasegawa S. & Rao J. (2006) *Modulating the splicing activity of Tetrahymena
> ribozyme via RNA self-assembly.* **FEBS Letters 580:1592–1596.**
> doi:10.1016/j.febslet.2006.01.090

Contains a construct series spanning dead → fully active, with measured enzymatic
activity, built on a *Tetrahymena* intron inserted into TEM-1 β-lactamase (Rz156).
Includes deliberate negative controls (a catalytically dead point mutant, a deletion
mutant, and a mis-assembly control). The paper gives a construct **recipe**, not a
sequence table — the appended sequences are specified as coordinate ranges of the
DsRed cDNA, so they must be reconstructed.

**The architecture SRau50 is derived from:**

> Gambill L., Staubus A., Mo K.W., Ameruoso A. & Chappell J. (2023) *A split ribozyme
> that links detection of a native RNA to orthogonal protein outputs.*
> **Nature Communications** 14, 543. doi:10.1038/s41467-023-36073-3

Main text gives design rules and a thermodynamic model. **Supplementary Information**
(`41467_2023_36073_MOESM1_ESM.pdf`) contains the full part sequences — Supplementary
Tables 1–5 (plasmid architectures, RNA inputs, guide sequences, and all other parts
incl. the ribozyme, IGS variants, P1 loops, stems and sfGFP), plus Supplementary
Note 1 (how to design the system for a new RNA input) and Supplementary Note 2 (the
thermodynamic model and the exact free-energy terms/settings used).

**Experimental ground-truth structure:**

- PDB **7EZ0** — *Tetrahymena* ribozyme, apo (cryo-EM)
- PDB **7EZ2** — substrate-bound (cryo-EM)

Both are vendored in `refs/` as `.cif`. For chain N the author numbering corresponds
to the canonical 414-nt intron numbering.

**Sequence references** (vendored in `refs/`):
- `tetrahymena_intron_V01416.gb` — the intron. Note: canonical intron position =
  V01416 feature index + 1.
- `TEM1_bla_cds.fasta`, `DsRed2_cds.fasta` — for reconstructing the 2006 series.

## 5. Environment

- **No outbound network** to NCBI/RCSB — everything needed is vendored in `refs/`.
- **ViennaRNA 2.8.0** Python API is installed. NUPACK is **not**.
- Also available: Biopython, pandas, numpy, matplotlib, `rnapolis` (for extracting
  base pairs from the PDB/mmCIF files).
- Python 3, Linux. See `requirements.txt`.

## 6. Practical notes that save time

These are tool/numerical gotchas, not findings:

- Multi-strand folding in ViennaRNA uses `RNA.fold_compound("seqA&seqB&seqC")`.
- For long sequences the partition function overflows and returns a sentinel value
  (~`100000`); call `fc.exp_params_rescale(mfe)` before `fc.pf()` to avoid it.
- Group I introns contain **pseudoknots** (notably P3 and P7). ViennaRNA cannot
  represent these. Decide explicitly how to handle them when comparing a prediction
  against the cryo-EM pairs, and state the choice.
- The constructs are large (~1.5–1.8 kb); folding the full assembly is slow but
  tractable. Be aware that per-helix probabilities in a large molecule are not
  directly comparable to those of a short isolated fragment.

## 7. Suggested output

Whatever is defensible. For comparability it helps to state:
1. What each transcript of SRau50 actually contains, and its coordinate mapping.
2. Whether and how the method was validated before conclusions were drawn from it.
3. What the method can and cannot resolve in this system.
4. Any concrete, testable design changes, with the reasoning.

---

*Nothing in this file should be read as indicating an expected answer.*
