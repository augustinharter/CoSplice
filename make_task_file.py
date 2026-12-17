#!/usr/bin/env python3
"""Generate SRau50_TASK.txt — a single self-contained handoff file."""
import glob, textwrap
from Bio import SeqIO

W = 70


def wrap(s):
    return "\n".join(textwrap.wrap(str(s), W))


def fa(path):
    r = next(SeqIO.parse(path, "fasta"))
    return str(r.seq).upper()


def find(pat):
    m = glob.glob(f"data/*{pat}*.fa")
    if not m:
        raise SystemExit(f"missing {pat}")
    return fa(m[0])


halfA = find("SRau50L4")
halfB = find("SRau50R4")
mch = find("mCherry")
bla = fa("refs/TEM1_bla_cds.fasta")
dsred = fa("refs/DsRed2_cds.fasta")

gb = next(SeqIO.parse("refs/tetrahymena_intron_V01416.gb", "genbank"))
intron = None
for f in gb.features:
    if f.type == "intron":
        intron = str(f.extract(gb.seq)).upper()
assert intron

PROSE = f"""
================================================================================
TASK — diagnose a non-functional split Tetrahymena ribozyme RNA sensor
================================================================================

This is a complete, self-contained task description. Everything needed is in
this file, including all sequences. There is no accompanying directory.

This file contains NO results and NO conclusions. The analysis has not been
done for you, and nothing here should be read as hinting at an expected answer.

--------------------------------------------------------------------------------
1. THE BIOLOGICAL SYSTEM
--------------------------------------------------------------------------------

A trans-splicing RNA sensor built on the Tetrahymena group I intron ribozyme.

The general principle of this device class: the ribozyme is distributed across
TWO separate RNA transcripts. Neither transcript alone should give output. When
both are brought together -- in a sensor, by both binding a target/input RNA --
the ribozyme assembles and catalyses a trans-splicing reaction that joins a
SPLIT REPORTER protein coding sequence into one continuous ORF, giving signal.

Vocabulary, for orientation:
  * ribozyme core -- the catalytic group I intron; canonical helices P1-P9.
  * IGS (internal guide sequence) -- short sequence that base-pairs the 5' exon
    and positions the splice site (forms helix P1).
  * guides -- antisense sequences that base-pair the target RNA, used to
    co-localise the two transcripts.
  * split reporter -- e.g. GFP divided across the two transcripts.

--------------------------------------------------------------------------------
2. THE PROBLEM
--------------------------------------------------------------------------------

A sensor named SRau50, designed to detect mCherry mRNA and output sfGFP
fluorescence. IT DOES NOT WORK IN THE LAB -- no / insufficient signal. The cause
is unknown.

You are given three sequences (section 5): two transcripts ("Half A", "Half B")
and the intended target RNA.

THE INTERNAL COMPOSITION OF THE TWO TRANSCRIPTS IS DELIBERATELY NOT SPECIFIED.
Working out what each one actually contains -- which segments, in what order, in
what orientation, and how they map onto canonical ribozyme numbering -- is part
of the task. Do not assume the construct matches any published layout until you
have checked it against the sequence.

THE QUESTION (open-ended):
    Why might this construct fail, and what should be changed?

One hypothesis that motivated the project is that the reporter payload or the
target RNA interferes with folding of the ribozyme core. Treat this as A
HYPOTHESIS TO BE TESTED, NOT AN ASSUMPTION. It may be right, partly right, or
wrong, and other explanations are equally admissible.

Possible sub-questions (not exhaustive, not prioritised, not necessarily all
relevant):
  * Does the ribozyme core fold correctly in these constructs?
  * Do the two halves associate? Does the target actually bring them together?
  * Can the splice junction / P1 form? Does the reporter reconstitute in frame?
  * Is any effect you measure specific, or just what any sequence of that size
    would do?
  * How much can a secondary-structure method legitimately resolve here at all?

--------------------------------------------------------------------------------
3. LITERATURE -- use these, don't re-derive
--------------------------------------------------------------------------------

3.1 A published construct series with KNOWN experimental activities

    Hasegawa S. & Rao J. (2006) "Modulating the splicing activity of
    Tetrahymena ribozyme via RNA self-assembly." FEBS Letters 580:1592-1596.
    doi:10.1016/j.febslet.2006.01.090

    A construct series spanning dead -> fully active WITH MEASURED ENZYMATIC
    ACTIVITY, built on a Tetrahymena intron inserted into TEM-1 beta-lactamase
    (construct "Rz156"). Includes deliberate negative controls: a catalytically
    dead point mutant, a deletion mutant, and a mis-assembly control.

    The paper gives a RECIPE, NOT A SEQUENCE TABLE -- the appended sequences are
    specified as coordinate ranges of the DsRed cDNA, so they must be
    reconstructed from the DsRed2 and TEM-1 sequences provided in section 5.

    This is the only available link between structure predictions and KNOWN
    experimental outcomes. Whether and how you use it is your call.

3.2 The published architecture family this sensor appears to belong to

    Gambill L., Staubus A., Mo K.W., Ameruoso A. & Chappell J. (2023) "A split
    ribozyme that links detection of a native RNA to orthogonal protein
    outputs." Nature Communications 14, 543. doi:10.1038/s41467-023-36073-3

    Main text: design rules and a thermodynamic model relating sequence to
    output. The SUPPLEMENTARY INFORMATION (41467_2023_36073_MOESM1_ESM.pdf) is
    the important part: Supplementary Tables 1-5 hold the full part sequences
    (plasmid architectures, RNA inputs, guide sequences, and all other parts
    incl. ribozyme, IGS variants, P1 loops, stems and sfGFP); Supplementary
    Note 1 describes designing the system for a new RNA input; Supplementary
    Note 2 gives the thermodynamic model, its free-energy terms and settings.

    Neither PDF is reproduced here (copyright). If you need them, ask the person
    who gave you this file rather than guessing at their contents.

3.3 Experimental ground-truth structure (cryo-EM, Tetrahymena ribozyme)

    PDB 7EZ0 -- apo
    PDB 7EZ2 -- substrate-bound

    Fetch from RCSB (https://files.rcsb.org/download/7EZ0.cif) if you have
    network access; otherwise ask for them. For chain N, author numbering
    corresponds to the canonical 414-nt intron numbering.

--------------------------------------------------------------------------------
4. TOOLING AND PRACTICAL GOTCHAS
--------------------------------------------------------------------------------

Suggested stack: Python 3, ViennaRNA (python API, "import RNA"), Biopython,
numpy/pandas/matplotlib. A tool such as rnapolis or barnaba is useful for
extracting base pairs from mmCIF structures. NUPACK is an alternative folding
engine if you have it; if a published method specifies NUPACK and you use
something else, say so.

The following are numerical/API traps that cost time. They imply NOTHING about
the answer:

  * Multi-strand folding in ViennaRNA: RNA.fold_compound("seqA&seqB&seqC").
  * For long sequences the partition function OVERFLOWS and returns a sentinel
    (~100000). Call fc.exp_params_rescale(mfe) before fc.pf() to avoid it.
  * Group I introns contain PSEUDOKNOTS (notably P3 and P7). ViennaRNA cannot
    represent them. Decide explicitly how to handle them when comparing a
    prediction to the cryo-EM base pairs, and state your choice -- it materially
    affects any agreement score.
  * These constructs are large (~1.5-1.8 kb). Full-assembly folding is slow but
    tractable; budget minutes, not seconds.
  * A base-pair probability for a helix inside a large molecule is NOT directly
    comparable to the same helix in a short isolated fragment. Be careful what
    you compare to what.
  * mmCIF files contain multiple chains and non-canonical pairs; check what you
    are extracting before trusting it.

--------------------------------------------------------------------------------
5. SEQUENCES
--------------------------------------------------------------------------------

All DNA sense strand, 5' -> 3'. Convert to RNA as needed.

Provenance summary:
  * The three SRau50 / mCherry sequences are UNPUBLISHED, supplied directly by
    the construct's designer. They are not in any public database, and they are
    the actual subject of this task.
  * The three reference sequences are extracted from public GenBank records,
    stated per entry below. They are provided so you do not have to fetch them.

--------------------------------------------------------------------------------

>>> SRau50L4 -- sensor transcript "Half A" ({len(halfA)} nt)
    SOURCE: unpublished; provided by the construct's designer as FASTA.
    Verbatim, no edits.
{wrap(halfA)}

>>> SRau50R4 -- sensor transcript "Half B" ({len(halfB)} nt)
    SOURCE: unpublished; provided by the construct's designer as FASTA.
    Verbatim, no edits.
{wrap(halfB)}

>>> mCherry -- the intended target RNA ({len(mch)} nt)
    SOURCE: unpublished; provided by the construct's designer as FASTA.
    Verbatim, no edits. Note it is {len(mch)} nt, so check whether it is a full
    CDS or a fragment before assuming.
{wrap(mch)}

>>> Tetrahymena thermophila group I intron ({len(intron)} nt)
    SOURCE: GenBank V01416 (secondary accession J01235), "Fragments of a
    Tetrahymena gene for 26s rRNA (with intron)", 517 bp. Extracted as the
    "intron" feature (bases 53-465 of that record, 1-based inclusive).

    NUMBERING -- READ THIS, it is a common source of off-by-one errors:
    The canonical Tetrahymena intron numbering runs 1-414, but the V01416
    "intron" feature is {len(intron)} nt and begins at CANONICAL POSITION 2.
    Therefore, for the sequence below:
        canonical position = (1-based index in the sequence below) + 1
    Check your mapping against these anchors:
        canonical 2-11 = AAAUAGCAAU   (the first 10 bases below, as RNA)
        canonical 414  = G            (the last base below)
{wrap(intron)}

>>> TEM-1 beta-lactamase CDS ({len(bla)} nt)
    SOURCE: GenBank AY640628 (pSUPER-hSyn-DsRed2N1-CytB-AS cloning vector,
    4829 bp), the bla / AmpR coding sequence. Extracted CDS only; translates to
    a clean 286-aa protein (MSIQHF..., single stop). TEM-1 bla is also present
    in GenBank J01749 (pBR322) if you want an independent cross-check.
    RELEVANCE: in the 2006 paper the ribozyme is inserted into this gene.
{wrap(bla)}

>>> DsRed2 CDS ({len(dsred)} nt)
    SOURCE: GenBank AY640628, the DsRed2 coding sequence (pDsRed2-N1-derived
    region of that vector). Extracted CDS only.
    RELEVANCE: in the 2006 paper the appended co-localisation sequences are
    specified as coordinate ranges of the DsRed cDNA, so they must be
    reconstructed from this sequence. Be careful about which coordinate frame
    the paper is using (CDS vs vector) and verify rather than assume.
{wrap(dsred)}

--------------------------------------------------------------------------------
6. DELIVERABLES
--------------------------------------------------------------------------------

Whatever you can defend. For your results to be comparable against an
independent analysis of the same problem, please state explicitly:

  1. CONSTRUCT ANATOMY -- what each SRau50 transcript contains, with coordinate
     mapping onto canonical ribozyme numbering, and how you determined it.
  2. METHOD VALIDATION -- whether, and how, you checked that your method gives
     trustworthy answers BEFORE drawing conclusions from it. If you did not
     validate, say so.
  3. RESOLUTION LIMITS -- what your method can and cannot distinguish in this
     system; any noise floor or negative controls you established.
  4. FINDINGS -- what you think is wrong (or that nothing detectable is), with
     the supporting numbers.
  5. RECOMMENDATIONS -- concrete, testable design changes, with reasoning.
  6. REPRODUCIBILITY -- your code, and the commands to re-run it end to end.

================================================================================
Nothing in this file indicates an expected answer. Reach your own.
================================================================================
""".lstrip()

open("SRau50_TASK.txt", "w").write(PROSE)
print("wrote SRau50_TASK.txt")
