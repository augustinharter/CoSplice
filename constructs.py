#!/usr/bin/env python3
"""Step 1 — sequences, coordinate maps, and the 2006 construct series.

Everything is expressed in CANONICAL 414-nt intron numbering (see
verify_references.py).  A `Construct` is two RNA strands (Half A, Half B) each
assembled from labelled `Segment`s, so every nucleotide carries provenance and,
where it is ribozyme, an intron coordinate.  Downstream code folds the strands
and maps base pairs back onto intron positions through `Construct.intron_map`.

Status of the three sequence sources
------------------------------------
* Reference ribozyme + intron frame : vendored, exact (refs/, 7EZ0, V01416).
* 2006 Rz156 series                 : RECONSTRUCTED from the plan's recipe
  (Hasegawa & Rao 2006).  The architecture, the split site, the Bla insertion
  point and the DsRed2 clamp *regions* are pinned (verify_references.py); the
  12-nt restriction/linker on each clamp and the sense/antisense assignment are
  modelled, not transcribed from the paper (network to NCBI/RCSB is blocked, and
  the paper's supplementary sequences are not vendored).  Step 5 (validate_2006)
  is exactly the test of whether this reconstruction is faithful enough to use.
* Nina's Half A / Half B / mCherry  : NOT YET PROVIDED.  Drop them into
  `NINA_INPUT` (or load_nina_from) and the ON-state machinery lights up.
"""
from __future__ import annotations

import re
from dataclasses import dataclass, field

from Bio import SeqIO
from Bio.Seq import Seq

REFS = "refs"
V01416_OFFSET = 1  # canonical intron position = V01416 "intron" feature index + 1

COMP = {"A": "U", "U": "A", "G": "C", "C": "G", "N": "N"}


def revcomp(s: str) -> str:
    return "".join(COMP[c] for c in reversed(s))


# --------------------------------------------------------------------------- #
# Reference sequences
# --------------------------------------------------------------------------- #
def intron_rna() -> str:
    r = SeqIO.read(f"{REFS}/tetrahymena_intron_V01416.gb", "genbank")
    f = [x for x in r.features if x.type == "intron"][0]
    return str(f.extract(r.seq)).upper().replace("T", "U")


def _dna(path: str) -> str:
    return str(next(SeqIO.parse(f"{REFS}/{path}", "fasta")).seq).upper()


INTRON = intron_rna()                 # canonical 1..414 (feature idx + 1)
BLA = _dna("TEM1_bla_cds.fasta")      # 861 nt, DNA
DSRED = _dna("DsRed2_cds.fasta")      # 678 nt, DNA


def icanon(a: int, b: int | None = None) -> str:
    """Intron RNA slice, 1-based inclusive, in canonical numbering."""
    b = a if b is None else b
    return INTRON[a - V01416_OFFSET - 1 : b - V01416_OFFSET]


# --------------------------------------------------------------------------- #
# Landmarks (canonical intron numbering)
# --------------------------------------------------------------------------- #
IGS = (22, 27)              # internal guide sequence, GCCGCU in Rz156 / GGAGGG native
SPLIT = (43, 44)            # L2 of the P2 stem-loop: the trans split
RZ_SPAN = (22, 414)         # the L-21 ScaI ribozyme as present in the construct
G_BINDING = 264             # omega-G binding site; LBrd = G264A
P7_PARTNER = 311            # C311, pairs G264
LBRDEL = (238, 331)         # 94-nt catalytic deletion (trivially-dead control)

# Rz156 reporter (beta-lactamase) split
BLA_SPLICE = 156            # 5' exon = bla 1..156 (ends AGCGGU, U = splice site)


# --------------------------------------------------------------------------- #
# Segment / Construct model
# --------------------------------------------------------------------------- #
@dataclass
class Segment:
    """A labelled run of RNA on one half, with optional intron coordinates."""
    role: str                      # reporter5 | reporter3 | rz5 | rz3 | clamp | guide
    seq: str                       # RNA, uppercase
    intron_from: int | None = None # canonical intron pos of seq[0] (ribozyme only)

    def __post_init__(self):
        self.seq = self.seq.upper().replace("T", "U")

    def intron_positions(self) -> list[int | None]:
        if self.intron_from is None:
            return [None] * len(self.seq)
        return list(range(self.intron_from, self.intron_from + len(self.seq)))


@dataclass
class Construct:
    name: str
    half_a: list[Segment]          # 5' half:  [reporter5][rz5][clamp/guideA]
    half_b: list[Segment]          # 3' half:  [clamp/guideB][rz3][reporter3]
    note: str = ""
    target: str | None = None      # scaffold RNA for the ON state (Nina only)
    reconstructed: bool = True

    # ---- strand strings -------------------------------------------------- #
    def seq_a(self) -> str:
        return "".join(s.seq for s in self.half_a)

    def seq_b(self) -> str:
        return "".join(s.seq for s in self.half_b)

    def _map(self, half: list[Segment]) -> list[int | None]:
        out: list[int | None] = []
        for s in half:
            out += s.intron_positions()
        return out

    def intron_map(self, strand: str) -> list[int | None]:
        """Per-nucleotide canonical intron position, or None for non-ribozyme."""
        return self._map(self.half_a if strand == "a" else self.half_b)

    # ---- folding states (lists of strands for RNA.fold_compound) --------- #
    def states(self) -> dict[str, list[str]]:
        a, b = self.seq_a(), self.seq_b()
        st = {
            "A_alone": [a],
            "B_alone": [b],
            "AB": [a, b],            # OFF state (functional state for the 2006 series)
        }
        if self.target:
            st["AB_target"] = [a, b, self.target]  # Nina's ON state
            st["target_alone"] = [self.target]
        return st

    def p1_anchor_local(self) -> tuple[int, int] | None:
        """Half-A local 0-based indices (splice-site U, IGS G) that form the P1
        G.U wobble: the last nt of reporter5 and the first nt of the rz5 IGS.
        None when the construct has no explicit reporter5/rz5 boundary (Nina,
        until segment lengths are supplied)."""
        rep5 = next((s for s in self.half_a if s.role == "reporter5"), None)
        rz5 = next((s for s in self.half_a if s.role == "rz5"), None)
        if rep5 is None or rz5 is None:
            return None
        off = 0
        for s in self.half_a:
            if s is rep5:
                u_local = off + len(s.seq) - 1
            if s is rz5:
                g_local = off
            off += len(s.seq)
        return (u_local, g_local)

    def summary(self) -> str:
        la, lb = len(self.seq_a()), len(self.seq_b())
        clamp = sum(len(s.seq) for h in (self.half_a, self.half_b)
                    for s in h if s.role in ("clamp", "guide"))
        return (f"{self.name:7s} |A|={la:5d} |B|={lb:5d} appended={clamp:4d} "
                f"{'[recon]' if self.reconstructed else '[given]'} {self.note}")


# --------------------------------------------------------------------------- #
# Ribozyme fragments (exact, from the intron frame)
# --------------------------------------------------------------------------- #
# In Rz156 the native IGS (GGAGGG, 22-27) is re-engineered to GCCGCU to match the
# bla insertion site.  We apply that edit to the 5' fragment so the construct's P1
# pairs the bla splice-site U, as the paper's Scheme 1 requires.
RZ5 = icanon(RZ_SPAN[0], SPLIT[0])   # canonical 22..43  (IGS + through L2 split)
RZ3 = icanon(SPLIT[1], RZ_SPAN[1])   # canonical 44..414 (rest of the ribozyme)

IGS_RZ156 = "GCCGCU"                 # re-engineered guide for the bla site
assert RZ5[:6] == "GGAGGG"           # native IGS occupies the first 6 nt of rz5
RZ5_RZ156 = IGS_RZ156 + RZ5[6:]      # swap native IGS -> Rz156 IGS


# --------------------------------------------------------------------------- #
# The 2006 clamp (appended duplex) length series
# --------------------------------------------------------------------------- #
# DsRed2 source regions (A of ATG = nt 1) + a 12-nt restriction/linker on each,
# giving the paper's appended lengths.  Half A carries the sense clamp; Half B
# carries its reverse complement, so the two tails hybridise into one duplex that
# bridges the 43/44 split and co-localises the halves.
LINKER5 = "GAAUUCGGUACC"             # 12 nt, modelled EcoRI/KpnI-style linker (5' side)
LINKER3 = "GGUACCGAAUUC"             # 12 nt, modelled linker (3' side)
assert len(LINKER5) == 12 and len(LINKER3) == 12

CLAMP_REGIONS = {                    # name: (DsRed2 1-based start, end) -> paper length
    "Z": None,
    "S": (61, 90),    # -> 42 nt
    "M": (61, 149),   # -> 101 nt
    "L": (61, 259),   # -> 211 nt
}


def _clamp_sense(key: str) -> str:
    reg = CLAMP_REGIONS[key]
    if reg is None:
        return ""
    core = DSRED[reg[0] - 1 : reg[1]].replace("T", "U")
    return (LINKER5 + core + LINKER3)[: len(core) + 12]  # exactly region+12 nt


def _reporter_segs_bla():
    bla_rna = BLA.replace("T", "U")
    rep5 = Segment("reporter5", bla_rna[:BLA_SPLICE])          # Bla I,  1..156
    rep3 = Segment("reporter3", bla_rna[BLA_SPLICE:])          # Bla II, 157..861
    return rep5, rep3


def build_2006_series() -> dict[str, Construct]:
    rep5, rep3 = _reporter_segs_bla()
    seg_rz5 = Segment("rz5", RZ5_RZ156, intron_from=RZ_SPAN[0])
    seg_rz3 = Segment("rz3", RZ3, intron_from=SPLIT[1])

    out: dict[str, Construct] = {}

    def make(name, key, note, b_clamp_sense=None, g264a=False):
        sense = _clamp_sense(key)
        # Half A tail: sense clamp.  Half B tail: reverse complement (so they pair).
        a_tail = sense
        b_tail = revcomp(sense) if b_clamp_sense is None else b_clamp_sense
        rz3seq = RZ3
        rz3_from = SPLIT[1]
        if g264a:
            # G264 -> A, in canonical numbering, within rz3 (starts at 44)
            idx = G_BINDING - SPLIT[1]
            assert RZ3[idx] == "G"
            rz3seq = RZ3[:idx] + "A" + RZ3[idx + 1 :]
        half_a = [rep5, seg_rz5] + ([Segment("clamp", a_tail)] if a_tail else [])
        half_b = ([Segment("clamp", b_tail)] if b_tail else []) + \
                 [Segment("rz3", rz3seq, intron_from=rz3_from), rep3]
        return Construct(name, half_a, half_b, note=note)

    out["ZAZB"] = make("ZAZB", "Z", "0 nt appended (only reserved P2 bp); no activity")
    out["SASB"] = make("SASB", "S", "42 nt clamp; 19x below LA/LB")
    out["MAMB"] = make("MAMB", "M", "101 nt clamp; ~1/2 LA/LB")
    out["LALB"] = make("LALB", "L", "211 nt clamp; functional reference, 46x over control")

    # LBNB: LB's half B is normal (antisense tail); the A-side partner carries the
    # 211 nt in the WRONG (sense-matching) orientation, so the two tails are
    # identical rather than complementary and cannot hybridise -> mis-assembly.
    nb_sense = _clamp_sense("L")
    out["LBNB"] = make("LBNB", "L", "211 nt but sense/sense -> cannot assemble (control)",
                       b_clamp_sense=revcomp(nb_sense))  # make B-tail == A-tail
    # overwrite B tail to equal the A tail (both 'sense') so they don't pair
    out["LBNB"].half_b[0] = Segment("clamp", nb_sense)

    # LBrd: single point mutation G264A in the G-binding site; structurally identical
    # to LALB, catalytically dead.  The specificity trap.
    out["LBrd"] = make("LBrd", "L", "G264A (dead, structurally identical to LALB)", g264a=True)

    # LBrdel: 94-nt catalytic deletion 238..331; trivially wrecked (known blind spot).
    rdel_rz3 = (icanon(SPLIT[1], LBRDEL[0] - 1) + icanon(LBRDEL[1] + 1, RZ_SPAN[1]))
    half_a = [rep5, seg_rz5, Segment("clamp", _clamp_sense("L"))]
    half_b = [Segment("clamp", revcomp(_clamp_sense("L"))),
              Segment("rz3_del", rdel_rz3, intron_from=SPLIT[1]), rep3]
    out["LBrdel"] = Construct("LBrdel", half_a, half_b,
                              note="delta 238-331 (94 nt); trivially dead control")
    return out


# --------------------------------------------------------------------------- #
# Nina's construct (populate when sequences arrive)
# --------------------------------------------------------------------------- #
# Nina's actual sensor (SRau50), parsed from data/*.fa.  Lower-case runs in the
# FASTA mark the antisense guides; the ribozyme is located by alignment to the
# intron frame.  Architecture discovered from the sequences:
#   Half A : [sfGFP 5' exon, res 1-115]-[guide A, antisense mCherry]
#   Half B : [guide B, antisense mCherry]-[re-engineered IGS]-[intact ribozyme
#            canonical 27-414]-[sfGFP 3' exon]
#   Target : mCherry mRNA; guide A and guide B bind adjacent sites to co-localise.
# i.e. a trans-splicing design with an INTACT ribozyme on Half B (not a 43/44
# split-ribozyme).  Fill via load_nina_from(...).
NINA_INPUT: dict[str, str] = {}

NINA_FASTA = {
    "half_a": "data/5f4a3503-SRau50L4.fa",
    "half_b": "data/56833e3f-SRau50R4.fa",
    "target": "data/de408abc-mCherry.fa",
}


def _lower_runs(seq: str):
    runs, i = [], 0
    while i < len(seq):
        if seq[i].islower():
            j = i
            while j < len(seq) and seq[j].islower():
                j += 1
            runs.append((i, j)); i = j
        else:
            i += 1
    return runs


def _intron_align(seq: str, k: int = 25):
    """Return (seq_start, seq_end, canonical_start) of the ribozyme in `seq`, or
    None, by anchored exact-substring alignment to the intron frame."""
    intron = INTRON.replace("U", "T")
    s = seq.upper().replace("U", "T")
    anchors = [(a, intron.find(s[a:a + k])) for a in range(len(s) - k)]
    anchors = [(a, j) for a, j in anchors if j >= 0]
    if not anchors:
        return None
    a0, j0 = anchors[0]
    aN, jN = anchors[-1]
    return a0, aN + k, (j0 + 1) + V01416_OFFSET  # canonical of seq[a0]


def build_nina() -> Construct | None:
    if not {"half_a", "half_b"} <= set(NINA_INPUT):
        return None
    a_raw, b_raw = NINA_INPUT["half_a"], NINA_INPUT["half_b"]
    a = a_raw.upper().replace("T", "U")
    b = b_raw.upper().replace("T", "U")
    tgt = NINA_INPUT.get("target")
    tgt = tgt.upper().replace("T", "U") if tgt else None

    # Half A: trailing lower-case run = guide A; everything before = GFP 5' exon.
    runsA = _lower_runs(a_raw)
    gA = runsA[-1] if runsA else (len(a_raw), len(a_raw))
    half_a = [Segment("reporter5", a[:gA[0]]),
              Segment("guide", a[gA[0]:gA[1]])]

    # Half B: leading lower-case run = guide B; then the stretch up to the intron
    # alignment = re-engineered IGS; then the ribozyme (intron_from = canonical
    # start); then the GFP 3' exon.
    runsB = _lower_runs(b_raw)
    gB = runsB[0] if runsB else (0, 0)
    rz = _intron_align(b_raw)
    if rz is None:
        return None
    rz_s, rz_e, canon_start = rz
    half_b = [Segment("guide", b[gB[0]:gB[1]]),
              Segment("igs", b[gB[1]:rz_s]),
              Segment("rz3", b[rz_s:rz_e], intron_from=canon_start),
              Segment("reporter3", b[rz_e:])]
    half_b = [s for s in half_b if s.seq]

    return Construct("Nina", half_a, half_b, note="SRau50 trans-splicing sensor",
                     target=tgt, reconstructed=False)


def load_nina_from(path_a=None, path_b=None, path_target=None):
    """Load Nina's halves + target into NINA_INPUT (defaults to NINA_FASTA)."""
    NINA_INPUT["half_a"] = str(next(SeqIO.parse(path_a or NINA_FASTA["half_a"], "fasta")).seq)
    NINA_INPUT["half_b"] = str(next(SeqIO.parse(path_b or NINA_FASTA["half_b"], "fasta")).seq)
    pt = path_target or NINA_FASTA.get("target")
    if pt:
        NINA_INPUT["target"] = str(next(SeqIO.parse(pt, "fasta")).seq)


# Auto-load Nina's construct if the FASTA files are present.
import os as _os
if all(_os.path.exists(p) for p in NINA_FASTA.values()):
    try:
        load_nina_from()
    except Exception:
        pass


def all_constructs() -> dict[str, Construct]:
    cs = build_2006_series()
    nina = build_nina()
    if nina is not None:
        cs["Nina"] = nina
    return cs


# --------------------------------------------------------------------------- #
if __name__ == "__main__":
    print("Ribozyme fragments (canonical intron numbering):")
    print(f"  rz5  22..43   {len(RZ5)} nt  native IGS {RZ5[:6]} -> Rz156 {RZ5_RZ156[:6]}")
    print(f"  rz3  44..414  {len(RZ3)} nt")
    print(f"  splice-site U : bla nt {BLA_SPLICE} (5'exon ends "
          f"{BLA.replace('T','U')[BLA_SPLICE-6:BLA_SPLICE]})")
    print()
    print("Appended clamp lengths (DsRed2 region + 12 nt linker):")
    for k in ("Z", "S", "M", "L"):
        print(f"  {k}: {len(_clamp_sense(k)):4d} nt")
    print()
    print("2006 construct series:")
    for c in build_2006_series().values():
        print("  " + c.summary())
    nina = build_nina()
    print("\nNina:", "LOADED — " + nina.summary() if nina else
          "not provided (paste Half A / Half B / mCherry into NINA_INPUT)")
