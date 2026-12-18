#!/usr/bin/env python3
"""The three RNA-sensing constructs, built in one common frame so ViennaRNA
sees them the same way.

Each sensor is: two RNA halves that do nothing on their own, plus a target RNA
whose job is to hold them together.  The differences between the three are
reporter, split site, and -- the parameter this project is about -- the length
of the antisense arm on each half.

Provenance, stated per construct (this matters; do not let it get lost):

  CBC200 / CBC110 / CBC60   Hasegawa, Gowrishankar & Rao, ChemBioChem 2006.
      RECONSTRUCTED from the paper's recipe.  Exact here: the Tetrahymena intron
      frame (V01416), the TEM-1 bla CDS, the DsRed2 CDS the arms are antisense
      to, the Rz156 IGS (GCCGCU), the 5-nt gap and the 6-nt linker.  Modelled
      here: the split nucleotide (taken as the P2 loop 43/44, as in the
      preliminary FEBS paper) and which DsRed2 window the arms were aimed at.

  RENDR15                   Gambill et al., Nat Commun 2023, split-15 toehold.
      Parts EXACT, transcribed from Supplementary Tables 1 & 5: Ribozyme (387
      nt), P1_loop_03, Stem_01/Stem_02, Guide_05/Guide_06.  Assembly modelled:
      the sfGFP exons are taken from SRau50 (same protein) and cut after nt 199,
      the unique register in the whole CDS where IGS_01 makes a 6-bp P1 with a
      G.U wobble on the splice site (codon 67 -- the validated chromophore
      split), and the RNA input is the window the supplementary guides are the
      reverse complement of.

  SRau50                    Nina's sensor.  EXACT, as supplied (data/*.fa).

The arm-length series SRau50_110 / SRau50_200 is SRau50 with its guides
extended along mCherry and nothing else changed -- the single-variable test of
the ChemBioChem dose-response.
"""
from __future__ import annotations

from dataclasses import replace

from constructs import (BLA, BLA_SPLICE, DSRED, RZ3, RZ5_RZ156, RZ_SPAN, SPLIT,
                        Construct, Segment, build_nina, revcomp)
from rendr_compare import RENDR

LINKER_A = "GGAUCA"                 # RENDR Stem_01, used as the 6-nt junction element
LINKER_B = "UGAUCC"                 # RENDR Stem_02 = revcomp(Stem_01)
assert revcomp(LINKER_A) == LINKER_B

GAP = 5                             # nt between the two target footprints, both papers


PAIRS_OK = {("A", "U"), ("U", "A"), ("G", "C"), ("C", "G"), ("G", "U"), ("U", "G")}


def _p1_cut(cds: str, igs: str) -> int:
    """The split site an IGS implies: the cut that gives the longest P1 helix
    with a G.U wobble sitting on the 5' splice site, as every group I intron has.
    Returns the number of nucleotides in the 5' exon."""
    best = (0, None)
    for cut in range(6, len(cds)):                 # cut = index of last exon base
        if {cds[cut], igs[0]} != {"G", "U"}:
            continue
        n = 0
        while (n < 10 and cut - n >= 0 and n < len(igs)
               and (cds[cut - n], igs[n]) in PAIRS_OK):
            n += 1
        if n > best[0]:
            best = (n, cut)
    if best[1] is None:
        raise ValueError("no P1 register found for this IGS")
    return best[1] + 1


def rna(s: str) -> str:
    return s.upper().replace("T", "U")


# --------------------------------------------------------------------------- #
# Arm construction: two antisense arms onto adjacent windows of a target CDS
# --------------------------------------------------------------------------- #
def arm_pair(target: str, arm_len: int, centre: int | None = None):
    """Return (armA, armB, siteA, siteB, window) for two antisense arms that bind
    adjacent windows of `target`, separated by GAP nt, centred on `centre`.

    Geometry (verified against SRau50, which measures out the same way):
      target 5'-[ site A ]--GAP--[ site B ]-3'
      half A 3' end carries armA; half B 5' end carries armB.
    """
    t = rna(target)
    span = 2 * arm_len + GAP
    if centre is None:
        centre = len(t) // 2
    a0 = max(0, min(len(t) - span, centre - span // 2))
    a1 = a0 + arm_len
    b0 = a1 + GAP
    b1 = b0 + arm_len
    armA = revcomp(t[a0:a1])
    armB = revcomp(t[b0:b1])
    return armA, armB, (a0, a1), (b0, b1), t[a0:b1]


# --------------------------------------------------------------------------- #
# S1 - ChemBioChem 2006, beta-lactamase reporter, arm length L
# --------------------------------------------------------------------------- #
def build_cbc(arm_len: int = 200, name: str | None = None) -> Construct:
    bla = rna(BLA)
    armA, armB, sA, sB, _ = arm_pair(DSRED, arm_len)
    half_a = [
        Segment("reporter5", bla[:BLA_SPLICE]),              # bla 1..156
        Segment("rz5", RZ5_RZ156, intron_from=RZ_SPAN[0]),   # IGS + 22..43
        Segment("linker", LINKER_A),
        Segment("guide", armA),
    ]
    half_b = [
        Segment("guide", armB),
        Segment("linker", LINKER_B),
        Segment("rz3", RZ3, intron_from=SPLIT[1]),           # 44..414
        Segment("reporter3", bla[BLA_SPLICE:]),
    ]
    c = Construct(name or f"CBC{arm_len}", half_a, half_b,
                  note=f"ChemBioChem 2006 sensor, {arm_len}-nt arms (reconstructed)",
                  target=rna(DSRED))
    c.sites = (sA, sB)
    return c


# --------------------------------------------------------------------------- #
# S2 - RENDR 2023, split-15 toehold, sfGFP reporter
# --------------------------------------------------------------------------- #
def build_rendr15() -> Construct:
    nina = build_nina()
    if nina is None:
        return None
    gfp5_full = next(s.seq for s in nina.half_a if s.role == "reporter5")
    gfp3_full = next(s.seq for s in nina.half_b if s.role == "reporter3")
    gfp_cds = gfp5_full + gfp3_full                      # contiguous sfGFP ORF
    # The split site is not assumed: it is the one position in the whole CDS
    # where RENDR's IGS_01 (GGGUCA) makes a full 6-bp P1 with a G.U wobble on
    # the 5' splice site, which is nt 199 -- inside codon 67, i.e. the residue-66
    # chromophore split the paper describes.
    cut = _p1_cut(gfp_cds, rna(RENDR["IGS_01"]))
    gfp5, gfp3 = gfp_cds[:cut], gfp_cds[cut:]

    g1 = rna(RENDR["Guide_05"])                          # 20 nt, supplementary
    g2 = rna(RENDR["Guide_06"])
    # the RNA input these guides were designed against = the window they are the
    # reverse complement of, in the same 5'-[A]--5nt--[B]-3' geometry
    inp = revcomp(g1) + "AAAAA"[:GAP] + revcomp(g2)

    half_a = [
        Segment("reporter5", gfp5),
        Segment("linker", LINKER_A),
        Segment("guide", g1),
    ]
    # P1_loop_03 is intron 11..21 (one substitution vs wild type); IGS_01 is the
    # re-engineered IGS at 22..27; the supplementary Ribozyme is 28..414.
    half_b = [
        Segment("guide", g2),
        Segment("linker", LINKER_B),
        Segment("igs", rna(RENDR["P1_loop_03"]) + rna(RENDR["IGS_01"])),
        Segment("rz3", rna(RENDR["Ribozyme"]), intron_from=28),
        Segment("reporter3", gfp3),
    ]
    c = Construct("RENDR15", half_a, half_b,
                  note="RENDR 2023 split-15 toehold, exact parts (assembly modelled)",
                  target=inp)
    c.sites = ((0, len(g1)), (len(g1) + GAP, len(g1) + GAP + len(g2)))
    return c


# --------------------------------------------------------------------------- #
# S3 - SRau50, and the same design with longer arms
# --------------------------------------------------------------------------- #
def build_srau(arm_len: int = 50) -> Construct:
    """SRau50 exactly as supplied (arm_len=50), or with its guides extended along
    mCherry to `arm_len`, nothing else changed."""
    nina = build_nina()
    if nina is None:
        return None
    gfp5 = next(s.seq for s in nina.half_a if s.role == "reporter5")
    gA = next(s.seq for s in nina.half_a if s.role == "guide")
    gB = next(s.seq for s in nina.half_b if s.role == "guide")
    igs = next(s.seq for s in nina.half_b if s.role == "igs")
    rzs = next(s for s in nina.half_b if s.role == "rz3")
    gfp3 = next(s.seq for s in nina.half_b if s.role == "reporter3")
    tgt = nina.target

    L = len(LINKER_A)
    tA, tB = gA[L:], gB[:-L]                  # targeting regions, toehold stripped
    # measured footprints of the real guides on mCherry
    a0 = rna(tgt).find(revcomp(tA)); a1 = a0 + len(tA)
    b0 = rna(tgt).find(revcomp(tB)); b1 = b0 + len(tB)
    assert a0 >= 0 and b0 >= 0 and b0 - a1 == GAP, (a0, a1, b0, b1)

    if arm_len != len(tA):
        grow = arm_len - len(tA)
        a0n, b1n = a0 - grow, b1 + grow       # extend outward, keep the 5-nt gap
        if a0n < 0 or b1n > len(tgt):
            raise ValueError(f"mCherry too short for {arm_len}-nt arms")
        tA = revcomp(rna(tgt)[a0n:a1])
        tB = revcomp(rna(tgt)[b0:b1n])
        a0, b1 = a0n, b1n

    half_a = [Segment("reporter5", gfp5),
              Segment("linker", LINKER_A),
              Segment("guide", tA)]
    half_b = [Segment("guide", tB),
              Segment("linker", LINKER_B),
              Segment("igs", igs[len(LINKER_B):] if igs.startswith(LINKER_B) else igs),
              Segment("rz3", rzs.seq, intron_from=rzs.intron_from),
              Segment("reporter3", gfp3)]
    nm = "SRau50" if arm_len == 50 else f"SRau50_{arm_len}"
    c = Construct(nm, half_a, half_b,
                  note=f"Nina's sensor, {arm_len}-nt arms"
                       + ("" if arm_len == 50 else " (arm-length variant)"),
                  target=tgt, reconstructed=(arm_len != 50))
    c.sites = ((a0, a1), (b0, b1))
    return c


# --------------------------------------------------------------------------- #
SENSOR_ORDER = ["CBC60", "CBC110", "CBC200", "RENDR15", "SRau50",
                "SRau50_110", "SRau50_200"]


def all_sensors() -> dict[str, Construct]:
    out = {}
    for L in (60, 110, 200):
        out[f"CBC{L}"] = build_cbc(L)
    r = build_rendr15()
    if r is not None:
        out["RENDR15"] = r
    for L in (50, 110, 200):
        s = build_srau(L)
        if s is not None:
            out[s.name] = s
    return {k: out[k] for k in SENSOR_ORDER if k in out}


if __name__ == "__main__":
    for k, c in all_sensors().items():
        a, b = c.seq_a(), c.seq_b()
        print(f"{k:11s} |A|={len(a):5d} |B|={len(b):5d} |target|={len(c.target):5d} "
              f"total={len(a)+len(b)+len(c.target):5d}  sites={c.sites}")
        print(f"            " + "  ".join(f"{s.role}:{len(s.seq)}" for s in c.half_a)
              + "   ||   " + "  ".join(f"{s.role}:{len(s.seq)}" for s in c.half_b))
