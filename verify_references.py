#!/usr/bin/env python3
"""Step 1 anchors: resolve coordinate frames and pin the Rz156 splice site.

Everything downstream is in CANONICAL 414-nt intron numbering (the frame the
2006 paper and the structural literature use).  Run this first; if any
assertion fails, no later coordinate can be trusted.
"""
import re
from Bio import SeqIO
from Bio.Seq import Seq

REFS = "refs"
# canonical intron position = V01416 "intron" feature position + V01416_OFFSET
V01416_OFFSET = 1


def intron_rna():
    r = SeqIO.read(f"{REFS}/tetrahymena_intron_V01416.gb", "genbank")
    f = [x for x in r.features if x.type == "intron"][0]
    return str(f.extract(r.seq)).upper().replace("T", "U")


def canon(rna, a, b=None):
    """1-based inclusive slice in canonical 414-nt intron numbering."""
    b = b or a
    return rna[a - V01416_OFFSET - 1 : b - V01416_OFFSET]


def main():
    rna = intron_rna()
    assert len(rna) + V01416_OFFSET == 414, len(rna)

    # --- frame checks -----------------------------------------------------
    assert canon(rna, 22, 27) == "GGAGGG", "IGS at 22-27"
    assert canon(rna, 414) == "G", "omega-G at the intron 3' end"
    assert canon(rna, 264) == "G", "guanosine-binding site G264 (LBrd = G264A)"
    assert canon(rna, 311) == "C", "C311, partner of G264 in P7"
    assert len(canon(rna, 238, 331)) == 94, "LBrdel deletes 94 nt (paper)"

    # --- Rz156: derive the splice site from the IGS, don't guess ----------
    IGS = "GCCGCU"                      # Scheme 1 caption, Hasegawa & Rao 2006
    comp = {"G": "C", "C": "G", "A": "U", "U": "A"}
    exon_end = "".join(comp[n] for n in reversed(IGS))[:-1] + "U"   # wobble U vs G22
    assert exon_end == "AGCGGU", exon_end

    bla = next(SeqIO.parse(f"{REFS}/TEM1_bla_cds.fasta", "fasta"))
    bla = str(bla.seq).upper()
    assert len(bla) == 861 and str(Seq(bla).translate())[:5] == "MSIQH"
    hits = [m.start() + len(exon_end) for m in re.finditer(exon_end.replace("U", "T"), bla)]
    assert hits == [156], f"expected a unique splice site at bla nt 156, got {hits}"
    # -> the '156' in Rz156.  Insertion between bla nt 156/157, i.e. after codon 52.

    # --- appended sense/antisense clamps (DsRed2, A of ATG = nt 1) ---------
    ds = str(next(SeqIO.parse(f"{REFS}/DsRed2_cds.fasta", "fasta")).seq).upper()
    assert len(ds) == 678
    LINKER = 12   # every appended piece runs 12 nt longer than its DsRed source region
    for name, (a, b), paper_len in [("S", (61, 90), 42), ("M", (61, 149), 101), ("L", (61, 259), 211)]:
        assert len(ds[a - 1 : b]) + LINKER == paper_len, name

    print("all reference anchors OK")
    print(f"  canonical intron       414 nt   (V01416 intron + {V01416_OFFSET})")
    print(f"  IGS (Rz156)            {IGS} at canonical 22-27")
    print(f"  split site             between canonical 43/44, in L2 of P2")
    print(f"  G-binding site         G264 (LBrd = G264A); pairs C311")
    print(f"  Rz156 splice site      bla nt 156 (codon 52); Bla I = 1-156, Bla II = 157-861")
    print(f"  clamps                 DsRed2 nt 61-90/149/259 + {LINKER} nt linker = 42/101/211")


if __name__ == "__main__":
    main()
