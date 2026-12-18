#!/usr/bin/env python3
"""Design the RT-PCR that localises SRau50's failure.

Only fluorescence has ever been measured, so "no signal" is consistent with
several different failures at once.  One assay splits the problem in half:

    did the two halves trans-splice into a single mRNA, yes or no?

The design exploits the architecture.  In the UNSPLICED state the sfGFP 5' exon
and the sfGFP 3' exon sit on two SEPARATE RNA molecules (Half A and Half B), so
a primer pair that straddles them cannot amplify anything.  The only template
that yields a product is the ligated mRNA.  No junction-spanning primer, no
probe, no quantitation needed - a band or no band.

Primer picking: 20-24 nt, Tm 58-63 C by nearest-neighbour (SantaLucia 1998,
unified parameters, 50 mM Na+, 250 nM primer), GC 40-60%, a G or C at the 3'
end, no run of 4 identical bases, no strong 3' self-complementarity.

Writes results/rtpcr.json.
"""
from __future__ import annotations

import json
import math
import os

from sensors import build_srau

# SantaLucia (1998) unified NN parameters: dH kcal/mol, dS cal/(mol K)
NN = {
    "AA": (-7.9, -22.2), "AT": (-7.2, -20.4), "TA": (-7.2, -21.3),
    "CA": (-8.5, -22.7), "GT": (-8.4, -22.4), "CT": (-7.8, -21.0),
    "GA": (-8.2, -22.2), "CG": (-10.6, -27.2), "GC": (-9.8, -24.4),
    "GG": (-8.0, -19.9),
}
COMPL = {"A": "T", "T": "A", "G": "C", "C": "G"}


def _nn(p):
    return NN[p] if p in NN else NN["".join(COMPL[b] for b in reversed(p))]


def tm(seq, na=0.05, conc=250e-9):
    """Nearest-neighbour Tm in C, with the SantaLucia salt correction."""
    s = seq.upper()
    dh, ds = 0.0, 0.0
    for i in range(len(s) - 1):
        a, b = _nn(s[i:i + 2])
        dh += a; ds += b
    # initiation
    for end in (s[0], s[-1]):
        dh += 0.1 if end in "GC" else 2.3
        ds += -2.8 if end in "GC" else 4.1
    ds += 0.368 * (len(s) - 1) * math.log(na)        # salt correction
    return dh * 1000 / (ds + 1.987 * math.log(conc / 4)) - 273.15


def gc(s):
    return (s.count("G") + s.count("C")) / len(s)


def ok(s):
    if not (0.40 <= gc(s) <= 0.60):
        return False
    if s[-1] not in "GC":
        return False
    if any(b * 4 in s for b in "ACGT"):
        return False
    # 3' self-complementarity: last 5 nt must not pair the primer's own 3' end
    tail = s[-5:]
    rc = "".join(COMPL[b] for b in reversed(tail))
    if rc in s:
        return False
    return True


def rc(s):
    return "".join(COMPL[b] for b in reversed(s))


def pick(template, lo, hi, reverse=False, target_tm=60.5):
    """Best primer whose 5' end starts in [lo, hi) of `template` (DNA)."""
    best = None
    for start in range(lo, hi):
        for L in range(20, 25):
            if start + L > len(template):
                continue
            sub = template[start:start + L]
            p = rc(sub) if reverse else sub
            if not ok(p):
                continue
            t = tm(p)
            if not (58.0 <= t <= 63.0):
                continue
            score = abs(t - target_tm)
            if best is None or score < best[0]:
                best = (score, p, start, start + L, t)
    return best


def main():
    c = build_srau(50)
    dna = lambda s: s.replace("U", "T")
    ex5 = dna(next(s.seq for s in c.half_a if s.role == "reporter5"))
    ex3 = dna(next(s.seq for s in c.half_b if s.role == "reporter3"))
    rz = dna(next(s.seq for s in c.half_b if s.role == "rz3"))
    halfA, halfB = dna(c.seq_a()), dna(c.seq_b())
    SPLICE = 338                       # exon ends here; verified in guide_sweep
    spliced = ex5[:SPLICE] + ex3       # the ligated mRNA

    out = {}
    # --- the diagnostic pair: F in the 5' exon, R in the 3' exon ------------ #
    F = pick(spliced, SPLICE - 230, SPLICE - 150)
    R = pick(spliced, SPLICE + 150, SPLICE + 230, reverse=True)
    amp = R[3] - F[2]
    out["spliced"] = {
        "fwd": F[1], "fwd_tm": round(F[4], 1), "fwd_pos": [F[2] + 1, F[3]],
        "rev": R[1], "rev_tm": round(R[4], 1), "rev_pos": [R[2] + 1, R[3]],
        "amplicon_nt": amp,
        "junction_30": spliced[SPLICE - 30:SPLICE + 30],
        "junction_at": SPLICE - F[2],
    }
    # --- controls: is each half even there? -------------------------------- #
    F2 = pick(ex5, 40, 110); R2 = pick(ex5, 260, 320, reverse=True)
    out["halfA_present"] = {"fwd": F2[1], "rev": R2[1],
                            "amplicon_nt": R2[3] - F2[2],
                            "fwd_tm": round(F2[4], 1), "rev_tm": round(R2[4], 1)}
    F3 = pick(rz, 150, 230); R3 = pick(rz, 320, 380, reverse=True)
    out["halfB_present"] = {"fwd": F3[1], "rev": R3[1],
                            "amplicon_nt": R3[3] - F3[2],
                            "fwd_tm": round(F3[4], 1), "rev_tm": round(R3[4], 1)}
    # --- cross-check: does the diagnostic pair amplify an unspliced half? --- #
    out["specificity"] = {
        "fwd_in_halfA": halfA.count(out["spliced"]["fwd"]),
        "fwd_in_halfB": halfB.count(out["spliced"]["fwd"]),
        "rev_site_in_halfA": halfA.count(rc(out["spliced"]["rev"])),
        "rev_site_in_halfB": halfB.count(rc(out["spliced"]["rev"])),
    }
    out["lengths"] = {"halfA": len(halfA), "halfB": len(halfB),
                      "spliced_mRNA": len(spliced), "splice_site": SPLICE}

    os.makedirs("results", exist_ok=True)
    json.dump(out, open("results/rtpcr.json", "w"), indent=2)

    s = out["spliced"]
    print("DIAGNOSTIC PAIR — amplifies ONLY the spliced mRNA")
    print(f"  forward  5'-{s['fwd']}-3'   {len(s['fwd'])} nt  Tm {s['fwd_tm']} C"
          f"   (sfGFP 5' exon, nt {s['fwd_pos'][0]}-{s['fwd_pos'][1]})")
    print(f"  reverse  5'-{s['rev']}-3'   {len(s['rev'])} nt  Tm {s['rev_tm']} C"
          f"   (sfGFP 3' exon)")
    print(f"  product  {s['amplicon_nt']} bp, junction {s['junction_at']} bp in")
    print(f"  junction (30 nt either side):")
    print(f"     {s['junction_30'][:30]} | {s['junction_30'][30:]}")
    print("\n  specificity — times each site occurs in an unspliced half:")
    for k, v in out["specificity"].items():
        print(f"     {k:22s} {v}")
    for key, label in (("halfA_present", "CONTROL — Half A expressed"),
                       ("halfB_present", "CONTROL — Half B expressed")):
        d = out[key]
        print(f"\n{label}")
        print(f"  forward  5'-{d['fwd']}-3'  Tm {d['fwd_tm']} C")
        print(f"  reverse  5'-{d['rev']}-3'  Tm {d['rev_tm']} C")
        print(f"  product  {d['amplicon_nt']} bp")
    print("\nwrote results/rtpcr.json")


if __name__ == "__main__":
    main()
