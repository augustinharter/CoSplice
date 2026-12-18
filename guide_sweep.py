#!/usr/bin/env python3
"""Co-fold SRau50's three parts (Half A, Half B, mCherry) at guide lengths
50 … 300 nt and score the states a trans-splicing sensor actually needs.

Nina built this length series in the lab, so this is the matching prediction.

For every length, two states are folded:
    OFF   Half A & Half B                (no target present)
    ON    Half A & Half B & mCherry      (target present)

A sensor has to do two things, and they are different things:

  1. ASSEMBLE only when the target is there.
     Measured as: base pairs joining Half A to Half B, OFF vs ON, and the
     fraction of each guide that is paired to mCherry in the ON state.

  2. Once assembled, DOCK THE SPLICE SITE.
     The 5' exon has to hand its 3' end to the ribozyme's internal guide
     sequence; that duplex is the P1 helix, and without it nothing splices.
     In SRau50 the exon sits on Half A and the IGS on Half B, so unlike the
     cis case this IS representable by ViennaRNA.  `p1_anchor` finds the
     duplex rather than assuming it: the 5' splice site is located as the
     last base before the 9 nt of intron 5' sequence that Half A carries,
     and the helix is grown back from there allowing G.U wobbles:

         Half A   ... C G C G C C G A G G U | A A A U A G C A A
                                  G A G G U            <- exon 334-338
         Half B   U A G U U A C C U U U G C C U C
                                      C U C C G        <- IGS 12-16, reversed
                  G:C  A:U  G:C  G:C  U:G
                                        ^ the G.U wobble AT the splice site,
                                          the signature of a group I intron

STRAND ORDER MATTERS.  The multi-strand model is nested, so folding
A & B & target makes the two guide:target duplexes cross: only one can form,
and which one wins is arbitrary.  Folding A & target & B puts the target
between the halves and every intended interaction becomes representable at
once.  The ON state is therefore folded as A & target & B.

Writes results/guide_sweep.pkl.
"""
from __future__ import annotations

import os
import pickle
import sys
import time

import numpy as np

import fold_and_score as fs
from constructs import revcomp
from sensors import build_srau

LENGTHS = (50, 100, 150, 200, 250, 300)
OUT = "results/guide_sweep.pkl"


# --------------------------------------------------------------------------- #
PAIRS_OK = {("A", "U"), ("U", "A"), ("G", "C"), ("C", "G"),
            ("G", "U"), ("U", "G")}


def splice_site(construct):
    """0-based index in Half A's 5'-exon segment of the 5' splice site.

    Half A carries the 5' exon followed by a short run of the intron's own 5'
    end; the splice site is the last base before that run.  Found by matching
    the exon's suffix against the intron prefix, not assumed."""
    from constructs import INTRON
    ex = next(s.seq for s in construct.half_a if s.role == "reporter5")
    k = max((n for n in range(3, 40) if ex[-n:] == INTRON[:n]), default=0)
    return len(ex) - k - 1, k


def p1_anchor(construct, max_bp=9):
    """The P1 helix: exon 3' end : 3' end of the IGS, grown back from the
    splice site, Watson-Crick or G.U.

    Returns (exon_start, igs_start, n_pairs) in local 0-based coordinates."""
    ex = next(s.seq for s in construct.half_a if s.role == "reporter5")
    # The helix is NOT confined to the segment labelled "igs": in SRau50 its
    # last base pair is made by the first nucleotide of the ribozyme itself
    # (canonical intron 27).  Search the whole of Half B from the IGS onward,
    # with the index still measured from the start of the IGS segment, which is
    # what p1_concat expects.
    seq_b, off = construct.seq_b(), 0
    for seg in construct.half_b:
        if seg.role == "igs":
            break
        off += len(seg.seq)
    igs = seq_b[off:off + 60]
    u, k = splice_site(construct)
    if k == 0:
        u = len(ex) - 1
    # the splice-site base pairs SOME base p of the IGS; the helix then grows
    # back along the exon and forward along the IGS.  Scan p, keep the longest.
    # Tie-break on the group I intron's signature: the splice-site base pairs
    # its partner as a G.U wobble.  Without this the scan can pick an
    # equally long duplex further up the P1 loop, which is not the guide.
    best = (0, 0, None)
    for p in range(len(igs)):
        n = 0
        while (n < max_bp and u - n >= 0 and p + n < len(igs)
               and (ex[u - n], igs[p + n]) in PAIRS_OK):
            n += 1
        wobble = int({ex[u], igs[p]} == {"G", "U"}) if n else 0
        if (n, wobble) > (best[0], best[1]):
            best = (n, wobble, p)
    n, wobble, p = best
    if n < 3:
        return None
    return (u - n + 1, p, n)


def p1_concat(construct, fold, anchor, roles):
    """Concat positions of the designed P1 pairs, antiparallel."""
    j, i, n = anchor
    a_base = fold.cut_points[roles.index("a")]
    off_a = 0
    for s in construct.half_a:
        if s.role == "reporter5":
            break
        off_a += len(s.seq)
    b_base = fold.cut_points[roles.index("b")]
    off_b = 0
    for s in construct.half_b:
        if s.role == "igs":
            break
        off_b += len(s.seq)
    pairs = []
    for k in range(n):
        ca = a_base + off_a + j + k
        cb = b_base + off_b + i + (n - 1 - k)     # antiparallel
        pairs.append((ca, cb))
    return pairs


def guide_frac(construct, fold, strand, roles):
    """Fraction of a guide's bases paired to the target (0 if no target)."""
    sym = fold._sym()
    sidx = np.array([fold.concat2strand.get(k, -1) for k in range(fold.N + 1)])
    if "t" not in roles:
        return 0.0
    tgt = sidx == roles.index("t")
    half = construct.half_a if strand == "a" else construct.half_b
    base = fold.cut_points[roles.index(strand)]
    off = 0
    for s in half:
        if s.role == "guide":
            cols = [base + off + k for k in range(len(s.seq))]
            return float(np.mean([float(sym[c, tgt].sum()) for c in cols]))
        off += len(s.seq)
    return float("nan")


def inter(fold, i, j):
    sym = fold._sym()
    sidx = np.array([fold.concat2strand.get(k, -1) for k in range(fold.N + 1)])
    mi, mj = sidx == i, sidx == j
    if not mi.any() or not mj.any():
        return 0.0
    return float(sym[np.ix_(mi, mj)].sum())


def score_one(L):
    c = build_srau(L)
    anchor = p1_anchor(c)
    assert anchor is not None, f"no P1 anchor found at L={L}"
    row = {"arm": L, "anchor": anchor, "splice": splice_site(c),
           "lens": {"a": len(c.seq_a()), "b": len(c.seq_b()),
                    "target": len(c.target)}}
    for st, strands, roles in (
            ("OFF", [c.seq_a(), c.seq_b()], ["a", "b"]),
            ("ON", [c.seq_a(), c.target, c.seq_b()], ["a", "t", "b"])):
        t0 = time.time()
        f = fs.fold_state(c, "AB" if st == "OFF" else "AB_target", strands,
                          strand_roles=roles)
        core = fs.metric_core_integrity(f)
        pairs = p1_concat(c, f, anchor, roles)
        p1 = float(np.mean([f.P(a, b) for a, b in pairs]))
        row[st] = {
            "p1": p1,
            "p1_pairs": [float(f.P(a, b)) for a, b in pairs],
            "core": core["_overall"]["nested_mean_bpp"],
            "p2": core.get("P2", {}).get("mean_bpp", float("nan")),
            "interf": fs.metric_interference(f)["mean"],
            "ab": inter(f, roles.index("a"), roles.index("b")),
            "at": inter(f, roles.index("a"), roles.index("t")) if "t" in roles else 0.0,
            "bt": inter(f, roles.index("b"), roles.index("t")) if "t" in roles else 0.0,
            "grip_a": guide_frac(c, f, "a", roles),
            "grip_b": guide_frac(c, f, "b", roles),
            "mfe": f.mfe, "efe": f.efe, "n": f.N,
        }
        print(f"  L={L:3d} {st:3s} N={f.N:5d} P1={p1:.3f} core={row[st]['core']:.3f} "
              f"A-B={row[st]['ab']:7.2f}  {time.time()-t0:5.1f}s", flush=True)
    row["p1_gain"] = row["ON"]["p1"] - row["OFF"]["p1"]
    return row


def main():
    os.makedirs("results", exist_ok=True)
    cache = pickle.load(open(OUT, "rb")) if os.path.exists(OUT) else {}
    want = [int(a) for a in sys.argv[1:]] or list(LENGTHS)
    for L in want:
        if L in cache:
            print(f"[skip] L={L}"); continue
        cache[L] = score_one(L)
        pickle.dump(cache, open(OUT, "wb"))
    print(f"\n{'arm':>4s} {'P1 OFF':>7s} {'P1 ON':>7s} {'gain':>7s} "
          f"{'core ON':>8s} {'A-B OFF':>8s} {'A-B ON':>7s} {'A-tgt':>7s} "
          f"{'B-tgt':>7s} {'gripA':>6s} {'gripB':>6s}")
    for L in sorted(cache):
        r = cache[L]
        print(f"{L:4d} {r['OFF']['p1']:7.3f} {r['ON']['p1']:7.3f} {r['p1_gain']:+7.3f} "
              f"{r['ON']['core']:8.3f} {r['OFF']['ab']:8.2f} {r['ON']['ab']:7.2f} "
              f"{r['ON']['at']:7.1f} {r['ON']['bt']:7.1f} "
              f"{r['ON']['grip_a']:6.2f} {r['ON']['grip_b']:6.2f}")


if __name__ == "__main__":
    main()
