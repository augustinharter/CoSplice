#!/usr/bin/env python3
"""Why does the working sensor's P1 score so much worse than the broken one's?

cryptic_p1.py measures P1 in the ON state at 0.99 for SRau50 and 0.04 for
RENDR15 -- the wrong way round.  Two things could do that, and they are
separable:

  the target   RENDR's RNA input is reconstructed here as the 45-nt window its
               two supplementary guides are the reverse complement of, while
               Nina's target is the whole 711-nt mCherry mRNA.  If a short,
               bare target is what costs RENDR its P1, then trimming Nina's
               target to the same 45-nt-style stub should cost her P1 too.
  the design   if her P1 survives the trim, the difference is in the molecules,
               not in how they were reconstructed.

Also reports what each splice site is paired to instead, when it is not in P1.

    python3 p1_context.py   ->  results/p1_context.json
"""
from __future__ import annotations

import json
import os

import numpy as np

import fold_and_score as fs
from constructs import INTRON
from sensors import GAP, build_rendr15, build_srau

OUT = "results/p1_context.json"


def parts(c):
    ex5 = next(s.seq for s in c.half_a if s.role == "reporter5")
    k = max((n for n in range(3, 40) if ex5[-n:] == INTRON[:n]), default=0)
    off = 0
    for seg in c.half_b:
        if seg.role == "igs":
            break
        off += len(seg.seq)
    return len(ex5) - k - 1, off + 11          # splice-site index, IGS offset


def measure(c, label, target=None):
    tgt = target if target is not None else c.target
    strands, roles = [c.seq_a(), tgt, c.seq_b()], ["a", "t", "b"]
    f = fs.fold_state(c, "AB_target", strands, strand_roles=roles)
    u, igs_off = parts(c)
    ba, bb = f.cut_points[0], f.cut_points[2]
    ps = [float(f.P(ba + u - m, bb + igs_off + m)) for m in range(6)]
    sym = f._sym()
    sidx = np.array([f.concat2strand.get(q, -1) for q in range(f.N + 1)])
    col = ba + u
    row = np.asarray(sym[col]).ravel().copy()
    row[col] = 0
    best = int(np.argmax(row))
    out = {"label": label, "p1": float(np.mean(ps)), "p1_pairs": ps,
           "target_nt": len(tgt), "N": f.N, "mfe": f.mfe,
           "splice_paired": float(row.sum()),
           "splice_best_p": float(row[best]),
           "splice_partner_strand": roles[int(sidx[best])] if sidx[best] >= 0 else "?"}
    print(f"   {label:46s} target {len(tgt):4d} nt  P1 {out['p1']:.3f}  "
          f"splice site paired {out['splice_paired']:.2f} "
          f"(best {out['splice_best_p']:.2f} on strand {out['splice_partner_strand']})",
          flush=True)
    return out


def main():
    os.makedirs("results", exist_ok=True)
    res = []
    sra, ren = build_srau(50), build_rendr15()

    # Nina's target trimmed to the two footprints plus the gap, like RENDR's stub
    (a0, a1), (b0, b1) = sra.sites
    stub = sra.target[a0:b1]

    print("ON state, P1 measured over its six designed pairs:")
    res.append(measure(sra, "SRau50, full 711-nt mCherry"))
    res.append(measure(sra, "SRau50, target trimmed to the footprints", stub))
    res.append(measure(ren, "RENDR15, reconstructed 45-nt RNA input"))
    json.dump(res, open(OUT, "w"), indent=1)
    print(f"\nwrote {OUT}")


if __name__ == "__main__":
    main()
