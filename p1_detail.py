"""Per-base-pair detail for the toehold and for P1, at the 50-nt design point.

Folds the OFF state (A&B) and the ON state (A&target&B) once each and records,
for every *designed* base pair of the toehold and of P1, its base-pair
probability -- plus, for each of those bases, what it is paired to instead.
That is what the P1/toehold figures in the walkthrough are drawn from.

    python3 p1_detail.py   ->  results/p1_detail.json
"""
import json, os, sys
import numpy as np
import fold_and_score as fs
from sensors import build_srau, LINKER_A, LINKER_B
from guide_sweep import p1_anchor, splice_site, p1_concat

c = build_srau(50)
anchor = p1_anchor(c); j, i, n = anchor
u, k = splice_site(c)
print("anchor", anchor, "splice", (u, k), flush=True)

def offs(half, role):
    o = 0
    for s in half:
        if s.role == role:
            return o
        o += len(s.seq)
    raise KeyError(role)

offA_ex = offs(c.half_a, "reporter5")
offA_lk = offs(c.half_a, "linker")
offB_ig = offs(c.half_b, "igs")
offB_lk = offs(c.half_b, "linker")
A, B = c.seq_a(), c.seq_b()
print("linkerA at", offA_lk, A[offA_lk:offA_lk+6], " linkerB at", offB_lk, B[offB_lk:offB_lk+6], flush=True)
print("igs", B[offB_ig:offB_ig+len([s for s in c.half_b if s.role=='igs'][0].seq)], flush=True)

DECOY = None
out = {"anchor": [j, i, n], "splice_idx": u,
       "exon5": A[offA_ex+j: offA_ex+j+n],
       "igs5": B[offB_ig+i: offB_ig+i+n],
       "linkerA": A[offA_lk:offA_lk+6], "linkerB": B[offB_lk:offB_lk+6]}

for st, strands, roles in (("OFF", [A, B], ["a", "b"]),
                           ("ON", [A, c.target, B], ["a", "t", "b"])):
    f = fs.fold_state(c, "AB" if st == "OFF" else "AB_target", strands, strand_roles=roles)
    ba = f.cut_points[roles.index("a")]
    bb = f.cut_points[roles.index("b")]
    sym = f._sym()
    sidx = np.array([f.concat2strand.get(q, -1) for q in range(f.N + 1)])

    # P1 pairs
    pairs = p1_concat(c, f, anchor, roles)
    p1 = [{"exon": out["exon5"][m], "igs": out["igs5"][n-1-m],
           "p": float(f.P(*pairs[m]))} for m in range(n)]

    # toehold pairs: linkerA[m] with linkerB[5-m]
    toe = []
    for m in range(6):
        ca = ba + offA_lk + m
        cb = bb + offB_lk + (5 - m)
        toe.append({"a": out["linkerA"][m], "b": out["linkerB"][5-m],
                    "p": float(f.P(ca, cb))})

    # where do the P1 exon bases and the linker bases actually go?
    def top(col, kname):
        row = np.asarray(sym[col]).ravel()
        row = row.copy(); row[col] = 0
        best = int(np.argmax(row))
        return {"name": kname, "p_paired": float(row.sum()),
                "best_partner_concat": best, "best_p": float(row[best]),
                "partner_strand": roles[int(sidx[best])] if sidx[best] >= 0 else "?",
                "unpaired": float(max(0.0, 1.0 - row.sum()))}
    alt = []
    for m in range(n):
        alt.append(top(ba + offA_ex + j + m, f"exon{m}"))
    altl = []
    for m in range(6):
        altl.append(top(ba + offA_lk + m, f"linkerA{m}"))
    # the decoy helix: the partners the exon bases choose in the OFF state,
    # then looked up again in the ON state so the two helices can be compared
    if st == "OFF":
        DECOY = [z["best_partner_concat"] - ba for z in alt]
    decoy = [{"p": float(f.P(ba + offA_ex + j + m, ba + DECOY[m])),
              "local_a": DECOY[m]} for m in range(n)]

    # splice-site base specifically
    sp = top(ba + offA_ex + u, "splice")
    # what is its best partner, in half-A local coords
    sp["partner_local_a"] = sp["best_partner_concat"] - ba
    out[st] = {"p1": p1, "toehold": toe, "alt_exon": alt, "alt_linker": altl,
               "decoy": decoy, "splice": sp, "mfe": f.mfe}
    print(st, "decoy", [round(z["p"],3) for z in decoy])
    print(st, "P1", [round(z["p"],3) for z in p1], "toe", [round(z["p"],3) for z in toe], flush=True)
    print("   splice", {k2: (round(v,3) if isinstance(v,float) else v) for k2,v in sp.items()}, flush=True)
    print("   linkerA paired-frac", [round(z["p_paired"],3) for z in altl], flush=True)
    print("   linkerA partner strand", [z["partner_strand"] for z in altl], flush=True)

os.makedirs("results", exist_ok=True)
json.dump(out, open("results/p1_detail.json", "w"), indent=1)
print("written")
