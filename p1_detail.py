"""Per-base-pair detail for the toehold and for P1, at one or more guide lengths.

Folds the OFF state (A&B) and the ON state (A&target&B) once each and records,
for every *designed* base pair of the toehold and of P1, its base-pair
probability -- plus, for each of those bases, what it is paired to instead, and
the *decoy* helix those bases choose in the OFF state, looked up again in the ON
state so the two helices can be compared directly.

That is what the P1/toehold figures in the walkthrough are drawn from.

    python3 p1_detail.py              # 50 nt  -> results/p1_detail.json
    python3 p1_detail.py 100 200 300  # also   -> results/p1_detail_sweep.json
"""
import json, os, sys, time
import numpy as np
import fold_and_score as fs
from sensors import build_srau
from guide_sweep import p1_anchor, splice_site, p1_concat

SWEEP = "results/p1_detail_sweep.json"


def offs(half, role):
    o = 0
    for s in half:
        if s.role == role:
            return o
        o += len(s.seq)
    raise KeyError(role)


def detail(L, verbose=True):
    c = build_srau(L)
    anchor = p1_anchor(c)
    assert anchor is not None, f"no P1 anchor at L={L}"
    j, i, n = anchor
    u, _k = splice_site(c)

    offA_ex, offA_lk = offs(c.half_a, "reporter5"), offs(c.half_a, "linker")
    offB_ig, offB_lk = offs(c.half_b, "igs"), offs(c.half_b, "linker")
    A, B = c.seq_a(), c.seq_b()

    out = {"arm": L, "anchor": [j, i, n], "splice_idx": u,
           "exon5": A[offA_ex + j: offA_ex + j + n],
           "igs5": B[offB_ig + i: offB_ig + i + n],
           "linkerA": A[offA_lk:offA_lk + 6], "linkerB": B[offB_lk:offB_lk + 6]}
    decoy_local = None

    for st, strands, roles in (("OFF", [A, B], ["a", "b"]),
                               ("ON", [A, c.target, B], ["a", "t", "b"])):
        t0 = time.time()
        f = fs.fold_state(c, "AB" if st == "OFF" else "AB_target", strands,
                          strand_roles=roles)
        ba = f.cut_points[roles.index("a")]
        bb = f.cut_points[roles.index("b")]
        sym = f._sym()
        sidx = np.array([f.concat2strand.get(q, -1) for q in range(f.N + 1)])

        pairs = p1_concat(c, f, anchor, roles)
        p1 = [{"exon": out["exon5"][m], "igs": out["igs5"][n - 1 - m],
               "p": float(f.P(*pairs[m]))} for m in range(n)]

        toe = [{"a": out["linkerA"][m], "b": out["linkerB"][5 - m],
                "p": float(f.P(ba + offA_lk + m, bb + offB_lk + (5 - m)))}
               for m in range(6)]

        def top(col, kname):
            row = np.asarray(sym[col]).ravel().copy()
            row[col] = 0
            best = int(np.argmax(row))
            return {"name": kname, "p_paired": float(row.sum()),
                    "best_partner_concat": best, "best_p": float(row[best]),
                    "partner_strand": roles[int(sidx[best])] if sidx[best] >= 0 else "?",
                    "unpaired": float(max(0.0, 1.0 - row.sum()))}

        alt = [top(ba + offA_ex + j + m, f"exon{m}") for m in range(n)]
        altl = [top(ba + offA_lk + m, f"linkerA{m}") for m in range(6)]

        # the decoy: the partners the exon bases choose with no target, then
        # looked up again with the target present
        if st == "OFF":
            decoy_local = [z["best_partner_concat"] - ba for z in alt]
        decoy = [{"p": float(f.P(ba + offA_ex + j + m, ba + decoy_local[m])),
                  "local_a": decoy_local[m],
                  "exon": out["exon5"][m],
                  "base": A[decoy_local[m]]} for m in range(n)]

        sp = top(ba + offA_ex + u, "splice")
        sp["partner_local_a"] = sp["best_partner_concat"] - ba
        out[st] = {"p1": p1, "toehold": toe, "alt_exon": alt, "alt_linker": altl,
                   "decoy": decoy, "splice": sp, "mfe": f.mfe, "n": f.N}
        if verbose:
            print(f"  L={L:3d} {st:3s} N={f.N:5d}  "
                  f"P1={np.mean([z['p'] for z in p1]):.3f}  "
                  f"toe={np.mean([z['p'] for z in toe]):.3f}  "
                  f"decoy={np.mean([z['p'] for z in decoy]):.3f}  "
                  f"splice->{sp['partner_strand']}@{sp['partner_local_a']} "
                  f"({sp['best_p']:.3f})   {time.time()-t0:5.1f}s", flush=True)
    return out


def main():
    os.makedirs("results", exist_ok=True)
    want = [int(a) for a in sys.argv[1:]] or [50]
    cache = json.load(open(SWEEP)) if os.path.exists(SWEEP) else {}
    for L in want:
        print(f"L={L}", flush=True)
        d = detail(L)
        cache[str(L)] = d
        json.dump(cache, open(SWEEP, "w"), indent=1)
        if L == 50:
            json.dump(d, open("results/p1_detail.json", "w"), indent=1)
    print(f"\n{'arm':>4s} {'decoy OFF':>10s} {'decoy ON':>9s} {'P1 OFF':>7s} "
          f"{'P1 ON':>6s} {'toe OFF':>8s} {'toe ON':>7s}  decoy partner")
    for L in sorted(int(k) for k in cache):
        d = cache[str(L)]
        m = lambda st, k: float(np.mean([z["p"] for z in d[st][k]]))
        print(f"{L:4d} {m('OFF','decoy'):10.3f} {m('ON','decoy'):9.3f} "
              f"{m('OFF','p1'):7.3f} {m('ON','p1'):6.3f} "
              f"{m('OFF','toehold'):8.3f} {m('ON','toehold'):7.3f}  "
              f"{[z['local_a'] for z in d['OFF']['decoy']]}")


if __name__ == "__main__":
    main()
