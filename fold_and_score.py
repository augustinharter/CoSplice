#!/usr/bin/env python3
"""Steps 3 & 4 — fold each construct state and compute metrics (a)-(h).

Folding is done entirely through the ViennaRNA Python API (multi-strand
"a&b&c" fold compounds).  The partition function is rescaled by the MFE before
`pf()` to avoid the long-sequence Boltzmann overflow.

Every metric is reported in CANONICAL INTRON NUMBERING via a per-state map from
concatenated fold-compound position -> (strand, intron position).  A reference
pair that involves an intron position absent from a given construct (e.g. the
LBrdel deletion) is UNSCORABLE and is counted as such, never as a miss.
"""
from __future__ import annotations

from dataclasses import dataclass, field

import numpy as np
import RNA

import reference_structure as refmod
from constructs import Construct, Segment, RZ_SPAN, SPLIT, icanon


# --------------------------------------------------------------------------- #
# Folding
# --------------------------------------------------------------------------- #
@dataclass
class Fold:
    state: str
    strands: list[str]
    seq: str                       # concatenated, strands joined by nothing
    cut_points: list[int]          # 1-based position of first nt of each strand
    mfe_struct: str
    mfe: float
    efe: float                     # ensemble free energy (rescaled pf)
    bpp: np.ndarray                # (N+1, N+1), upper triangle P(i,j), 1-based
    concat2intron: dict            # 1-based concat pos -> canonical intron pos
    concat2strand: dict            # 1-based concat pos -> strand index
    N: int
    psym: np.ndarray = None        # (N+1, N+1) symmetric P(i,j); built lazily

    def _sym(self) -> np.ndarray:
        if self.psym is None:
            self.psym = self.bpp + self.bpp.T
        return self.psym

    def P(self, ci: int, cj: int) -> float:
        a, b = (ci, cj) if ci < cj else (cj, ci)
        return float(self.bpp[a][b])

    def paired_prob(self, c: int) -> float:
        """Total probability that concat position c is paired with anything."""
        return float(self._sym()[c, 1:].sum())

    def intron2concat(self) -> dict:
        return {v: k for k, v in self.concat2intron.items()}


def _maps(construct: Construct, strands: list[str], state: str,
          strand_roles: list[str] | None = None):
    """Build concat->intron and concat->strand maps for a state's strand order.

    `strand_roles` names what each strand in `strands` is ("a", "b" or "t"),
    so a state can be folded with the strands in any order.  This matters: the
    multi-strand model is NESTED, so with the order A&B&target the two
    guide:target duplexes of a split sensor CROSS and cannot both form.  Put
    the target between the halves (A&target&B) and the whole intended
    architecture - both guides docked, the toehold clamped, P1 closed - becomes
    representable."""
    if strand_roles is not None:
        pick = {"a": construct.intron_map("a"), "b": construct.intron_map("b")}
        maps = [pick[r] if r in pick else [None] * len(s)
                for r, s in zip(strand_roles, strands)]
        c2i, c2s, cut = {}, {}, []
        pos = 1
        for si, (s, m) in enumerate(zip(strands, maps)):
            cut.append(pos)
            for local in range(len(s)):
                if m[local] is not None:
                    c2i[pos] = m[local]
                c2s[pos] = si
                pos += 1
        return c2i, c2s, cut
    # Determine, per strand, its per-nt intron map.
    # Strand 0 = half A, strand 1 = half B, strand 2 = target (no intron coords).
    maps = []
    maps.append(construct.intron_map("a"))
    if len(strands) >= 2:
        maps.append(construct.intron_map("b"))
    if len(strands) >= 3:
        maps.append([None] * len(strands[2]))
    # single-strand states (A_alone / B_alone / target_alone)
    if state == "B_alone":
        maps = [construct.intron_map("b")]
    elif state == "target_alone":
        maps = [[None] * len(strands[0])]
    elif state == "A_alone":
        maps = [construct.intron_map("a")]

    c2i, c2s, cut = {}, {}, []
    pos = 1
    for si, (s, m) in enumerate(zip(strands, maps)):
        cut.append(pos)
        for local in range(len(s)):
            if m[local] is not None:
                c2i[pos] = m[local]
            c2s[pos] = si
            pos += 1
    return c2i, c2s, cut


def fold_state(construct: Construct, state: str, strands: list[str],
               strand_roles: list[str] | None = None) -> Fold:
    seq = "&".join(strands)
    fc = RNA.fold_compound(seq)
    mfe_struct, mfe = fc.mfe()
    # Guard the ViennaRNA cofold energy sentinel (two fully non-interacting
    # strands): the structure is valid but the energy is ~1e5; don't rescale by it.
    fc.exp_params_rescale(mfe if abs(mfe) < 1e4 else 0.0)
    _, efe = fc.pf()
    bpp = np.array(fc.bpp())
    concat = "".join(strands)
    c2i, c2s, cut = _maps(construct, strands, state, strand_roles)
    return Fold(state, strands, concat, cut, mfe_struct, mfe, efe, bpp,
                c2i, c2s, len(concat))


def fold_construct(construct: Construct) -> dict[str, Fold]:
    return {st: fold_state(construct, st, strands)
            for st, strands in construct.states().items()}


# --------------------------------------------------------------------------- #
# Reference, loaded once
# --------------------------------------------------------------------------- #
_REF = None


def ref():
    global _REF
    if _REF is None:
        _REF = refmod.build_reference()
    return _REF


def _ref_pair_set():
    """Canonical reference pairs grouped by helix, each as (i,j) intron coords.
    Returns (pairs_by_helix, nested_set, pseudoknot_set)."""
    R = ref()
    by_helix = {}
    for h in R.helices:
        by_helix[h.name] = [(p.i, p.j) for p in h.pairs]
    nested = {(p.i, p.j) for p in R.nested}
    pk = {(p.i, p.j) for p in R.pseudoknot}
    return by_helix, nested, pk


# --------------------------------------------------------------------------- #
# Metrics (a)-(h)
# --------------------------------------------------------------------------- #
def metric_core_integrity(fold: Fold):
    """(a) mean base-pair probability over reference core pairs, per helix."""
    by_helix, nested, pk = _ref_pair_set()
    i2c = fold.intron2concat()
    out = {}
    scorable_all, vals_all = 0, []
    for hname, pairs in by_helix.items():
        vals, unscorable = [], 0
        for (i, j) in pairs:
            if i in i2c and j in i2c:
                vals.append(fold.P(i2c[i], i2c[j]))
            else:
                unscorable += 1
        out[hname] = {"mean_bpp": float(np.mean(vals)) if vals else float("nan"),
                      "n": len(pairs), "scored": len(vals), "unscorable": unscorable,
                      "pseudoknot": hname in refmod.PSEUDOKNOT_HELICES}
        vals_all += vals
    overall = float(np.mean(vals_all)) if vals_all else float("nan")
    # nested-only summary (fair ceiling; excludes pseudoknot pairs)
    nv = []
    for (i, j) in nested:
        if i in i2c and j in i2c:
            nv.append(fold.P(i2c[i], i2c[j]))
    out["_overall"] = {"mean_bpp": overall,
                       "nested_mean_bpp": float(np.mean(nv)) if nv else float("nan"),
                       "nested_scored": len(nv)}
    return out


def metric_interference(fold: Fold):
    """(b) per core (ribozyme) nucleotide, probability of pairing OUTSIDE the
    core.  Returns a track {intron_pos: prob} plus summary stats."""
    sym = fold._sym()
    core_concat = sorted(fold.concat2intron.keys())
    core_mask = np.zeros(fold.N + 1, dtype=bool)
    core_mask[core_concat] = True
    noncore_mask = ~core_mask
    noncore_mask[0] = False
    track = {}
    for c in core_concat:
        p_out = float(sym[c, noncore_mask].sum())
        track[fold.concat2intron[c]] = p_out
    vals = np.array(list(track.values())) if track else np.array([0.0])
    return {"track": track,
            "mean": float(vals.mean()), "max": float(vals.max()),
            "frac_gt_0.5": float((vals > 0.5).mean())}


def metric_assembly(fold: Fold, construct: Construct):
    """(c) are the two fragments joined?  Expected number of inter-strand (A-B)
    base pairs, and mean bpp over the INTENDED joining duplex (clamp A : clamp B
    for the 2006 series; guides : target for Nina)."""
    if fold.state not in ("AB", "AB_target"):
        return {"interstrand_expected": float("nan"), "intended_mean_bpp": float("nan")}
    sym = fold._sym()
    sidx = np.array([fold.concat2strand.get(k, -1) for k in range(fold.N + 1)])
    a_mask = sidx == 0
    b_mask = sidx == 1
    inter = float(sym[np.ix_(a_mask, b_mask)].sum())
    # intended duplex
    intended = _intended_duplex_positions(construct, fold)
    iv = [fold.P(a, b) for (a, b) in intended] if intended else []
    return {"interstrand_expected": float(inter),
            "intended_mean_bpp": float(np.mean(iv)) if iv else float("nan"),
            "intended_pairs": len(intended)}


def _intended_duplex_positions(construct: Construct, fold: Fold):
    """Concat positions for the designed A:B joining duplex.  For the 2006 series
    the clamp on half A is the reverse complement of the clamp on half B, so pair
    clamp-A[k] with clamp-B[-1-k].  Returns [] if there is no clamp (ZAZB) or for
    Nina (guides pair the target, handled by accessibility)."""
    clamp_a = next((s for s in construct.half_a if s.role == "clamp"), None)
    clamp_b = next((s for s in construct.half_b if s.role == "clamp"), None)
    if clamp_a is None or clamp_b is None:
        return []
    # locate clamp A within concat (strand 0) and clamp B (strand 1)
    a_start = fold.cut_points[0] + (len(construct.seq_a()) - len(clamp_a.seq))  # clamp is 3' of half A
    b_start = fold.cut_points[1]                                                # clamp is 5' of half B
    L = min(len(clamp_a.seq), len(clamp_b.seq))
    pairs = []
    for k in range(L):
        ca = a_start + k
        cb = b_start + (len(clamp_b.seq) - 1 - k)  # antiparallel
        pairs.append((ca, cb))
    return pairs


def metric_p2(fold: Fold):
    """(d) P2 stem-loop reconstitution across the 43/44 split."""
    by_helix, _, _ = _ref_pair_set()
    i2c = fold.intron2concat()
    vals = [fold.P(i2c[i], i2c[j]) for (i, j) in by_helix.get("P2", [])
            if i in i2c and j in i2c]
    return {"mean_bpp": float(np.mean(vals)) if vals else float("nan"),
            "scored": len(vals)}


def metric_p1(fold: Fold, construct: Construct):
    """(e) P1 / splice-site competence.

    The P1 duplex itself (5'-exon : IGS) is a ~6-bp helix closed at the splice
    site with a near-zero loop; in a *cis* construct the exon and IGS are
    contiguous, so MFE/partition folding cannot represent it (min hairpin loop
    = 3).  `p1_direct` is therefore ~0 by construction and is NOT informative —
    reported only for transparency.

    The informative, actionable quantity is IGS AVAILABILITY: P1 can form (as a
    tertiary-stabilised duplex, or in trans with the exon) only if the IGS and
    the splice-site U are not sequestered by the payload/clamp/target.  We report
    the mean probability that the IGS nucleotides and the splice U are paired to
    a partner OTHER than the 5' exon — i.e. hijacked.  High = P1 blocked."""
    anchor = construct.p1_anchor_local()
    if anchor is None or fold.state in ("B_alone", "target_alone"):
        return {"p1_direct": float("nan"), "igs_hijack": float("nan"),
                "igs_available": float("nan")}
    u_local, g_local = anchor
    base = fold.cut_points[0]
    cu, cg = base + u_local, base + g_local
    sym = fold._sym()
    # IGS occupies the 6 nt starting at the rz5 start (g_local); exon = last ~8 nt
    # of reporter5 (immediately 5' of IGS).
    igs_concat = [base + g_local + k for k in range(6)]
    exon_concat = set(range(base + u_local - 7, base + u_local + 1))  # exon 3' window
    exon_mask = np.zeros(fold.N + 1, dtype=bool)
    for e in exon_concat:
        if 1 <= e <= fold.N:
            exon_mask[e] = True
    hij = []
    for c in igs_concat + [cu]:
        total = float(sym[c, 1:].sum())
        to_exon = float(sym[c, exon_mask].sum())
        hij.append(max(0.0, total - to_exon))   # paired to non-exon = hijacked
    hij = float(np.mean(hij))
    return {"p1_direct": fold.P(cu, cg), "igs_hijack": hij,
            "igs_available": 1.0 - hij,
            "wobble_ok": {fold.seq[cu - 1], fold.seq[cg - 1]} == {"G", "U"}}


def metric_constrained_cost(construct: Construct, state: str, strands: list[str],
                            fold: Fold | None = None):
    """(f) ΔΔG = ΔG(native core structure) − ΔG(MFE).

    Rather than forcing ViennaRNA to *find* the native fold (brittle: ENFORCE on
    the full pair set returns +inf whenever any two pairs conflict), we build the
    native-core secondary structure explicitly over the concatenated strands and
    EVALUATE its energy with eval_structure.  ΔΔG >= 0 always and measures how
    much free energy the construct pays to hold the native core instead of its
    own MFE fold — a robust interference proxy."""
    _, nested, _ = _ref_pair_set()
    f0 = fold if (fold and fold.state == state) else fold_state(construct, state, strands)
    i2c = f0.intron2concat()
    N = f0.N
    # build a nested, min-loop-respecting dot-bracket of representable core pairs
    db = ["."] * (N + 1)
    taken = [False] * (N + 1)
    pairs = []
    for (i, j) in nested:
        if i in i2c and j in i2c:
            a, b = sorted((i2c[i], i2c[j]))
            pairs.append((a, b))
    pairs.sort()
    # greedily keep a valid (non-crossing, disjoint, loop>=3) subset
    kept = []
    for (a, b) in pairs:
        if taken[a] or taken[b] or (b - a) < 4:
            continue
        # non-crossing check against kept
        if any(a < x < b < y or x < a < y < b for (x, y) in kept):
            continue
        kept.append((a, b)); taken[a] = taken[b] = True
    for (a, b) in kept:
        db[a], db[b] = "(", ")"
    dbs = "".join(db[1:])
    seq = "&".join(strands)
    fc = RNA.fold_compound(seq)
    _, mfe = fc.mfe()
    e_native = fc.eval_structure(dbs)              # core-only structure energy
    # constrained MFE: core pairs enforced, the rest of the molecule relaxed.
    fc2 = RNA.fold_compound(seq)
    for (a, b) in kept:
        fc2.hc_add_bp(a, b, RNA.CONSTRAINT_CONTEXT_ENFORCE | RNA.CONSTRAINT_CONTEXT_ALL_LOOPS)
    _, cmfe = fc2.mfe()
    feasible = cmfe < 1e4
    return {"ddG": float(e_native - mfe), "native_pairs": len(kept),
            "mfe": float(mfe), "native_energy": float(e_native),
            "ddG_constrained": float(cmfe - mfe) if feasible else float("nan"),
            "constrained_mfe": float(cmfe) if feasible else float("nan")}


def metric_accessibility(strand: str, regions: dict[str, tuple[int, int]],
                         winsize: int = 80):
    """(g) mean UNPAIRED probability over named regions of a strand (0-based,
    half-open), via local-fold window probabilities.  `regions` e.g.
    {'guideA': (start, end)}.  Returns mean P(unpaired) per region."""
    md = RNA.md()
    md.max_bp_span = min(len(strand), 150)
    L = min(winsize, len(strand))
    up = RNA.fold_compound(strand, md, RNA.OPTION_WINDOW)
    # accumulate unpaired probabilities of length-1 over all positions
    probs = np.full(len(strand) + 1, np.nan)
    data = {"u": np.zeros(len(strand) + 1)}

    def cb(v, vv, i, maxsize, what, data):
        if what & RNA.PROBS_WINDOW_UP:
            if vv is not None and len(vv) > 1 and vv[1] is not None:
                data["u"][i] = vv[1]
    up.probs_window(1, RNA.PROBS_WINDOW_UP, cb, data)
    out = {}
    for name, (a, b) in regions.items():
        seg = data["u"][a + 1 : b + 1]
        seg = seg[~np.isnan(seg)]
        out[name] = float(seg.mean()) if len(seg) else float("nan")
    return out


def metric_agreement(predicted_pairs: set, reference_nested: set):
    """(h) sensitivity / PPV / F1 of predicted pairs vs nested reference."""
    tp = len(predicted_pairs & reference_nested)
    fp = len(predicted_pairs - reference_nested)
    fn = len(reference_nested - predicted_pairs)
    sens = tp / (tp + fn) if tp + fn else float("nan")
    ppv = tp / (tp + fp) if tp + fp else float("nan")
    f1 = 2 * sens * ppv / (sens + ppv) if sens and ppv and not (np.isnan(sens) or np.isnan(ppv)) else float("nan")
    return {"tp": tp, "fp": fp, "fn": fn, "sensitivity": sens, "ppv": ppv, "f1": f1}


def dotbracket_to_pairs(db: str, pos2intron: dict):
    """Convert an MFE dot-bracket to a set of (intron_i, intron_j) pairs, keeping
    only pairs where both ends have an intron coordinate."""
    stack, pairs = [], set()
    for k, ch in enumerate(db, start=1):
        if ch == "(":
            stack.append(k)
        elif ch == ")":
            i = stack.pop()
            if i in pos2intron and k in pos2intron:
                a, b = sorted((pos2intron[i], pos2intron[k]))
                pairs.add((a, b))
    return pairs


# --------------------------------------------------------------------------- #
def reference_ceiling():
    """(h) on the bare ribozyme: fold L-21 ScaI (intron 22..414) alone and score
    predicted MFE pairs against the nested reference.  This is the method's
    ceiling in this system."""
    seq = icanon(RZ_SPAN[0], RZ_SPAN[1])          # canonical 22..414
    fc = RNA.fold_compound(seq)
    db, mfe = fc.mfe()
    pos2intron = {k + 1: RZ_SPAN[0] + k for k in range(len(seq))}
    pred = dotbracket_to_pairs(db, pos2intron)
    _, nested, _ = _ref_pair_set()
    # restrict reference to the folded span
    nested_in_span = {(i, j) for (i, j) in nested
                      if RZ_SPAN[0] <= i <= RZ_SPAN[1] and RZ_SPAN[0] <= j <= RZ_SPAN[1]}
    ag = metric_agreement(pred, nested_in_span)
    # per-helix recovery
    by_helix, _, _ = _ref_pair_set()
    per_helix = {}
    for hname, pairs in by_helix.items():
        ps = set(pairs)
        rec = len(pred & ps)
        per_helix[hname] = (rec, len(ps))
    return {"mfe": float(mfe), **ag, "per_helix": per_helix,
            "ref_pairs_in_span": len(nested_in_span)}


# --------------------------------------------------------------------------- #
def predicted_core_pairs(fold: Fold) -> set:
    """(i,j) intron pairs present in this fold's MFE structure (core only)."""
    db = fold.mfe_struct.replace("&", "")   # cut points carry no bracket
    return dotbracket_to_pairs(db, fold.concat2intron)


def metric_agreement_state(fold: Fold):
    """(h) for a construct state: predicted MFE core pairs vs nested reference,
    restricted to intron positions actually present in this construct."""
    _, nested, _ = _ref_pair_set()
    present = set(fold.concat2intron.values())
    ref_here = {(i, j) for (i, j) in nested if i in present and j in present}
    pred = predicted_core_pairs(fold)
    return metric_agreement(pred, ref_here)


def score_construct(construct: Construct, constrained=True) -> dict:
    """Metrics for each state of a construct.  (f) constrained cost and (h)
    agreement are computed on the assembled state(s) only."""
    folds = fold_construct(construct)
    states = construct.states()
    rows = {}
    for st, fold in folds.items():
        row = {
            "mfe": fold.mfe, "efe": fold.efe,
            "core_integrity": metric_core_integrity(fold),
            "interference": metric_interference(fold),
            "assembly": metric_assembly(fold, construct),
            "p2": metric_p2(fold),
            "p1": metric_p1(fold, construct),
        }
        if st in ("AB", "AB_target"):
            row["agreement"] = metric_agreement_state(fold)
            if constrained:
                row["constrained"] = metric_constrained_cost(construct, st, states[st], fold)
        rows[st] = row
    return {"folds": folds, "metrics": rows}


def compact(construct: Construct, scored: dict) -> dict:
    """Serializable per-construct summary (drops raw bpp matrices)."""
    out = {"name": construct.name, "note": construct.note,
           "reconstructed": construct.reconstructed, "states": {}}
    for st, m in scored["metrics"].items():
        fold = scored["folds"][st]
        ci = m["core_integrity"]
        per_helix = {h: v["mean_bpp"] for h, v in ci.items() if h != "_overall"}
        out["states"][st] = {
            "mfe": m["mfe"], "efe": m["efe"],
            "core_overall": ci["_overall"]["mean_bpp"],
            "core_nested": ci["_overall"]["nested_mean_bpp"],
            "per_helix_bpp": per_helix,
            "interference_mean": m["interference"]["mean"],
            "interference_max": m["interference"]["max"],
            "interference_track": m["interference"]["track"],
            "assembly_interstrand": m["assembly"]["interstrand_expected"],
            "assembly_intended": m["assembly"]["intended_mean_bpp"],
            "p2_bpp": m["p2"]["mean_bpp"],
            "igs_available": m["p1"]["igs_available"],
            "p1_direct": m["p1"]["p1_direct"],
            "agreement": m.get("agreement"),
            "constrained": m.get("constrained"),
            "predicted_core_pairs": sorted(predicted_core_pairs(fold)),
        }
    return out


def score_and_cache(constructs: dict, cache_path="results/metrics.pkl",
                    constrained=True, verbose=True) -> dict:
    import os, pickle, time
    os.makedirs(os.path.dirname(cache_path), exist_ok=True)
    results = {}
    for name, c in constructs.items():
        t = time.time()
        scored = score_construct(c, constrained=constrained)
        results[name] = compact(c, scored)
        if verbose:
            print(f"  scored {name:8s} in {time.time()-t:5.1f}s", flush=True)
    payload = {"constructs": results, "ceiling": reference_ceiling()}
    with open(cache_path, "wb") as fh:
        pickle.dump(payload, fh)
    return payload


def load_cache(cache_path="results/metrics.pkl"):
    import pickle
    with open(cache_path, "rb") as fh:
        return pickle.load(fh)


if __name__ == "__main__":
    import sys
    if "--run-series" in sys.argv:
        from constructs import all_constructs
        print("Folding + scoring the full construct series (cached to results/metrics.pkl):")
        score_and_cache(all_constructs())
        print("done.")
        sys.exit(0)
    print("=== (h) reference ceiling: bare L-21 ScaI ribozyme MFE vs nested reference ===")
    c = reference_ceiling()
    print(f"  MFE {c['mfe']:.1f} kcal/mol over {c['ref_pairs_in_span']} nested ref pairs in span")
    print(f"  sensitivity {c['sensitivity']:.2f}  PPV {c['ppv']:.2f}  F1 {c['f1']:.2f}"
          f"  (tp={c['tp']} fp={c['fp']} fn={c['fn']})")
    print("  per-helix recovery (recovered / total):")
    for h, (rec, tot) in sorted(c["per_helix"].items()):
        print(f"    {h:9s} {rec}/{tot}")
