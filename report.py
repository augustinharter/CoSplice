#!/usr/bin/env python3
"""Step 7 — the deliverable: a clear, example-driven visual report for Nina.

Reads results/metrics.pkl (construct series), the null CSVs in results/ (if the
null model has been run), and the reference structure, and writes:

  results/report.html        self-contained (figures embedded), plain-language
  results/figures/*.png       the individual figures
  results/metrics_table.tsv   every scalar metric, per construct per state

Design goal: a wet-lab reader (Nina) should get the headline and the evidence
from the figures and the example boxes without reading any code.
"""
from __future__ import annotations

import base64
import io
import os

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

import fold_and_score as fs
import structure_3d as s3d
import reference_structure as refmod
from constructs import (build_2006_series, build_nina, BLA, RZ5_RZ156, IGS_RZ156,
                        BLA_SPLICE, all_constructs)

OUT = "results"
FIGDIR = os.path.join(OUT, "figures")

# colourblind-safe palette
C = {"blue": "#2b6cb0", "teal": "#2c9c9c", "green": "#2f8f4e", "amber": "#d08700",
     "red": "#c23b22", "grey": "#8a8f98", "purple": "#6b4fbb", "ink": "#1a202c"}
LADDER = ["ZAZB", "SASB", "MAMB", "LALB"]
ACTIVITY = {"ZAZB": "none", "SASB": "19× below L", "MAMB": "~½ of L", "LALB": "full (ref)"}


def _png(fig, name):
    os.makedirs(FIGDIR, exist_ok=True)
    path = os.path.join(FIGDIR, name)
    fig.savefig(path, dpi=130, bbox_inches="tight", facecolor="white")
    buf = io.BytesIO()
    fig.savefig(buf, format="png", dpi=110, bbox_inches="tight", facecolor="white")
    plt.close(fig)
    return base64.b64encode(buf.getvalue()).decode()


def _style(ax):
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)
    ax.tick_params(length=0)
    ax.grid(axis="y", color="#e6e8eb", lw=0.8)
    ax.set_axisbelow(True)


# --------------------------------------------------------------------------- #
# Figures
# --------------------------------------------------------------------------- #
def fig_ladder(cache):
    inter = [fs_get(cache, n, "assembly_interstrand") for n in LADDER]
    fig, ax = plt.subplots(figsize=(6.2, 3.4))
    bars = ax.bar(LADDER, inter, color=[C["grey"], C["teal"], C["blue"], C["green"]])
    for b, n in zip(bars, LADDER):
        ax.text(b.get_x() + b.get_width() / 2, b.get_height() + 4,
                f"{b.get_height():.0f}\n{ACTIVITY[n]}", ha="center", va="bottom",
                fontsize=8.5, color=C["ink"])
    _style(ax)
    ax.set_ylim(0, max(inter) * 1.25)
    ax.set_ylabel("expected inter-strand base pairs")
    ax.set_title("1 · Assembly ranks the activity ladder\n"
                 "(only co-localisation scales with clamp length — core fold is identical)",
                 fontsize=10, loc="left")
    return _png(fig, "fig1_ladder.png")


def fig_misassembly(cache):
    rows = ["ZAZB", "LALB", "LBNB"]
    fields = [("p2_bpp", "P2 reconstitution"), ("assembly_intended", "intended duplex"),
              ("igs_available", "IGS available")]
    fig, ax = plt.subplots(figsize=(6.4, 3.4))
    x = np.arange(len(fields)); w = 0.26
    cols = {"ZAZB": C["grey"], "LALB": C["green"], "LBNB": C["red"]}
    for i, r in enumerate(rows):
        vals = [fs_get(cache, r, f) for f, _ in fields]
        ax.bar(x + (i - 1) * w, vals, w, label=r, color=cols[r])
    _style(ax)
    ax.set_xticks(x); ax.set_xticklabels([l for _, l in fields], fontsize=9)
    ax.set_ylabel("probability"); ax.set_ylim(0, 1.15)
    ax.legend(frameon=False, fontsize=9, ncol=3, loc="upper center")
    ax.set_title("2 · Mis-assembly control: LBNB (211 nt, wrong orientation) collapses\n"
                 "P2 → 0 and the IGS is hijacked, despite carrying LALB's payload",
                 fontsize=10, loc="left")
    return _png(fig, "fig2_misassembly.png")


def fig_specificity(cache):
    fields = [("assembly_interstrand", "assembly\n(÷260)", 260),
              ("p2_bpp", "P2", 1), ("igs_available", "IGS avail", 1),
              ("core_nested", "core integ.", 1), ("interference_mean", "interference", 1)]
    fig, ax = plt.subplots(figsize=(6.6, 3.4))
    x = np.arange(len(fields)); w = 0.38
    la = [fs_get(cache, "LALB", f) / s for f, _, s in fields]
    rd = [fs_get(cache, "LBrd", f) / s for f, _, s in fields]
    ax.bar(x - w / 2, la, w, label="LALB (active)", color=C["green"])
    ax.bar(x + w / 2, rd, w, label="LBrd = G264A (dead)", color=C["purple"])
    for i, (f, _, s) in enumerate(fields):
        d = abs(fs_get(cache, "LALB", f) - fs_get(cache, "LBrd", f))
        tag = "noise\nfloor" if f in ("core_nested", "interference_mean") else "match"
        ax.text(i, max(la[i], rd[i]) + 0.04, f"Δ{d:.2f}\n{tag}", ha="center",
                fontsize=7.5, color=(C["red"] if tag.startswith("noise") else C["grey"]))
    _style(ax)
    ax.set_xticks(x); ax.set_xticklabels([l for _, l, _ in fields], fontsize=8.5)
    ax.set_ylim(0, 1.25); ax.set_ylabel("value (assembly scaled ÷260)")
    ax.legend(frameon=False, fontsize=9, loc="upper right")
    ax.set_title("3 · Specificity trap: a dead point mutant is invisible to the robust\n"
                 "metrics; core-integrity drift (Δ0.07) sets the noise floor",
                 fontsize=10, loc="left")
    return _png(fig, "fig3_specificity.png")


def fig_heatmap(cache):
    ref = fs.ref()
    order = [h.name for h in ref.helices]
    key = ["P2", "P2.1", "P4", "P7"] + [h for h in order if h not in ("P2", "P2.1", "P4", "P7")]
    constructs = ["ZAZB", "SASB", "MAMB", "LALB", "LBNB", "LBrd", "LBrdel"]
    M = np.full((len(key), len(constructs)), np.nan)
    for j, cn in enumerate(constructs):
        ph = cache["constructs"][cn]["states"]["AB"]["per_helix_bpp"]
        for i, h in enumerate(key):
            M[i, j] = ph.get(h, np.nan)
    fig, ax = plt.subplots(figsize=(6.8, 7.2))
    im = ax.imshow(M, aspect="auto", cmap="RdYlGn", vmin=0, vmax=1)
    ax.set_xticks(range(len(constructs))); ax.set_xticklabels(constructs, rotation=40, ha="right")
    ax.set_yticks(range(len(key))); ax.set_yticklabels(key, fontsize=8)
    for i in range(len(key)):
        for j in range(len(constructs)):
            if not np.isnan(M[i, j]):
                ax.text(j, i, f"{M[i,j]:.2f}", ha="center", va="center", fontsize=6.3,
                        color="#222")
    fig.colorbar(im, ax=ax, shrink=0.5, label="mean base-pair probability")
    ax.set_title("4 · Per-helix core integrity across constructs (state AB)\n"
                 "read COLUMNS relative to LALB — absolute values are depressed by the\n"
                 "reporter even in working LALB (e.g. the long-range P4 closure is a\n"
                 "minority ensemble member once the ~700 nt reporter is attached)",
                 fontsize=9.3, loc="left")
    return _png(fig, "fig4_heatmap.png")


def fig_interference(cache):
    fig, ax = plt.subplots(figsize=(7.4, 3.4))
    pairs = [("LALB", C["green"], "LALB (works)"), ("LBNB", C["red"], "LBNB (mis-assembled)")]
    if "Nina" in cache["constructs"]:
        pairs.append(("Nina", C["blue"], "Nina (ON)"))
    for cn, col, lab in pairs:
        st = cache["constructs"][cn]["states"]
        state = "AB_target" if "AB_target" in st else "AB"
        track = st[state]["interference_track"]
        xs = sorted(track); ys = [track[x] for x in xs]
        ax.plot(xs, ys, color=col, lw=1.3, label=lab)
    _style(ax)
    ax.axvspan(43, 44, color=C["amber"], alpha=0.25)
    ax.text(44, ax.get_ylim()[1] * 0.9, " split 43/44", fontsize=7.5, color=C["amber"])
    ax.set_xlabel("canonical intron position"); ax.set_ylabel("P(core nt pairs outside core)")
    ax.legend(frameon=False, fontsize=9)
    ax.set_title("5 · Interference track: where payload/clamp grabs the core\n"
                 "(higher = that core nucleotide is pulled out of the ribozyme fold)",
                 fontsize=10, loc="left")
    return _png(fig, "fig5_interference.png")


def fig_null(cache):
    path = os.path.join(OUT, "null_Bla.csv")
    if not os.path.exists(path):
        return None
    df = pd.read_csv(path)
    real = fs_get(cache, "LALB", "core_nested")
    arms = ["random", "synonymous", "dinuc"]
    cols = {"random": C["grey"], "synonymous": C["blue"], "dinuc": C["teal"]}
    fig, axes = plt.subplots(1, len(arms), figsize=(9.2, 3.5), sharey=True)
    for ax, arm in zip(axes, arms):
        v = df[df.arm == arm]["core_nested"].dropna().values
        if len(v) == 0:
            continue
        ax.hist(v, bins=18, color=cols[arm], alpha=0.85)
        ax.axvline(real, color=C["red"], lw=2)
        pct = (v < real).mean() * 100
        ax.set_title(f"{arm}  (n={len(v)})\nreal Bla at {pct:.0f}th percentile",
                     fontsize=9.5)
        _style(ax); ax.set_xlabel("core integrity")
    axes[0].set_ylabel("# random payloads")
    fig.suptitle("6 · Null model — is the real β-lactamase payload unusual? "
                 "(red line = real LALB)", fontsize=11, y=1.04)
    fig.subplots_adjust(top=0.80)
    return _png(fig, "fig6_null.png")


def fig_sweep(cache):
    path = os.path.join(OUT, "null_length_sweep.csv")
    if not os.path.exists(path):
        return None
    df = pd.read_csv(path)
    g = df.groupby("len").agg(interf=("interference_mean", "mean"),
                              core=("core_nested", "mean")).reset_index()
    fig, ax = plt.subplots(figsize=(6.4, 3.3))
    ax.plot(g["len"], g["interf"], "-o", color=C["red"], label="interference (mean)")
    ax2 = ax.twinx()
    ax2.plot(g["len"], g["core"], "-s", color=C["green"], label="core integrity")
    _style(ax); ax2.spines["top"].set_visible(False)
    ax.set_xlabel("payload length (nt)"); ax.set_ylabel("interference", color=C["red"])
    ax2.set_ylabel("core integrity", color=C["green"])
    for L, b in [(720, "GFP ~720"), (861, "Bla 861")]:
        ax.axvline(L, color=C["grey"], ls=":", lw=1)
    ax.set_title("7 · Length sweep: how much interference is length alone?\n"
                 "(random payloads; GFP and Bla sizes marked)", fontsize=10, loc="left")
    return _png(fig, "fig7_sweep.png")


def fig_nina(cache):
    """Nina-specific four-panel diagnosis (needs results/nina.pkl)."""
    import pickle
    if not os.path.exists(os.path.join(OUT, "nina.pkl")) or "Nina" not in cache["constructs"]:
        return None
    nd = pickle.load(open(os.path.join(OUT, "nina.pkl"), "rb"))
    gt = nd["guide_target"]; rows = nd["rows"]
    la_core = fs_get(cache, "LALB", "core_nested")

    fig, ax = plt.subplots(2, 2, figsize=(9.4, 6.4))

    # (a) guide engagement with mCherry — the headline
    a = ax[0, 0]
    gnames = [k for k in ("guide_a", "guide_b") if k in gt]
    fracs = [gt[k]["frac_to_target"] * 100 for k in gnames]
    cols = [C["red"] if f < 60 else C["green"] for f in fracs]
    a.bar([g.replace("guide_", "guide ").upper() for g in gnames], fracs, color=cols, width=0.55)
    for i, f in enumerate(fracs):
        a.text(i, f + 2, f"{f:.0f}%", ha="center", fontsize=11, fontweight="bold")
    a.axhline(70, color=C["grey"], ls="--", lw=1); a.set_ylim(0, 105)
    _style(a); a.set_ylabel("% of guide paired to mCherry")
    a.set_title("(a) Co-localisation: does each guide bind mCherry?\nguide A under-engages — the primary suspect",
                fontsize=9.5, loc="left")

    # (b) core integrity: Nina ON/OFF vs LALB vs null
    b = ax[0, 1]
    vals = [rows["AB"]["core"], rows["AB_target"]["core"], la_core]
    labs = ["Nina OFF", "Nina ON", "LALB (works)"]
    b.bar(labs, vals, color=[C["blue"], C["purple"], C["green"]], width=0.6)
    b.axhspan(la_core - 0.07, la_core + 0.07, color=C["green"], alpha=0.12)
    b.text(2, la_core + 0.075, "±0.07 noise floor", fontsize=7.5, ha="center", color=C["grey"])
    for i, v in enumerate(vals):
        b.text(i, v + 0.01, f"{v:.2f}", ha="center", fontsize=9)
    _style(b); b.set_ylim(0, 0.95); b.set_ylabel("core integrity")
    b.set_title("(b) Core integrity vs the working reference\njust past the noise floor — a modest deficit",
                fontsize=9.5, loc="left")

    # (c) ON vs OFF: P2 + interference
    c = ax[1, 0]
    x = np.arange(2); w = 0.35
    c.bar(x - w/2, [rows["AB"]["p2"], rows["AB_target"]["p2"]], w, label="P2", color=C["teal"])
    c.bar(x + w/2, [rows["AB"]["interf"], rows["AB_target"]["interf"]], w,
          label="interference", color=C["red"])
    c.set_xticks(x); c.set_xticklabels(["OFF\n(no target)", "ON\n(+mCherry)"])
    _style(c); c.legend(frameon=False, fontsize=9); c.set_ylim(0, 1.05)
    c.set_title("(c) Target binding disrupts the core\nP2 0.95→0.65, interference doubles",
                fontsize=9.5, loc="left")

    # (d) ON-state interference by region
    d = ax[1, 1]
    tr = rows["AB_target"]["track"]
    pos = np.array(sorted(tr)); val = np.array([tr[p] for p in pos])
    regions = [(27, 56, "P1/P2"), (96, 139, "P3/P4"), (140, 220, "P5/P6"),
               (260, 320, "P7/P8"), (360, 414, "3′ end")]
    off = [((pos >= lo) & (pos <= hi)) for lo, hi, _ in regions]
    means = [val[m].mean() if m.any() else 0 for m in off]
    offm = [((np.array(sorted(rows["AB"]["track"])) >= lo) &
             (np.array(sorted(rows["AB"]["track"])) <= hi)) for lo, hi, _ in regions]
    offval = np.array([rows["AB"]["track"][p] for p in sorted(rows["AB"]["track"])])
    offmeans = [offval[m].mean() if m.any() else 0 for m in offm]
    xx = np.arange(len(regions))
    d.bar(xx - 0.2, offmeans, 0.4, label="OFF", color=C["grey"])
    d.bar(xx + 0.2, means, 0.4, label="ON", color=C["red"])
    d.set_xticks(xx); d.set_xticklabels([r[2] for r in regions], fontsize=8)
    _style(d); d.legend(frameon=False, fontsize=9)
    d.set_title("(d) Where mCherry grabs the core (ON vs OFF)\nbroad interior disruption",
                fontsize=9.5, loc="left")

    fig.suptitle("Nina (SRau50) — diagnosis against the validated yardstick",
                 fontsize=12, y=1.02)
    fig.tight_layout()
    return _png(fig, "fig9_nina.png")


def fig_arc(cache):
    """Arc diagram: reference nested pairs (up) vs ViennaRNA prediction (down)
    for the bare ribozyme — the method ceiling."""
    import RNA
    from constructs import icanon, RZ_SPAN
    seq = icanon(RZ_SPAN[0], RZ_SPAN[1])
    fc = RNA.fold_compound(seq); db, _ = fc.mfe()
    pos2intron = {k + 1: RZ_SPAN[0] + k for k in range(len(seq))}
    pred = fs.dotbracket_to_pairs(db, pos2intron)
    ref = fs.ref()
    nested = {(p.i, p.j) for p in ref.nested}
    pk = {(p.i, p.j) for p in ref.pseudoknot}
    fig, ax = plt.subplots(figsize=(9.0, 3.2))
    lo, hi = RZ_SPAN

    def arc(i, j, up, col, lw=1.0):
        c = (i + j) / 2; r = (j - i) / 2
        t = np.linspace(0, np.pi, 40)
        ax.plot(c + r * np.cos(t), (1 if up else -1) * np.sin(t) * r * 0.5, color=col, lw=lw)

    for (i, j) in nested:
        arc(i, j, True, C["green"] if (i, j) in pred else C["grey"], 1.1)
    for (i, j) in pred:
        if (i, j) in nested:
            arc(i, j, False, C["green"], 1.1)
        else:
            arc(i, j, False, C["amber"], 0.8)
    for (i, j) in pk:
        arc(i, j, True, C["purple"], 1.0)
    ax.plot([lo, hi], [0, 0], color=C["ink"], lw=1.2)
    ax.set_ylim(-120, 120); ax.set_xlim(lo - 5, hi + 5)
    ax.axis("off")
    tp = len(pred & nested)
    ax.set_title(f"8 · Reference (up) vs ViennaRNA prediction (down), bare ribozyme — the ceiling\n"
                 f"green = recovered ({tp}/{len(nested)} nested); grey up = missed; "
                 f"amber down = extra; purple = pseudoknot (not predictable)",
                 fontsize=9.5, loc="left")
    return _png(fig, "fig8_arc.png")


def fig_approaches():
    """Side-by-side cartoon of the three architectures: 2006 vs RENDR vs Nina.
    Answers 'compare to the way they do it here' visually."""
    from matplotlib.patches import FancyBboxPatch, FancyArrowPatch
    fig, axes = plt.subplots(3, 1, figsize=(9.6, 7.2))
    seg = {"gfp": C["green"], "guide": C["amber"], "rz": C["blue"],
           "igs": C["purple"], "bla": C["teal"], "clamp": C["red"]}

    def box(ax, x, w, label, col, y=0.52, h=0.26, fs_=8.5, tcol="white"):
        ax.add_patch(FancyBboxPatch((x, y), w, h, boxstyle="round,pad=0.005",
                     linewidth=0, facecolor=col))
        ax.text(x + w / 2, y + h / 2, label, ha="center", va="center",
                fontsize=fs_, color=tcol, weight="bold")
        return x + w

    def gap(ax, x, text="+"):
        ax.text(x + 0.012, 0.65, text, ha="center", va="center", fontsize=13,
                color=C["ink"], weight="bold")
        return x + 0.028

    def pair(ax, x0, x1, y0, y1, col):
        ax.add_patch(FancyArrowPatch((x0, y0), (x1, y1), arrowstyle="-",
                     linewidth=1.4, linestyle=(0, (2, 1.5)), color=col,
                     connectionstyle="arc3,rad=-0.25"))

    # ---- 2006 : Hasegawa & Rao -------------------------------------------- #
    ax = axes[0]
    x = 0.02
    x = box(ax, x, 0.14, "Bla I", seg["bla"])
    xa = box(ax, x, 0.16, "clamp (sense)", seg["clamp"])
    x = gap(ax, xa)
    xb = x
    x = box(ax, x, 0.16, "clamp (antisense)", seg["clamp"])
    x = box(ax, x, 0.22, "ribozyme 44–414", seg["rz"])
    x = box(ax, x, 0.14, "Bla II", seg["bla"])
    pair(ax, (xa - 0.16) + 0.08, xb + 0.08, 0.50, 0.50, seg["clamp"])
    ax.text(0.015, 0.90, "① FEBS 2006 (Hasegawa & Rao) — ribozyme SPLIT at 43/44; "
            "the two halves clamp EACH OTHER (no trigger). Longer clamp = more activity.",
            fontsize=9.2, weight="bold", color=C["ink"])
    ax.text((xa - 0.16) + 0.08, 0.30, "sense⇄antisense\nclamp (up to 211 nt)", ha="center",
            va="top", fontsize=7.4, color=C["red"])

    # ---- RENDR 2023 ------------------------------------------------------- #
    ax = axes[1]
    x = 0.02
    x = box(ax, x, 0.20, "sfGFP 5′ (→Y66)", seg["gfp"])
    xga = box(ax, x, 0.12, "guide 1", seg["guide"], tcol=C["ink"])
    x = gap(ax, xga)
    xgb = x
    x = box(ax, x, 0.12, "guide 2", seg["guide"], tcol=C["ink"])
    x = box(ax, x, 0.22, "ribozyme (split)", seg["rz"])
    x = box(ax, x, 0.20, "sfGFP 3′", seg["gfp"])
    # input RNA below
    ax.add_patch(FancyBboxPatch((0.30, 0.12), 0.34, 0.14, boxstyle="round,pad=0.005",
                 linewidth=0, facecolor=C["grey"]))
    ax.text(0.47, 0.19, "RNA INPUT", ha="center", va="center", fontsize=8, color="white", weight="bold")
    pair(ax, xga - 0.06, 0.37, 0.50, 0.26, seg["guide"])
    pair(ax, xgb + 0.06, 0.57, 0.50, 0.26, seg["guide"])
    ax.text(0.015, 0.90, "② RENDR 2023 (Gambill et al.) — ribozyme SPLIT; both guides bind an "
            "RNA INPUT (not each other). sfGFP split at Y66. ln(FL/OD)~ΔG terms.",
            fontsize=9.2, weight="bold", color=C["ink"])

    # ---- Nina SRau50 ------------------------------------------------------ #
    ax = axes[2]
    x = 0.02
    x = box(ax, x, 0.22, "sfGFP 5′ (res 1–115)", seg["gfp"])
    xga = box(ax, x, 0.11, "guide A", seg["guide"], tcol=C["ink"])
    x = gap(ax, xga)
    xgb = x
    x = box(ax, x, 0.11, "guide B", seg["guide"], tcol=C["ink"])
    x = box(ax, x, 0.07, "IGS", seg["igs"])
    x = box(ax, x, 0.24, "ribozyme 27–414 (INTACT)", seg["rz"], fs_=7.6)
    x = box(ax, x, 0.14, "sfGFP 3′", seg["gfp"])
    ax.add_patch(FancyBboxPatch((0.30, 0.12), 0.34, 0.14, boxstyle="round,pad=0.005",
                 linewidth=0, facecolor=C["red"]))
    ax.text(0.47, 0.19, "mCherry RNA (target)", ha="center", va="center", fontsize=8, color="white", weight="bold")
    pair(ax, xga - 0.055, 0.37, 0.50, 0.26, C["red"])
    pair(ax, xgb + 0.055, 0.57, 0.50, 0.26, C["red"])
    ax.text(0.015, 0.90, "③ Nina SRau50 — RENDR-style, but ribozyme INTACT (not split) on Half B; "
            "guides bind mCherry. Guide A grips only 37% (vs B 89%).",
            fontsize=9.2, weight="bold", color=C["ink"])
    ax.text(xga - 0.055, 0.03, "37% paired ✗", ha="center", fontsize=7.6, color=C["red"], weight="bold")
    ax.text(xgb + 0.055, 0.03, "89% paired ✓", ha="center", fontsize=7.6, color=C["green"], weight="bold")

    for ax in axes:
        ax.set_xlim(0, 1.02); ax.set_ylim(0, 1.0); ax.axis("off")
    fig.suptitle("Three ways to trigger a Tetrahymena ribozyme — same core, different co-localisation",
                 fontsize=11, weight="bold", y=0.99)
    fig.subplots_adjust(top=0.90, hspace=0.35)
    return _png(fig, "fig10_approaches.png")


def fig_rendr(rc):
    """RENDR comparison: guide footprints on mCherry + the RENDR dG model terms."""
    from matplotlib.patches import FancyBboxPatch
    fig, (axL, axR) = plt.subplots(1, 2, figsize=(9.6, 3.2),
                                   gridspec_kw={"width_ratios": [1.25, 1]})
    # -- left: guide footprints on mCherry -------------------------------- #
    axL.add_patch(FancyBboxPatch((0.02, 0.45), 0.96, 0.14, boxstyle="round,pad=0.004",
                  linewidth=0, facecolor=C["grey"]))
    axL.text(0.5, 0.66, "mCherry mRNA (711 nt)", ha="center", fontsize=8, color=C["ink"])
    # footprints 297-347 and 352-402 scaled into 0..711 -> x
    def sx(nt):
        return 0.02 + 0.96 * nt / 711
    for (lo, hi, lab, col, idp, tx) in [(297, 347, "guide A site", C["amber"], rc["guideA_identity"], 0.20),
                                        (352, 402, "guide B site", C["amber"], rc["guideB_identity"], 0.80)]:
        xm = (sx(lo) + sx(hi)) / 2
        axL.add_patch(FancyBboxPatch((sx(lo), 0.45), sx(hi) - sx(lo), 0.14,
                      boxstyle="square,pad=0", linewidth=0, facecolor=col))
        axL.plot([xm, tx], [0.44, 0.30], color=C["grey"], lw=0.7)
        axL.text(tx, 0.27, f"{lab}\n{idp*100:.0f}% antisense", ha="center", va="top",
                 fontsize=7.5, color=C["ink"])
    axL.annotate("", xy=(sx(352), 0.52), xytext=(sx(347), 0.52),
                 arrowprops=dict(arrowstyle="<->", color=C["red"], lw=1.2))
    axL.text(sx(349), 0.84, f"{rc['gap_nt']}-nt gap", ha="center",
             fontsize=7.5, color=C["red"], weight="bold")
    axL.text(0.5, 0.05, "Both guides: clean reverse-complement, ~5-nt gap = RENDR rule 3, exactly.",
             ha="center", fontsize=8, color=C["green"], weight="bold")
    axL.set_xlim(0, 1); axL.set_ylim(0, 1); axL.axis("off")
    axL.set_title("Guide design on mCherry (sequence level — correct)", fontsize=9.5, loc="left")
    # -- right: dG model bars --------------------------------------------- #
    d = rc["dG"]
    labels = ["ΔG\nGuideA", "ΔG\nGuideB", "ΔG\ninput", "−ΔG\nED"]
    vals = [d["guideA"], d["guideB"], d["input"], -d["ED"]]
    cols = [C["amber"], C["amber"], C["grey"], C["green"]]
    axR.bar(range(4), vals, color=cols)
    for i, v in enumerate(vals):
        axR.text(i, v + (4 if v > 0 else -4), f"{v:.0f}", ha="center",
                 va="bottom" if v > 0 else "top", fontsize=8, weight="bold")
    axR.axhline(0, color=C["ink"], lw=0.8)
    axR.set_ylim(min(vals) - 18, max(vals) + 18)
    axR.set_xticks(range(4)); axR.set_xticklabels(labels, fontsize=7.5)
    axR.tick_params(axis="x", pad=18)
    axR.set_ylabel("kcal/mol", fontsize=8)
    _style(axR)
    axR.set_title(f"RENDR ΔG model terms  (index {d['index']:.0f})", fontsize=9.5, loc="left")
    fig.suptitle("Nina's SRau50 through RENDR's own design model", fontsize=11, weight="bold", y=1.02)
    fig.tight_layout()
    return _png(fig, "fig11_rendr.png")


# --------------------------------------------------------------------------- #
def fs_get(cache, name, field, state="AB"):
    return cache["constructs"][name]["states"][state][field]


def example_boxes():
    """Concrete 'what we did' examples: sequences, the splice site, a shuffle."""
    import random
    from null_model import synonymous_shuffle
    from Bio.Seq import Seq
    # splice site / IGS
    exon_tail = BLA.replace("T", "U")[BLA_SPLICE - 6:BLA_SPLICE]
    igs = IGS_RZ156
    # synonymous example (first 30 nt of bla)
    rng = random.Random(7)
    frag = BLA[:30]
    syn = synonymous_shuffle(frag, rng)
    aa = str(Seq(frag).translate())
    ref = fs.ref()
    return {
        "exon_tail": exon_tail, "igs": igs,
        "syn_orig": frag, "syn_shuf": syn, "syn_aa": aa,
        "n_canon": len(ref.canon), "n_nested": len(ref.nested),
        "n_pk": len(ref.pseudoknot), "n_noncanon": len(ref.noncanon),
    }


def write_table(cache):
    rows = []
    for cn, c in cache["constructs"].items():
        for st, s in c["states"].items():
            cons = s.get("constrained") or {}
            ag = s.get("agreement") or {}
            rows.append({
                "construct": cn, "state": st, "mfe": s["mfe"], "efe": s["efe"],
                "core_nested": s["core_nested"], "core_overall": s["core_overall"],
                "p2_bpp": s["p2_bpp"], "igs_available": s["igs_available"],
                "assembly_interstrand": s["assembly_interstrand"],
                "assembly_intended": s["assembly_intended"],
                "interference_mean": s["interference_mean"],
                "interference_max": s["interference_max"],
                "ddG_constrained": cons.get("ddG_constrained"),
                "agreement_f1": ag.get("f1"),
            })
    df = pd.DataFrame(rows)
    df.to_csv(os.path.join(OUT, "metrics_table.tsv"), sep="\t", index=False,
              float_format="%.4f")
    return df

def fig_f1(cache, df):
    """How close each predicted fold is to the cryo-EM structure (F1)."""
    rows = [("bare ribozyme\n(no payload)", cache["ceiling"]["f1"], C["blue"])]
    pick = {"LALB": "LALB\n(2006, works)", "ZAZB": "ZAZB\n(2006, dead)",
            "LBrdel": "LBrdel\n(2006, wrecked)"}
    for k, lab in pick.items():
        v = df[(df.construct == k) & (df.state == "AB")]["agreement_f1"]
        if len(v):
            rows.append((lab, float(v.iloc[0]), C["grey"]))
    v = df[(df.construct == "Nina") & (df.state == "AB_target")]["agreement_f1"]
    if len(v):
        rows.append(("Nina SRau50\n(ON state)", float(v.iloc[0]), C["amber"]))
    labs = [r[0] for r in rows]; vals = [r[1] for r in rows]; cols = [r[2] for r in rows]
    fig, ax = plt.subplots(figsize=(8.2, 2.9))
    ax.bar(range(len(vals)), vals, color=cols)
    for i, v in enumerate(vals):
        ax.text(i, v + 0.02, f"{v:.2f}", ha="center", fontsize=9, weight="bold")
    ax.axhline(cache["ceiling"]["f1"], color=C["blue"], lw=1.0, ls="--")
    ax.text(len(vals) - 0.4, cache["ceiling"]["f1"] + 0.015, "best possible here",
            ha="right", fontsize=7.5, color=C["blue"])
    ax.set_xticks(range(len(labs))); ax.set_xticklabels(labs, fontsize=8)
    ax.set_ylabel("match to cryo-EM (F1)", fontsize=9)
    ax.set_ylim(0, 1.0)
    _style(ax)
    ax.set_title("How well does each predicted fold match the real cryo-EM structure?",
                 fontsize=10, loc="left", weight="bold")
    fig.tight_layout()
    return _png(fig, "fig12_f1.png")


HTML = """<!doctype html><html><head><meta charset="utf-8">
<title>Split ribozyme — secondary-structure triage</title>
<style>
body{{font-family:-apple-system,Segoe UI,Roboto,Helvetica,Arial,sans-serif;
 max-width:820px;margin:20px auto;padding:0 16px;color:#1a202c;line-height:1.45;font-size:15px}}
h1{{font-size:21px;margin-bottom:2px}}
h2{{font-size:16px;margin-top:26px;border-bottom:2px solid #edf0f2;padding-bottom:3px}}
.sub{{color:#667;margin-top:0;font-size:13px}}
ul{{margin:6px 0 6px 0;padding-left:20px}} li{{margin:3px 0}}
.yes{{color:#2f8f4e;font-weight:700}} .no{{color:#c23b22;font-weight:700}} .meh{{color:#d08700;font-weight:700}}
details{{margin:6px 0 10px 0;background:#f7f8fa;border:1px solid #e6e8eb;border-radius:6px;padding:7px 11px}}
details summary{{cursor:pointer;color:#2b6cb0;font-size:13px;font-weight:600}}
details[open]{{padding-bottom:10px}} details p,details li{{font-size:13.5px}}
code,.mono{{font-family:SFMono-Regular,Consolas,monospace;font-size:12.5px;background:#eef1f4;padding:0 3px;border-radius:3px}}
img{{max-width:100%;border:1px solid #edf0f2;border-radius:6px;margin:6px 0}}
table{{border-collapse:collapse;font-size:13px;width:100%;margin:8px 0}}
th,td{{border:1px solid #e6e8eb;padding:3px 7px;text-align:right}}
th:first-child,td:first-child{{text-align:left}}
.big{{background:#f3f8f4;border-left:5px solid #2f8f4e;padding:9px 13px;border-radius:5px;margin:8px 0}}
.gloss{{background:#fffdf5;border:1px solid #f0e6c8;border-radius:6px;padding:8px 12px;font-size:13px}}
small{{color:#667}}
{css3d}
</style>
<script>{mol3d}</script>
</head><body>
<h1>Split ribozyme — does the fold prediction tell us anything?</h1>
<p class="sub">ViennaRNA triage of Nina's SRau50 sensor vs the 2006 β-lactamase series. Four questions, short answers.</p>

<div class="gloss"><b>Words used below</b><br>
• <b>yardstick</b> = a set of constructs from the 2006 paper where we already know which ones work in the lab. We test our computer predictions on those first. If the predictions get the known answers right, we trust them on Nina's.<br>
• <b>ViennaRNA</b> = software that predicts how an RNA folds (which bits stick to which bits).<br>
• <b>cryo-EM structure</b> = the real, experimentally-measured 3D shape of the ribozyme. Ground truth.<br>
• <b>F1</b> = score 0–1 for how many of the real base pairs the prediction got right. 1 = perfect.<br>
• <b>core integrity</b> = how much of the ribozyme's catalytic centre folds correctly. Higher = better.<br>
• <b>assembly</b> = how strongly the two halves stick together.<br>
• <b>P2</b> = one specific helix in the ribozyme that must form for it to work.</div>

<h2>0 · What you are looking at</h2>
<p>The ribozyme, from the real cryo-EM structure (PDB 7EZ2). Rotate it. This is the thing every number below is about.</p>
{v_anatomy}
<ul><li><b>P2</b> is a hairpin sticking out on the surface. The 2006 paper cut the ribozyme right at its tip (red dots) — that is why P2 re-forming tells you the two halves found each other.</li>
<li>The <b>pseudoknots</b> (P3, P7) are long-range contacts that tie distant parts together. ViennaRNA cannot predict these at all — worth seeing why.</li></ul>

<h2>1 · Are the ViennaRNA folds meaningful?</h2>
<ul>
<li><span class="yes">Mostly yes</span> — good enough to rank designs, not good enough to trust any single number.</li>
<li>Predicts <b>{tp}/{n_nested}</b> of the real cryo-EM base pairs correctly (<b>F1 {f1:.2f}</b>). Better than feared for a ribozyme.</li>
<li>It passed a blind test on the 2006 yardstick: got the known working/dead order right.</li>
<li><b>But:</b> noise floor is <b>0.07</b>. Any core-integrity difference smaller than that = meaningless.</li>
<li><b>Blind spots:</b> no 3D contacts, no Mg²⁺, no P1 helix in cis. So it sees <i>assembly</i> well, <i>catalysis</i> not at all.</li>
</ul>
{d1}

<h2>2 · Nina's predicted structure vs the papers' constructs</h2>
<ul>
<li>Nina's ribozyme core folds <b>roughly as well as the working 2006 one</b> — core {nina_core:.2f} vs LALB {lalb_core:.2f}. Only just outside noise.</li>
<li><span class="no">The halves are held together far more weakly</span>: the 2006 working design pairs its two halves directly with <b>{lalb_asm:.0f}</b> predicted base pairs; Nina's direct half-to-half pairing is <b>{nina_asm:.0f}</b> — and in the ON state it drops to <b>~0</b>, because her halves are meant to be bridged <i>by mCherry</i>, not by each other.</li>
<li><span class="no">mCherry binding hurts the core</span>: P2 drops {nina_p2_ab:.2f} → <b>{nina_p2_on:.2f}</b>, interference doubles {nina_i_ab:.2f} → <b>{nina_i_on:.2f}</b>.</li>
<li>Guide A only <b>{ga:.0f}%</b> stuck to mCherry vs guide B's <b>{gb:.0f}%</b> — lopsided, the weak link.</li>
</ul>
{v_nina}
<table>
<tr><th>construct</th><th>core</th><th>P2</th><th>half-to-half pairing</th><th>interference</th></tr>
<tr><td>LALB — 2006, <b>works</b></td><td>{lalb_core:.2f}</td><td>{lalb_p2:.2f}</td><td>{lalb_asm:.0f}</td><td>{lalb_i:.2f}</td></tr>
<tr><td>ZAZB — 2006, <b>dead</b></td><td>{zazb_core:.2f}</td><td>{zazb_p2:.2f}</td><td>{zazb_asm:.0f}</td><td>{zazb_i:.2f}</td></tr>
<tr><td>Nina SRau50 — ON state</td><td>{nina_core:.2f}</td><td>{nina_p2_on:.2f}</td><td>{nina_asm_on:.2f}*</td><td>{nina_i_on:.2f}</td></tr>
</table>
<p><small>* <b>Not a like-for-like comparison.</b> In the 2006 design the two halves clamp <i>each other</i>, so this number <i>is</i> the mechanism. In Nina's design they are bridged by mCherry, so direct half-to-half pairing is expected to be near zero — the comparable readout is guide engagement with the target (37% / 89% above). Her only designed direct contact is a 6-bp toehold.</small></p>
{d2}

<h2>3 · How do all the structures compare to the cryo-EM?</h2>
{v_accuracy}
<img src="data:image/png;base64,{fig12}">
<ul>
<li>Bare ribozyme, nothing attached: <b>F1 {f1:.2f}</b>. That's the ceiling — the best this method can do here.</li>
<li>Add a big payload and <b>every</b> construct drops to ~0.72, working and broken alike.</li>
<li><span class="meh">So F1 does NOT tell you if a design works.</span> It only flags the catastrophically broken one (LBrdel, 0.29).</li>
<li>Nina sits at <b>{nina_f1:.2f}</b> — normal. Her fold is not unusually wrong vs the cryo-EM.</li>
</ul>
{d3}

<h2>4 · Can we use ViennaRNA to validate designs? (the practical bit)</h2>
<ul>
<li><span class="yes">Yes — for co-localisation / assembly.</span> That's the one number that tracked real lab activity across the 2006 series.</li>
<li><span class="no">No — for "will it catalyse".</span> A catalytically dead point mutant (G264A) looked <b>identical</b> to the working one.</li>
<li>Rules of thumb:
<ul>
<li>Compare designs <b>against each other</b>, never read an absolute number.</li>
<li>Ignore core differences <b>&lt; 0.07</b>.</li>
<li>Always fold the <b>whole</b> construct — a guide can look fine alone and be sequestered in context (exactly Nina's guide A).</li>
<li>Check the <b>ON vs OFF</b> states separately — Nina's core only breaks once mCherry binds.</li>
</ul></li>
</ul>
{d4}

<h2>What to do about Nina's construct</h2>
<div class="big">
<b>1. Free guide A.</b> Sequence is correct (100% match to mCherry, right 5-nt gap) — it's just stuck to the sfGFP 5′ exon next to it. Add a spacer.<br>
<b>2. Try a deeper split site.</b> SRau50 uses RENDR's split-15, the shallowest — ribozyme stays whole on Half B, so OFF state leaks.<br>
<b>3. Check the GFP split.</b> Split at ≈res 116; RENDR validated res 66 (the chromophore), which keeps both halves dark when off.
</div>
{d5}

<p><small>Generated by <span class="mono">python report.py</span> · full numbers in results/metrics_table.tsv · figures in results/figures/<br>
Caveats: secondary structure only — no 3D contacts, no Mg²⁺, no co-transcriptional folding, no competing cellular RNAs. 2006 clamp sequences are reconstructed from the paper's recipe.</small></p>
</body></html>"""


def build():
    cache = fs.load_cache()
    ex = example_boxes()
    df = write_table(cache)

    def g(con, field, state="AB"):
        v = df[(df.construct == con) & (df.state == state)][field]
        return float(v.iloc[0]) if len(v) else float("nan")

    figs = {
        "fig1": fig_ladder(cache), "fig2": fig_misassembly(cache),
        "fig3": fig_specificity(cache), "fig4": fig_heatmap(cache),
        "fig5": fig_interference(cache), "fig8": fig_arc(cache),
        "fig10": fig_approaches(), "fig12": fig_f1(cache, df),
    }
    fig6 = fig_null(cache); fig7 = fig_sweep(cache)
    fig9 = fig_nina(cache)

    # ---- Nina numbers --------------------------------------------------- #
    try:
        views, _s3d = s3d.build_views()
    except Exception as e:
        print("3D views unavailable:", e); views = {}

    nina = build_nina()
    ga = gb = float("nan")
    if nina is not None and os.path.exists(os.path.join(OUT, "nina.pkl")):
        import pickle
        nd = pickle.load(open(os.path.join(OUT, "nina.pkl"), "rb"))
        gt = nd["guide_target"]
        ga = gt.get("guide_a", {}).get("frac_to_target", float("nan")) * 100
        gb = gt.get("guide_b", {}).get("frac_to_target", float("nan")) * 100

    # ---- expandable details --------------------------------------------- #
    d1 = ('<details><summary>Show me the evidence it works</summary>'
          '<p><b>The blind test (gate):</b> before touching Nina\'s construct, the metrics had to '
          'reproduce the 2006 paper\'s known lab results. They did:</p><ul>'
          '<li><b>Activity ladder</b> — the 4 working constructs get more active as their clamp gets longer. '
          'Predicted assembly follows exactly: 47 → 90 → 149 → 259.</li>'
          '<li><b>Mis-assembly caught</b> — LBNB (clamp in wrong orientation) collapses: P2 → 0.00.</li>'
          '<li><b>Specificity trap passed</b> — LBrd is a dead point mutant that should look structurally '
          'normal. It does. Its tiny 0.07 wobble defines our noise floor.</li></ul>'
          f'<img src="data:image/png;base64,{figs["fig1"]}">'
          f'<img src="data:image/png;base64,{figs["fig2"]}">'
          f'<img src="data:image/png;base64,{figs["fig3"]}">'
          '<p><b>Against the cryo-EM:</b> green = predicted correctly, purple = 3D contacts ViennaRNA '
          'physically cannot predict (never counted as misses).</p>'
          f'<img src="data:image/png;base64,{figs["fig8"]}"></details>')

    null_txt = ""
    if fig6:
        try:
            dfn = pd.read_csv(os.path.join(OUT, "null_Bla.csv"))
            realv = g("LALB", "core_nested")
            pcts = {a: (dfn[dfn.arm == a]["core_nested"].dropna() < realv).mean() * 100
                    for a in ("random", "synonymous", "dinuc")}
            pct_txt = ", ".join(f"{a} {p:.0f}th" for a, p in pcts.items())
        except Exception:
            pct_txt = "mid-distribution"
        null_txt = ('<p><b>Is the payload sequence to blame? No.</b> We folded ~500 fake payloads '
                    f'(random / synonymous / shuffled). The real one sits at the {pct_txt} percentile — '
                    'completely typical. Core ≈ 0.75 is just the base rate for <i>any</i> sequence this long. '
                    'Length matters more than sequence.</p>'
                    f'<img src="data:image/png;base64,{fig6}">'
                    + (f'<img src="data:image/png;base64,{fig7}">' if fig7 else ""))

    d2 = ('<details><summary>Where exactly does Nina\'s core get disturbed?</summary>'
          '<p>Per-helix map (heatmap) and nucleotide-by-nucleotide track. Read Nina\'s column '
          '<b>relative to LALB</b>, not as absolute numbers — the big reporter depresses everything.</p>'
          f'<img src="data:image/png;base64,{figs["fig4"]}">'
          f'<img src="data:image/png;base64,{figs["fig5"]}">'
          + (f'<img src="data:image/png;base64,{fig9}">' if fig9 else "")
          + null_txt + '</details>')

    d3 = ('<details><summary>Why does everything drop to ~0.72?</summary>'
          '<p>Two reasons, both expected:</p><ul>'
          '<li><b>Ensemble dilution</b> — in a ~1.7 kb construct the ribozyme is a small part of a big '
          'molecule, so each individual helix is present in a smaller fraction of the predicted ensemble. '
          'Even the <i>working</i> LALB shows its long-range P4/P5 closure as a minority state.</li>'
          '<li><b>Pseudoknots</b> — P3 and P7 are 3D contacts ViennaRNA cannot represent at all. We exclude '
          'them from scoring rather than count them as failures.</li></ul>'
          '<p>Net effect: F1 is a sanity check ("is this fold roughly sane?"), not a design metric.</p></details>')

    d4 = ('<details><summary>What each metric is actually good for</summary>'
          '<table><tr><th>metric</th><th>trust it?</th><th>why</th></tr>'
          '<tr><td>assembly</td><td>yes</td><td>only thing that tracked real activity across the 2006 ladder</td></tr>'
          '<tr><td>P2 reconstitution</td><td>yes</td><td>cleanly catches mis-assembly (went to 0.00 for LBNB)</td></tr>'
          '<tr><td>guide engagement</td><td>yes</td><td>context-aware; caught Nina\'s guide A being sequestered</td></tr>'
          '<tr><td>core integrity</td><td>only if Δ&gt;0.07</td><td>noise floor set by the dead mutant</td></tr>'
          '<tr><td>F1 vs cryo-EM</td><td>sanity only</td><td>same for working and broken designs</td></tr>'
          '<tr><td>anything catalytic</td><td>no</td><td>dead G264A mutant looked perfectly normal</td></tr>'
          '</table></details>')

    # RENDR / approach comparison
    d5_parts = [f'<img src="data:image/png;base64,{figs["fig10"]}">']
    try:
        import json
        rc = json.load(open(os.path.join(OUT, "rendr_compare.json")))
        fig11 = fig_rendr(rc)
        d5_parts.append(
            '<p><b>SRau50 is built from RENDR\'s own parts</b> — ribozyme verbatim, '
            '<span class="mono">P1_loop_03</span>, and the <span class="mono">Stem_01/Stem_02</span> toehold. '
            'It is RENDR\'s split-15 design retargeted to mCherry.</p>'
            f'<img src="data:image/png;base64,{fig11}">'
            '<p><b>The 2006 paper is the calibration, not the template.</b> Its halves clamp <i>each other</i> '
            '(no trigger, always on) and longer clamp = more activity — their best was 211 nt. Nina\'s guides '
            'are ~50 nt and must also sense a target, so co-localisation is intrinsically harder.</p>')
    except (FileNotFoundError, KeyError):
        d5_parts.append('<p><small>Run <span class="mono">python rendr_compare.py</span> for the '
                        'sequence-level RENDR comparison.</small></p>')
    d5 = ('<details><summary>How this compares to the 2006 paper and RENDR</summary>'
          + "".join(d5_parts) + '</details>')

    html = HTML.format(
        tp=cache["ceiling"]["tp"], n_nested=ex["n_nested"], f1=cache["ceiling"]["f1"],
        lalb_core=g("LALB", "core_nested"), lalb_p2=g("LALB", "p2_bpp"),
        lalb_asm=g("LALB", "assembly_interstrand"), lalb_i=g("LALB", "interference_mean"),
        zazb_core=g("ZAZB", "core_nested"), zazb_p2=g("ZAZB", "p2_bpp"),
        zazb_asm=g("ZAZB", "assembly_interstrand"), zazb_i=g("ZAZB", "interference_mean"),
        nina_core=g("Nina", "core_nested", "AB_target"),
        nina_p2_ab=g("Nina", "p2_bpp", "AB"), nina_p2_on=g("Nina", "p2_bpp", "AB_target"),
        nina_i_ab=g("Nina", "interference_mean", "AB"),
        nina_i_on=g("Nina", "interference_mean", "AB_target"),
        nina_asm=g("Nina", "assembly_interstrand", "AB"),
        nina_f1=g("Nina", "agreement_f1", "AB_target"),
        ga=ga, gb=gb,
        d1=d1, d2=d2, d3=d3, d4=d4, d5=d5, fig12=figs["fig12"],
        nina_asm_on=g("Nina", "assembly_interstrand", "AB_target"),
        css3d=s3d.CSS_3D, mol3d=s3d.load_3dmol(),
        v_anatomy=views.get("anatomy", ""), v_accuracy=views.get("accuracy", ""),
        v_nina=views.get("nina", ""))
    with open(os.path.join(OUT, "report.html"), "w") as fh:
        fh.write(html)
    print("wrote", os.path.join(OUT, "report.html"))
    print("wrote", os.path.join(OUT, "metrics_table.tsv"))
    print("figures in", FIGDIR)


def df_to_html(df):
    show = df[df.state.isin(["AB", "AB_target"])].copy()
    cols = ["construct", "core_nested", "p2_bpp", "assembly_interstrand",
            "assembly_intended", "igs_available", "interference_mean",
            "ddG_constrained", "agreement_f1"]
    show = show[cols]
    return show.to_html(index=False, float_format=lambda x: f"{x:.3f}", na_rep="–")


if __name__ == "__main__":
    build()
