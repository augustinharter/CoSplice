#!/usr/bin/env python3
"""Generate SRau50_walkthrough.ipynb — a step-by-step notebook."""
import nbformat as nbf

nb = nbf.v4.new_notebook()
C = []
md = lambda t: C.append(nbf.v4.new_markdown_cell(t))
co = lambda t: C.append(nbf.v4.new_code_cell(t))

md("""# Split ribozyme RNA sensors — where SRau50 fits

**Read top to bottom. Four short steps.**

The question: Nina's sensor `SRau50` is meant to detect **mCherry mRNA** and light up
**sfGFP**. It doesn't work. Why?

There are three published papers in this lineage. They are easy to mix up, so Step 0
separates them before anything else.""")

md("""---
## Step 0 — The three papers, in plain words

| # | Paper | What it actually is |
|---|---|---|
| 1 | **Hasegawa & Rao 2006**, *FEBS Lett* 580:1592 | **Preliminary.** Not a sensor. Two ribozyme halves glued together by appended sequences that pair **each other**. Always on. Showed: *longer glue = more activity*. |
| 2 | **Hasegawa, Gowrishankar & Rao 2006**, *ChemBioChem* 7:925 | **The actual sensor.** Same lab, next step. The two halves no longer pair each other — each carries an **antisense arm that binds a target mRNA**. No target → no splicing. |
| 3 | **Gambill et al. 2023**, *Nat Commun* 14:543 (RENDR) | Modern rebuild of the same idea in *E. coli*, with sfGFP output and a thermodynamic design model. |

**SRau50 is a descendant of #2 and #3**, not #1.

The constructs named `ZAZB / SASB / MAMB / LALB` come from paper **#1** — the preliminary,
always-on one. They are useful as a *measuring stick* (we know their real lab activities),
but they are **not** the template for a sensor.""")

md("""---
## Step 1 — The design rules, side by side

The thing to notice: the geometry (gap between target sites, linker length) is **identical**
across the sensor papers and in SRau50. Only one parameter is different.""")

co("""import pandas as pd
pd.set_option("display.max_colwidth", None)

rules = pd.DataFrame([
    ["split site",          "L2 loop (43/44)", "L1 loop",            "15 / 26 / 153 / 252 / 327", "15 (shallowest)"],
    ["what brings halves together", "they pair EACH OTHER", "antisense arms bind TARGET mRNA",
                                                           "guides bind RNA input",      "guides bind mCherry"],
    ["trigger",             "none (always on)", "target mRNA",        "RNA input",                 "mCherry mRNA"],
    ["arm / guide length",  "42 / 101 / 211 nt", "60 / 110 / 200 nt", "20 - 331 nt",               "50 nt"],
    ["gap between the 2 target sites", "n/a",  "5 nt",               "5 nt",                      "5 nt"],
    ["linker / toehold",    "n/a",              "6 nt",               "6 nt stem",                 "6 nt stem"],
    ["reporter",            "beta-lactamase",   "beta-lactamase",     "sfGFP, split at Y66",       "sfGFP, split ~res 116"],
], columns=["parameter", "1. FEBS 2006 (preliminary)", "2. ChemBioChem 2006 (sensor)",
            "3. RENDR 2023", "SRau50 (Nina)"])
rules.style.hide(axis="index")""")

md("""**The 5-nt gap and the 6-nt linker in SRau50 are exactly right** — they match both sensor
papers independently. The outlier is the **arm length: 50 nt**.

Which matters, because paper #2 measured precisely that.""")

md("""---
## Step 2 — The one quantitative result that matters

ChemBioChem 2006 built the *same* sensor with three antisense arm lengths and measured
reporter activity in cells (Fig. 1C). This is a dose-response for arm length:""")

co("""import matplotlib.pyplot as plt
import numpy as np

# Hasegawa, Gowrishankar & Rao, ChemBioChem 2006, 7:925-928, Figure 1C.
# Bla activity (CC1 hydrolysis, nM/min/ug protein) with the DsRed target present.
# NOTE: the paper states 0.7 and 2.4 numerically (7- and 24-fold over no-target).
# It gives no number for the 60-nt pair - that value is read off the Fig. 1C bar
# and is at the no-target baseline, so treat it as "no measurable increase".
arm_nt   = [60,   110,  200]
activity = [0.10, 0.7,  2.4]
fold     = ["no increase", "7x", "24x"]

fig, ax = plt.subplots(figsize=(7.2, 3.8))
ax.plot(arm_nt, activity, "-o", color="#2b6cb0", lw=2, ms=9, zorder=3, label="ChemBioChem 2006 (measured)")
for x, y, f, off in zip(arm_nt, activity, fold, [(10, 12), (10, -30), (-6, 14)]):
    ax.annotate(f"{y} nM/min/ug\\n({f})", (x, y), textcoords="offset points",
                xytext=off, fontsize=9, color="#2b6cb0",
                ha="right" if x == 200 else "left")

# where SRau50 sits
ax.axvline(50, color="#c23b22", ls="--", lw=1.8, zorder=2)
ax.annotate("SRau50 = 50 nt arms", (50, 2.0), color="#c23b22", fontsize=10,
            weight="bold", ha="left", xytext=(56, 2.0), textcoords="data")
ax.axvspan(0, 60, color="#c23b22", alpha=0.07, zorder=1)

ax.set_xlabel("antisense arm length (nt per half)")
ax.set_ylabel("reporter activity\\n(nM/min/ug protein)")
ax.set_title("Longer arms = more signal. 60 nt was already too short to work.",
             fontsize=11, weight="bold", loc="left")
ax.set_xlim(0, 230); ax.set_ylim(-0.15, 2.9)
for s in ("top", "right"): ax.spines[s].set_visible(False)
ax.grid(axis="y", color="#e6e8eb"); ax.set_axisbelow(True)
ax.legend(frameon=False, fontsize=9, loc="upper left")
plt.tight_layout(); plt.show()""")

md("""**Read this carefully — it is the single most useful number in the whole project.**

- **60 nt arms → essentially no signal.** The authors' own weakest construct.
- 110 nt → 7-fold.
- 200 nt → 24-fold.

**SRau50 uses 50 nt arms — shorter than the length that already failed in this exact system.**

Paper #1 says the same thing in its own units (42 nt weak → 211 nt best, 46-fold), and RENDR's
thermodynamic model says it a third way (activation scales with how strong the guide-target
duplex is). Three independent sources, one conclusion.""")

md("""---
## Step 3 — Check SRau50's actual geometry from its sequence

Not taking anything on trust — this reads the real FASTA files and measures them.""")

co("""import sys, glob, re
sys.path.insert(0, ".")
from constructs import build_nina

def revcomp(s):
    c = {"A":"U","U":"A","G":"C","C":"G","T":"A","N":"N"}
    return "".join(c[b] for b in reversed(s.upper().replace("T","U")))

def best_site(guide, target):
    rc, t = revcomp(guide), target.upper().replace("T","U")
    best = (-1, 0.0)
    for i in range(len(t) - len(rc) + 1):
        ident = sum(a == b for a, b in zip(rc, t[i:i+len(rc)])) / len(rc)
        if ident > best[1]:
            best = (i, ident)
    return best

n = build_nina()
gA = next(s.seq for s in n.half_a if s.role == "guide")
gB = next(s.seq for s in n.half_b if s.role == "guide")
STEM = 6                                  # Stem_01 / Stem_02 toehold
gA_t, gB_t = gA[STEM:], gB[:-STEM]        # strip the toehold -> targeting region

(pA, idA), (pB, idB) = best_site(gA_t, n.target), best_site(gB_t, n.target)
gap = pB - (pA + len(gA_t))

print(f"guide A: {len(gA_t)} nt targeting region, binds mCherry {pA}-{pA+len(gA_t)}, "
      f"{idA*100:.0f}% complementary")
print(f"guide B: {len(gB_t)} nt targeting region, binds mCherry {pB}-{pB+len(gB_t)}, "
      f"{idB*100:.0f}% complementary")
print(f"gap between the two target sites: {gap} nt")
print(f"toehold linker: {STEM} nt")""")

md("""So, measured from the actual sequence:

| parameter | SRau50 | what the sensor papers use | verdict |
|---|---|---|---|
| complementarity to target | 100% | exact antisense | correct |
| gap between target sites | 5 nt | 5 nt (both papers) | correct |
| toehold linker | 6 nt | 6 nt (both papers) | correct |
| **arm length** | **50 nt** | **110-200 nt** | **too short** |

Everything about the design is right **except the one parameter that was actually measured
to control signal.**""")

md("""---
## Step 4 — What this means

**The most likely reason SRau50 gives no signal: the antisense arms are too short to hold
the two halves onto mCherry.**

This is not a guess from folding software — it is the measured dose-response of the same
architecture, from the lab that built it. 60 nt gave nothing; SRau50 has 50.

**The experiment to run:** rebuild with **longer arms**, keeping the 5-nt gap and 6-nt
toehold exactly as they are.

- 110 nt per arm -> expect signal (7-fold in the original)
- 200 nt per arm -> expect strong signal (24-fold)

**Secondary things to check, only if lengthening doesn't fix it:**

1. **Guide A is sequestered.** In the folded full-length construct, guide A pairs the target
   far less than guide B (37% vs 89%) because it folds back against the sfGFP 5' exon it is
   attached to. A short spacer between exon and guide would free it. (Lengthening the arm may
   fix this on its own.)
2. **sfGFP split position.** SRau50 splits at ~residue 116; RENDR validated residue 66, the
   chromophore, which keeps both halves dark until splicing. A later split can raise background.
3. **Split site depth.** SRau50 uses RENDR's shallowest ribozyme split (15), where the
   catalytic core stays essentially intact on one half — a leakier OFF state than a deeper split.

---

### Caveats, stated plainly

- The arm-length dose-response is from a **different target** (DsRed / p53DN) and a different
  reporter (beta-lactamase) in COS-7 cells. The trend is the transferable part, not the exact numbers.
- The 37%/89% guide figure is a secondary-structure prediction (ViennaRNA), not a measurement.
- Nothing here tests catalysis. Folding software cannot see whether the ribozyme actually
  splices — a catalytically dead point mutant looks normal to it.""")

md("""---
### Sources

1. Hasegawa S. & Rao J. (2006) *Modulating the splicing activity of Tetrahymena ribozyme via
   RNA self-assembly.* **FEBS Lett** 580:1592-1596. doi:10.1016/j.febslet.2006.01.090
2. Hasegawa S., Gowrishankar G. & Rao J. (2006) *Detection of mRNA in mammalian cells with a
   split ribozyme reporter.* **ChemBioChem** 7:925-928. doi:10.1002/cbic.200600061
3. Gambill L., Staubus A., Mo K.W., Ameruoso A. & Chappell J. (2023) *A split ribozyme that
   links detection of a native RNA to orthogonal protein outputs.* **Nat Commun** 14:543.
   doi:10.1038/s41467-023-36073-3""")

nb["cells"] = C
nb["metadata"] = {"kernelspec": {"display_name": "Python 3", "language": "python",
                                 "name": "python3"},
                  "language_info": {"name": "python"}}
nbf.write(nb, "SRau50_walkthrough.ipynb")
print("wrote SRau50_walkthrough.ipynb")
