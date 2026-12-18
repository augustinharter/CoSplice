#!/usr/bin/env python3
"""Build results/walkthrough.html — the whole SRau50 story as one HTML page.

Pure HTML: no notebook, no kernel, no server.  Opens in any browser.

Sections
  0  the three papers, separated
  1  the design rules side by side
  2  the exact sequences, colour-coded part by part
  3  the one quantitative result: arm length
  4  RENDR's thermodynamic model, term by term, run on SRau50
  5  ViennaRNA folding of the three sensing constructs
  6  SRau50's geometry, measured from its own sequence
  7  what to build, and what none of this can tell you

NOTE: this file embeds Nina's unpublished sequences, so it is written into
results/ which is gitignored.  Do not commit it.
"""
from __future__ import annotations

import base64
import html
import io
import json
import os
import pickle

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

# --------------------------------------------------------------------------- #
# Palette — dataviz reference instance (validated; see note in the page footer)
# --------------------------------------------------------------------------- #
INK, INK2 = "#191919", "#666666"
GRID, AXIS, SURF = "#e7e7e7", "#c2c2c2", "#ffffff"
S = ["#257de0", "#f47230", "#00b894", "#f2a600", "#ee7fac", "#008a17",
     "#6a4ce2", "#ec4647"]
GOOD, WARN, CRIT = "#0aac23", "#fbb315", "#dc3c3d"

# role -> (label, accent, tint)
ROLE = {
    "reporter5": ("reporter 5′ exon", S[0], "#dbeafe"),
    "guide":     ("antisense arm / guide", S[1], "#ffe3d1"),
    "linker":    ("6-nt linker / toehold", S[2], "#cdf5ec"),
    "igs":       ("IGS (P1 loop)", S[3], "#fdefc9"),
    "rz5":       ("ribozyme", S[4], "#fce0ea"),
    "rz3":       ("ribozyme", S[4], "#fce0ea"),
    "rz3_del":   ("ribozyme (deleted)", S[4], "#fce0ea"),
    "reporter3": ("reporter 3′ exon", S[5], "#d4eed8"),
    "clamp":     ("clamp (pairs the other half)", S[6], "#e4def9"),
    "siteA":     ("arm-A footprint on target", S[1], "#ffe3d1"),
    "siteB":     ("arm-B footprint on target", S[2], "#cdf5ec"),
    "gap":       ("5-nt gap", INK, "#dfe3e8"),
    "tgt":       ("target RNA, outside the footprints", INK2, "#f2f4f7"),
    "other":     ("other", INK2, "#f2f4f7"),
}

E = html.escape


def fig_to_img(fig, alt="", dpi=160):
    buf = io.BytesIO()
    fig.savefig(buf, format="png", dpi=dpi, bbox_inches="tight",
                facecolor=SURF)
    plt.close(fig)
    b64 = base64.b64encode(buf.getvalue()).decode()
    return f'<img alt="{E(alt)}" src="data:image/png;base64,{b64}">'


def style_ax(ax, ygrid=True):
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)
    for s in ("left", "bottom"):
        ax.spines[s].set_color(AXIS)
    ax.tick_params(colors=INK2, labelsize=9)
    ax.xaxis.label.set_color(INK2); ax.yaxis.label.set_color(INK2)
    if ygrid:
        ax.grid(axis="y", color=GRID, lw=0.8)
    ax.set_axisbelow(True)


# --------------------------------------------------------------------------- #
# Sequence rendering
# --------------------------------------------------------------------------- #
def seq_block(segments, width=60, start=1, note=""):
    """segments: list of (role, seq).  Returns HTML: ruler + colour-coded seq."""
    # flatten to a per-nt role list
    roles, seq = [], []
    for role, s in segments:
        roles += [role] * len(s)
        seq += list(s)
    out = [f'<div class="seqwrap">']
    if note:
        out.append(f'<div class="seqnote">{note}</div>')
    out.append('<pre class="seq">')
    n = len(seq)
    for ln in range(0, n, width):
        chunk_r = roles[ln:ln + width]
        chunk_s = seq[ln:ln + width]
        out.append(f'<span class="ln">{start+ln:>6}</span> ')
        k = 0
        while k < len(chunk_s):
            r = chunk_r[k]
            j = k
            while j < len(chunk_s) and chunk_r[j] == r:
                j += 1
            txt = "".join(chunk_s[k:j])
            lab = ROLE.get(r, (r, INK2, "#eee"))[0]
            out.append(f'<span class="r r-{r}" title="{E(lab)} · nt '
                       f'{start+ln+k}–{start+ln+j-1}">{txt}</span>')
            k = j
        out.append("\n")
    out.append("</pre></div>")
    return "".join(out)


def legend(roles):
    items, seen = [], set()
    for r in roles:
        if ROLE[r][0] in seen:
            continue
        seen.add(ROLE[r][0])
        lab, acc, tint = ROLE[r]
        items.append(f'<span class="lg"><i style="background:{tint};'
                     f'border-color:{acc}"></i>{E(lab)}</span>')
    return '<div class="legend">' + "".join(items) + "</div>"


def track(segments, total=None, height=26):
    """Proportional architecture bar: list of (role, length)."""
    total = total or sum(l for _, l in segments)
    cells = []
    for role, L in segments:
        lab, acc, tint = ROLE.get(role, (role, INK2, "#eee"))
        pct = 100 * L / total
        show = f"{L}" if pct > 6 else ""
        cells.append(
            f'<div class="tc" style="width:{pct:.3f}%;background:{tint};'
            f'box-shadow:inset 0 -3px 0 {acc}" title="{E(lab)} · {L} nt">'
            f'<span>{show}</span></div>')
    return f'<div class="trk" style="height:{height}px">' + "".join(cells) + "</div>"


def seg_table(name, segs_a, segs_b, tgt_len, sites):
    """The table view that backs the colour coding (accessibility relief)."""
    rows = []
    for half, segs in (("Half A", segs_a), ("Half B", segs_b)):
        pos = 1
        for role, L in segs:
            lab = ROLE.get(role, (role, "", ""))[0]
            rows.append(f"<tr><td>{half}</td><td>{E(lab)}</td>"
                        f"<td class='num'>{L}</td>"
                        f"<td class='num'>{pos}–{pos+L-1}</td></tr>")
            pos += L
    if sites:
        (a0, a1), (b0, b1) = sites
        rows.append(f"<tr><td>Target</td><td>arm-A footprint</td>"
                    f"<td class='num'>{a1-a0}</td><td class='num'>{a0+1}–{a1}</td></tr>")
        rows.append(f"<tr><td>Target</td><td>gap</td>"
                    f"<td class='num'>{b0-a1}</td><td class='num'>{a1+1}–{b0}</td></tr>")
        rows.append(f"<tr><td>Target</td><td>arm-B footprint</td>"
                    f"<td class='num'>{b1-b0}</td><td class='num'>{b0+1}–{b1}</td></tr>")
    return ("<details class='tv'><summary>table view — every part, length and "
            f"position in {E(name)}</summary><table class='t'><thead><tr>"
            "<th>strand</th><th>part</th><th>nt</th><th>position</th></tr></thead>"
            "<tbody>" + "".join(rows) + "</tbody></table></details>")


# --------------------------------------------------------------------------- #
# Page chrome
# --------------------------------------------------------------------------- #
CSS = """
*{box-sizing:border-box}
body{margin:0;background:#f9f9f9;color:#191919;
     font:16px/1.6 system-ui,-apple-system,"Segoe UI",sans-serif}
.page{max-width:1080px;margin:0 auto;padding:40px 24px 120px}
h1{font-size:30px;line-height:1.25;margin:0 0 8px;letter-spacing:-.01em}
h2{font-size:22px;margin:0 0 6px;letter-spacing:-.01em}
h3{font-size:16px;margin:26px 0 8px;letter-spacing:-.005em}
.sub{color:#666;margin:0 0 32px;font-size:15px}
section{background:#fff;border:1px solid rgba(11,11,11,.10);border-radius:12px;
        padding:26px 28px;margin:0 0 20px}
.step{display:inline-block;font-size:12px;font-weight:700;letter-spacing:.08em;
      text-transform:uppercase;color:#666;margin:0 0 10px}
.lead{font-size:16px;color:#191919;margin:0 0 18px}
ul{margin:10px 0 10px;padding-left:20px}
li{margin:5px 0}
code{font:13px/1.5 ui-monospace,SFMono-Regular,Menlo,monospace;
     background:#f2f4f7;padding:1px 5px;border-radius:4px}
table.t{border-collapse:collapse;width:100%;font-size:14px;margin:10px 0 4px}
table.t th{text-align:left;font-weight:600;color:#666;font-size:12px;
           text-transform:uppercase;letter-spacing:.05em;
           border-bottom:1px solid #c2c2c2;padding:8px 10px;vertical-align:bottom}
table.t td{border-bottom:1px solid #e7e7e7;padding:8px 10px;vertical-align:top}
table.t td.num,table.t th.num{text-align:right;font-variant-numeric:tabular-nums}
table.t tr.hi td{background:#fff6ed}
details{margin:10px 0}
summary{cursor:pointer;color:#1757ac;font-size:14px;font-weight:600;
        list-style:none;padding:6px 0}
summary::-webkit-details-marker{display:none}
summary:before{content:"▸ ";color:#666}
details[open]>summary:before{content:"▾ "}
details>*:not(summary){font-size:15px}
details.tv summary{font-weight:500;color:#666}
.big{font-size:40px;line-height:1;font-weight:700;color:#191919;letter-spacing:-.02em;margin-bottom:6px}
.note{border-left:3px solid #c2c2c2;padding:4px 0 4px 14px;color:#666;
      font-size:14px;margin:14px 0}
.key{border-left:3px solid #f47230;background:#fff8f3;padding:14px 16px;
     border-radius:0 8px 8px 0;margin:16px 0}
.key b{color:#191919}
.ok{color:#006c10;font-weight:600}
.bad{color:#dc3c3d;font-weight:600}
.badge{display:inline-block;font-size:11px;font-weight:700;letter-spacing:.04em;
       text-transform:uppercase;padding:3px 8px;border-radius:999px;
       vertical-align:middle;margin-left:8px}
.b-exact{background:#e3f6e6;color:#006c10}
.b-recon{background:#fdefc9;color:#7a5600}
figure{margin:18px 0 6px}
figure img{max-width:100%;display:block;border-radius:8px}
figcaption{color:#666;font-size:13px;margin-top:8px}
/* sequence */
.seqwrap{margin:10px 0 6px;border:1px solid #e7e7e7;border-radius:8px;
         background:#fff;overflow-x:auto}
.seqnote{font-size:12px;color:#666;padding:8px 12px 0;letter-spacing:.02em}
pre.seq{font:12.5px/1.65 ui-monospace,SFMono-Regular,Menlo,monospace;
        margin:0;padding:10px 12px 12px;white-space:pre}
pre.seq .ln{color:#9c9c9c;user-select:none}
pre.seq .r{border-radius:2px;padding:1px 0}
.legend{display:flex;flex-wrap:wrap;gap:6px 16px;margin:10px 0 2px;font-size:13px;
        color:#191919}
.lg{display:inline-flex;align-items:center;gap:6px}
.lg i{width:13px;height:13px;border-radius:3px;border:2px solid;display:inline-block}
.trk{display:flex;width:100%;border-radius:6px;overflow:hidden;margin:6px 0 2px;
     border:1px solid #e7e7e7;background:#fff}
.tc{display:flex;align-items:center;justify-content:center;overflow:hidden;
    font:11px/1 ui-monospace,Menlo,monospace;color:#444;min-width:2px}
.tc span{opacity:.75}
.trklab{display:flex;justify-content:space-between;font-size:12px;color:#666;
        margin-top:2px}
.cmp{display:grid;grid-template-columns:repeat(auto-fit,minmax(300px,1fr));gap:18px}
.card{border:1px solid #e7e7e7;border-radius:10px;padding:16px 18px;background:#fff}
.card h4{margin:0 0 4px;font-size:15px}
.card .m{font-size:13px;color:#666;margin:0 0 10px}
.eqn{background:#f6f8fb;border:1px solid #e1e8f2;border-radius:8px;
     padding:16px 18px;margin:14px 0;font:15px/1.9 ui-monospace,Menlo,monospace;
     overflow-x:auto}
.eqn .t1{color:#257de0;font-weight:700}
.eqn .t2{color:#f47230;font-weight:700}
.eqn .t3{color:#00b894;font-weight:700}
.eqn .t4{color:#6a4ce2;font-weight:700}
.hero{display:flex;gap:28px;flex-wrap:wrap;margin:14px 0 4px}
.hero div{min-width:120px}
.hero .v{font-size:28px;font-weight:700;letter-spacing:-.02em;line-height:1.1}
.hero .k{font-size:12px;color:#666;text-transform:uppercase;letter-spacing:.06em}
.foot{color:#9c9c9c;font-size:13px;margin-top:30px;line-height:1.7}
.foot a{color:#1757ac}
@media print{section{break-inside:avoid}}
"""


def role_css():
    out = []
    for r, (lab, acc, tint) in ROLE.items():
        out.append(f"pre.seq .r-{r}{{background:{tint};box-shadow:inset 0 -2px 0 {acc}}}")
    return "\n".join(out)


# --------------------------------------------------------------------------- #
# Section 0 — the three papers
# --------------------------------------------------------------------------- #
def sec_papers():
    rows = [
        ("1", "Hasegawa &amp; Rao 2006<br><span class='m'>FEBS Lett 580:1592</span>",
         "<b>Preliminary. Not a sensor.</b> Two ribozyme halves glued together by "
         "appended sequences that pair <b>each other</b>. Always on, no trigger. "
         "Result that carries forward: <b>longer glue → more activity</b> "
         "(42 nt weak → 211 nt best, 46-fold).",
         "ZAZB, SASB, MAMB, LALB, LBrd"),
        ("2", "Hasegawa, Gowrishankar &amp; Rao 2006<br><span class='m'>ChemBioChem 7:925</span>",
         "<b>The actual mRNA sensor.</b> Same lab, next step. The halves no longer "
         "pair each other — each carries an <b>antisense arm that binds a target "
         "mRNA</b>. No target → no splicing. Measured the arm-length dose-response.",
         "TRzL / TRzR (60, 110, 200 nt arms)"),
        ("3", "Gambill et al. 2023 — RENDR<br><span class='m'>Nat Commun 14:543</span>",
         "<b>Modern rebuild</b> of the same idea in <i>E. coli</i>: sfGFP output, "
         "a parts library, and a <b>thermodynamic design model</b> that predicts "
         "activation from free energies (R²≈0.88).",
         "pJEC7xx split-15/26/153/252/327"),
    ]
    tr = "".join(
        f"<tr><td class='num'>{a}</td><td>{b}</td><td>{c}</td>"
        f"<td><code>{d}</code></td></tr>" for a, b, c, d in rows)
    return f"""
<section id="papers">
<div class="step">Step 0</div>
<h2>Three papers, and they are easy to mix up</h2>
<p class="lead">Everything downstream depends on keeping these apart, so this
comes first.</p>
<table class="t"><thead><tr><th class="num">#</th><th>paper</th>
<th>what it actually is</th><th>constructs</th></tr></thead><tbody>{tr}</tbody></table>
<div class="key"><b>SRau50 is a descendant of #2 and #3, not #1.</b><br>
The constructs called <code>ZAZB / SASB / MAMB / LALB</code> come from paper #1 —
the preliminary, always-on one. They are useful as a <b>measuring stick</b> (we know
their real lab activities, so we can check whether the folding software's numbers
track reality), but they are <b>not</b> the template for a sensor.</div>
</section>"""


# --------------------------------------------------------------------------- #
# Section 1 — design rules
# --------------------------------------------------------------------------- #
def sec_rules():
    rows = [
        ("split site", "L2 loop (43/44)", "a ribozyme loop¹",
         "15 / 26 / 153 / 252 / 327", "15 — the shallowest"),
        ("what brings the halves together", "they pair <b>each other</b>",
         "antisense arms bind <b>target mRNA</b>", "guides bind the RNA input",
         "guides bind mCherry"),
        ("trigger", "none (always on)", "target mRNA", "RNA input", "mCherry mRNA"),
        ("arm / guide length", "42 / 101 / <b>211</b> nt",
         "60 / 110 / <b>200</b> nt", "20 – 331 nt²", "<b class='bad'>50 nt</b>"),
        ("gap between the two target sites", "n/a", "5 nt", "5 nt",
         "<b class='ok'>5 nt</b>"),
        ("linker / toehold", "n/a", "6 nt", "6-nt stem", "<b class='ok'>6-nt stem</b>"),
        ("reporter", "β-lactamase", "β-lactamase", "sfGFP, split at Y66",
         "sfGFP, split ≈ res 113"),
        ("host", "COS-7 (mammalian)", "COS-7 (mammalian)", "<i>E. coli</i>",
         "mammalian"),
    ]
    tr = ""
    for r in rows:
        hi = " class='hi'" if r[0].startswith("arm") else ""
        tr += f"<tr{hi}><td><b>{r[0]}</b></td>" + "".join(
            f"<td>{c}</td>" for c in r[1:]) + "</tr>"
    return f"""
<section id="rules">
<div class="step">Step 1</div>
<h2>The design rules, side by side</h2>
<p class="lead">The geometry is <b>identical</b> across the two sensor papers and in
SRau50. One parameter is the outlier.</p>
<table class="t"><thead><tr><th>parameter</th>
<th>1 · FEBS 2006<br><span class="m">preliminary</span></th>
<th>2 · ChemBioChem 2006<br><span class="m">the sensor</span></th>
<th>3 · RENDR 2023</th>
<th>SRau50 <span class="m">(Nina)</span></th></tr></thead><tbody>{tr}</tbody></table>
<div class="key"><b>The 5-nt gap and the 6-nt toehold in SRau50 are exactly right</b>
— they match both sensor papers independently. The outlier is the
<b>arm length: 50 nt</b>. Which matters, because paper #2 measured precisely that
(Step 3).</div>
<p class="note">¹ The ChemBioChem text names the loop it splits; the exact nucleotide is
not transcribed in this project, so the reconstruction below splits at the same
P2 loop (43/44) the preliminary paper used. This is a stated modelling choice, not
a reading of the paper.<br>
² RENDR's guide library does reach below 50 nt — but in <i>E. coli</i>, with the input
co-transcribed from a plasmid at high copy. Their own model (Step 4) says what matters
is the <i>free energy</i> of the guide–input duplex, and a short guide buys that only
when the input is abundant and unstructured.</p>
</section>"""


# --------------------------------------------------------------------------- #
# Section 2 — the exact sequences, part by part
# --------------------------------------------------------------------------- #
PARTS_NOTE = """Everything in this table is transcribed verbatim from the source
named in its row. Nothing here is inferred."""


def parts_table():
    from rendr_compare import RENDR, rna
    from constructs import BLA, BLA_SPLICE, IGS_RZ156, INTRON, icanon
    bla = rna(BLA)
    rows = [
        ("Ribozyme", rna(RENDR["Ribozyme"]), "RENDR Suppl. Table 1",
         "the whole catalytic ribozyme. <b>Identical to <i>Tetrahymena</i> intron "
         "28–414</b> — verified base by base here, 0 mismatches."),
        ("P1_loop_03", rna(RENDR["P1_loop_03"]), "RENDR Suppl. Table 1",
         "the P1 loop / internal guide that grabs the 5′ exon and positions the "
         "splice site. <b>SRau50 uses this one.</b>"),
        ("P1_loop_WT", rna(RENDR["P1_loop_WT"]), "RENDR Suppl. Table 1",
         "the wild-type P1 loop, for comparison."),
        ("Stem_01", rna(RENDR["Stem_01"]), "RENDR Suppl. Table 1",
         "6-nt toehold on the 5′ half. <b>SRau50's guide A starts with this.</b>"),
        ("Stem_02", rna(RENDR["Stem_02"]), "RENDR Suppl. Table 1",
         "its reverse complement, on the 3′ half. <b>SRau50's guide B ends with "
         "this.</b> The two form a 6-bp clamp at the junction."),
        ("IGS_01", rna(RENDR["IGS_01"]), "RENDR Suppl. Table 1", "an alternative IGS."),
        ("Guide_05", rna(RENDR["Guide_05"]), "RENDR Suppl. Table 5",
         "one of RENDR's short (20-nt) guides, used below to rebuild their split-15 design."),
        ("Guide_06", rna(RENDR["Guide_06"]), "RENDR Suppl. Table 5", "its partner guide."),
        ("IGS (Rz156)", rna(IGS_RZ156), "Hasegawa &amp; Rao 2006",
         "the re-engineered guide that makes the ribozyme splice into β-lactamase "
         "instead of its natural exon."),
        ("bla splice junction", bla[BLA_SPLICE-6:BLA_SPLICE], "TEM-1 <i>bla</i> CDS, nt 151–156",
         "the last 6 nt of the β-lactamase 5′ exon. The final <b>U</b> is the splice "
         "site; it pairs the G of the IGS as a G·U wobble."),
        ("intron 5′ end", icanon(2, 11), "GenBank V01416",
         "the first 10 nt of the canonical 414-nt intron — the coordinate frame "
         "everything in this project is expressed in."),
    ]
    tr = ""
    for name, seq, src, what in rows:
        disp = seq if len(seq) <= 64 else (seq[:30] + " … " + seq[-30:])
        tr += (f"<tr><td><b>{E(name)}</b></td>"
               f"<td><code>{disp}</code></td>"
               f"<td class='num'>{len(seq)}</td><td>{src}</td><td>{what}</td></tr>")
    return (f"<p class='note'>{PARTS_NOTE}</p>"
            "<table class='t'><thead><tr><th>part</th><th>sequence (5′→3′, RNA)</th>"
            "<th class='num'>nt</th><th>source</th><th>what it does</th>"
            "</tr></thead><tbody>" + tr + "</tbody></table>")


def construct_panel(c, cache_entry, show_target=True, full=True, badge="recon",
                    blurb=""):
    """Architecture track + colour-coded sequence + legend + table view."""
    segs_a = [(s.role, s.seq) for s in c.half_a]
    segs_b = [(s.role, s.seq) for s in c.half_b]
    la = [(r, len(s)) for r, s in segs_a]
    lb = [(r, len(s)) for r, s in segs_b]
    roles = []
    for r, _ in la + lb:
        if r not in roles:
            roles.append(r)
    bl = ("<span class='badge b-exact'>exact</span>" if badge == "exact"
          else "<span class='badge b-recon'>reconstructed</span>")
    out = [f"<h3>{E(c.name)}{bl}</h3>"]
    if blurb:
        out.append(f"<p class='m' style='color:#666;font-size:14px;margin:0 0 10px'>{blurb}</p>")
    total = max(sum(l for _, l in la), sum(l for _, l in lb))
    out.append("<div class='trklab'><span><b>Half A</b> — "
               f"{sum(l for _,l in la)} nt</span><span>5′ → 3′</span></div>")
    out.append(track(la, total=total))
    out.append("<div class='trklab'><span><b>Half B</b> — "
               f"{sum(l for _,l in lb)} nt</span><span>5′ → 3′</span></div>")
    out.append(track(lb, total=total))
    out.append(legend(roles))
    if full:
        out.append("<details><summary>show the full sequence of both halves, "
                   "colour-coded</summary>")
        out.append(seq_block(segs_a, note="HALF A, 5′→3′"))
        out.append(seq_block(segs_b, note="HALF B, 5′→3′"))
        out.append("</details>")
    if show_target and getattr(c, "sites", None):
        (a0, a1), (b0, b1) = c.sites
        t = c.target
        tsegs = [("tgt", t[:a0]), ("siteA", t[a0:a1]), ("gap", t[a1:b0]),
                 ("siteB", t[b0:b1]), ("tgt", t[b1:])]
        out.append("<details><summary>show the target RNA, with the two arm "
                   "footprints marked</summary>")
        out.append(legend(["siteA", "gap", "siteB", "tgt"]))
        out.append(seq_block([(r, s) for r, s in tsegs if s],
                             note=f"TARGET, 5′→3′ — {len(t)} nt"))
        out.append("</details>")
    out.append(seg_table(c.name, la, lb, len(c.target), getattr(c, "sites", None)))
    return "".join(out)


def sec_sequences(sensors):
    panels = []
    meta = {
        "CBC200": ("recon",
                   "Paper #2's sensor with 200-nt arms — the construct that gave "
                   "24-fold. Reconstructed: exact <i>Tetrahymena</i> intron, exact "
                   "TEM-1 <i>bla</i> CDS, exact DsRed2 CDS for the arms, exact Rz156 "
                   "IGS. Modelled: the split nucleotide and which DsRed2 window the "
                   "arms were aimed at."),
        "RENDR15": ("recon",
                    "Paper #3's split-15 toehold design. Every <b>part</b> is exact "
                    "(Suppl. Tables 1 &amp; 5); the <b>assembly</b> is modelled — sfGFP "
                    "exons cut after sfGFP nt 199 — the only place in the whole CDS "
                    "where the supplementary IGS makes a full 6-bp P1 with the "
                    "wobble on the cut, inside codon 67, the chromophore split "
                    "the paper describes — and the RNA input taken as the window "
                    "the supplementary guides are the reverse complement of."),
        "SRau50": ("exact",
                   "Nina's sensor, exactly as supplied. The only thing done to it here "
                   "is to name the parts: the 6-nt toehold has been split out of each "
                   "guide so it shows up as its own colour."),
    }
    for k in ("CBC200", "RENDR15", "SRau50"):
        if k in sensors:
            b, blurb = meta[k]
            panels.append(construct_panel(sensors[k], None, badge=b, blurb=blurb))
    return f"""
<section id="sequences">
<div class="step">Step 2</div>
<h2>The actual sequences, part by part</h2>
<p class="lead">Same architecture three times over. Read the two coloured bars under
each name: they are the two RNA halves drawn to scale, left to right, 5′ to 3′.
Open the fold-outs for the real nucleotides.</p>
<h3>The parts bench — short sequences, verbatim from the papers</h3>
{parts_table()}
<h3 style="margin-top:34px">The three sensing constructs</h3>
{''.join(panels)}
</section>"""


# --------------------------------------------------------------------------- #
# Section 3 — the arm-length dose-response
# --------------------------------------------------------------------------- #
def fig_dose():
    arm = [60, 110, 200]
    act = [0.10, 0.7, 2.4]
    lab = ["no increase", "7×", "24×"]
    fig, ax = plt.subplots(figsize=(7.6, 3.9))
    ax.axvspan(0, 60, color=CRIT, alpha=0.06, zorder=1, lw=0)
    ax.plot(arm, act, "-o", color=S[0], lw=2, ms=9, zorder=4,
            markeredgecolor=SURF, markeredgewidth=2)
    for x, y, f, off, ha in zip(arm, act, lab, [(8, 10), (10, -4), (-8, 8)],
                                ["left", "left", "right"]):
        ax.annotate(f"{y} nM/min/µg\n({f})", (x, y), textcoords="offset points",
                    xytext=off, fontsize=9.5, color=INK, ha=ha, va="center")
    ax.axvline(50, color=CRIT, ls="--", lw=1.8, zorder=3)
    ax.annotate("SRau50\n50-nt arms", (50, 2.45), color=CRIT, fontsize=10.5,
                weight="bold", ha="left", xytext=(58, 2.45), textcoords="data",
                va="top")
    ax.set_xlabel("antisense arm length (nt per half)")
    ax.set_ylabel("reporter activity\n(nM/min/µg protein)")
    ax.set_xlim(0, 235); ax.set_ylim(-0.15, 2.95)
    ax.set_xticks([0, 50, 60, 110, 200])
    style_ax(ax)
    return fig_to_img(fig, "Reporter activity rises with antisense arm length: "
                           "60 nt no increase, 110 nt 0.7, 200 nt 2.4 nM/min/ug. "
                           "SRau50 sits at 50 nt, below the shortest arm tested.")


def sec_dose():
    return f"""
<section id="dose">
<div class="step">Step 4</div>
<h2>The obvious hypothesis: the guides are too short</h2>
<p class="lead">SRau50's guides are 50 nt. Both sensor papers used far longer arms, and
ChemBioChem measured the effect directly (Fig. 1C). This was the leading explanation —
<b>and Step 5 is the test that kills it.</b> It is kept here because the reasoning is
sound and because knowing it was ruled out is worth as much as the ruling-in.</p>
<figure>{fig_dose()}
<figcaption>Hasegawa, Gowrishankar &amp; Rao, <i>ChemBioChem</i> 2006, 7:925–928, Fig. 1C.
β-lactamase activity with the DsRed target present. The paper states 0.7 and 2.4
numerically (7- and 24-fold over no-target). It gives <b>no number</b> for the 60-nt
pair — that point is read off the bar in Fig. 1C, which sits at the no-target baseline,
so it is plotted as "no measurable increase" rather than as a measured value.</figcaption></figure>
<div class="key"><b>60-nt arms → essentially no signal.</b> That was the authors' own
weakest construct. 110 nt → 7-fold. 200 nt → 24-fold. SRau50 uses 50 nt — shorter than
the length that already failed in that system. A clean, well-supported hypothesis.<br><br>
<b>It does not survive contact with Nina's own data.</b> She built the series from 50 to
300 nt and none of them fired. Step 5 folds exactly those constructs and shows why
there was nothing to gain. Read on before acting on this figure.</div>
<table class="t"><thead><tr><th>source</th><th>what it varied</th>
<th>what it found</th></tr></thead><tbody>
<tr><td>ChemBioChem 2006 <span class="m">(the sensor)</span></td>
<td>arm length 60 → 110 → 200 nt</td>
<td>none → 7× → 24×</td></tr>
<tr><td>FEBS 2006 <span class="m">(preliminary)</span></td>
<td>glue length 42 → 101 → 211 nt</td>
<td>weak → half → 46× (best)</td></tr>
<tr><td>RENDR 2023</td><td>guide sequence and length</td>
<td>activation tracks the <i>free energy</i> of the guide–input duplex (Step 4)</td></tr>
</tbody></table>
<p class="note">Three independent sources, one direction. Note the first two are the
same lab and the same reporter, so they are not fully independent of each other —
RENDR is the independent one, and it agrees.</p>
</section>"""


# --------------------------------------------------------------------------- #
# Section 4 — RENDR's thermodynamic model
# --------------------------------------------------------------------------- #
def svg_hairpin(color, w=150, h=58, label=""):
    return (f'<svg viewBox="0 0 {w} {h}" width="100%" height="{h}" '
            f'role="img" aria-label="{E(label)}">'
            f'<path d="M8 {h-14} H60 Q78 {h-14} 78 {h-30} Q78 {h-46} 60 {h-46} '
            f'H30 Q12 {h-46} 12 {h-30}" fill="none" stroke="{color}" '
            f'stroke-width="3" stroke-linecap="round"/>'
            f'<path d="M88 {h-14} H142" fill="none" stroke="{color}" '
            f'stroke-width="3" stroke-linecap="round" opacity=".35"/>'
            + "".join(f'<line x1="{30+i*10}" y1="{h-44}" x2="{30+i*10}" '
                      f'y2="{h-16}" stroke="{color}" stroke-width="1.6" '
                      f'opacity=".55"/>' for i in range(4))
            + "</svg>")


def svg_duplex(w=150, h=58, label=""):
    rungs = "".join(f'<line x1="{14+i*11}" y1="18" x2="{14+i*11}" y2="40" '
                    f'stroke="{INK2}" stroke-width="1.6" opacity=".5"/>'
                    for i in range(12))
    return (f'<svg viewBox="0 0 {w} {h}" width="100%" height="{h}" '
            f'role="img" aria-label="{E(label)}">'
            f'<path d="M10 18 H68" stroke="{S[1]}" stroke-width="3.4" '
            f'stroke-linecap="round" fill="none"/>'
            f'<path d="M80 18 H140" stroke="{S[2]}" stroke-width="3.4" '
            f'stroke-linecap="round" fill="none"/>'
            f'<path d="M8 40 H142" stroke="{INK2}" stroke-width="3.4" '
            f'stroke-linecap="round" fill="none"/>'
            f'{rungs}'
            f'<text x="74" y="14" font-size="9" fill="{INK2}" '
            f'text-anchor="middle">5 nt gap</text></svg>')


def fig_waterfall(model, keys=("CBC200", "RENDR15", "SRau50")):
    fig, axes = plt.subplots(1, len(keys), figsize=(11.2, 3.5), sharey=False)
    for ax, k in zip(np.atleast_1d(axes), keys):
        v = model["per_sensor"][k]
        steps = [("ΔG guide A", v["dG_guide1"]), ("ΔG guide B", v["dG_guide2"]),
                 ("ΔG target", v["dG_input"]), ("−ΔG duplex", -v["dG_ED"])]
        run, bottoms, heights, cols = 0.0, [], [], []
        for lab, d in steps:
            bottoms.append(min(run, run + d)); heights.append(abs(d))
            cols.append(S[0] if d > 0 else INK2)
            run += d
        xs = np.arange(len(steps) + 1)
        ax.bar(xs[:-1], heights, bottom=bottoms, color=cols, width=0.62, zorder=3)
        ax.bar(xs[-1], run, color=INK, width=0.62, zorder=3)
        for x, (lab, d) in enumerate(steps):
            ax.annotate(f"{d:+.0f}", (x, bottoms[x] + heights[x] + run * 0.03),
                        ha="center", va="bottom", fontsize=8.5, color=INK2)
        ax.annotate(f"{run:.0f}", (xs[-1], run * 1.03), ha="center", va="bottom",
                    fontsize=10, color=INK, weight="bold")
        ax.set_xticks(xs)
        ax.set_xticklabels([s[0] for s in steps] + ["index"], rotation=38,
                           ha="right", fontsize=8.5)
        ax.axhline(0, color=AXIS, lw=1)
        ax.set_title(f"{k}  ·  {v['arm']}-nt arms", fontsize=11, color=INK,
                     loc="left", pad=8)
        ax.set_ylim(min(0, min(bottoms)) * 1.15, run * 1.22)
        style_ax(ax)
        if k == keys[0]:
            ax.set_ylabel("kcal/mol")
    fig.suptitle("How RENDR's activity index is built: three penalties, one big gain",
                 fontsize=12, color=INK, x=0.005, ha="left", y=1.04, weight="bold")
    fig.tight_layout()
    return fig_to_img(fig, "Waterfall of the four free-energy terms for CBC200, "
                           "RENDR15 and SRau50.")


def fig_sweep(model):
    sw = model["sweep"]
    x = [v["arm"] for v in sw]
    idx = [v["index"] for v in sw]
    per = [v["index_per_nt"] for v in sw]
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(10.6, 3.5))
    ax1.plot(x, idx, "-o", color=S[0], lw=2, ms=6, markeredgecolor=SURF,
             markeredgewidth=1.6, zorder=3)
    for xi, off, ha in ((50, (11, -9), "left"), (110, (8, -4), "left"),
                        (200, (-3, 9), "right")):
        ax1.annotate(f"{dict(zip(x, idx))[xi]:.0f}", (xi, dict(zip(x, idx))[xi]),
                     textcoords="offset points", xytext=off, ha=ha, fontsize=9,
                     color=INK)
    ax1.axvline(50, color=CRIT, ls="--", lw=1.6)
    ax1.annotate("SRau50", (52, max(idx) * 0.92), color=CRIT, fontsize=10,
                 weight="bold")
    ax1.set_xlabel("arm length (nt per half)")
    ax1.set_ylabel("RENDR activity index\n(kcal/mol, higher = more active)")
    ax1.set_title("Longer arms, higher index", fontsize=11, loc="left", color=INK)
    style_ax(ax1)
    ax2.plot(x, per, "-o", color=S[1], lw=2, ms=6, markeredgecolor=SURF,
             markeredgewidth=1.6, zorder=3)
    ax2.axhline(float(np.mean(per)), color=AXIS, ls=":", lw=1.4)
    ax2.annotate(f"flat at ≈{np.mean(per):.2f}", (x[-1], np.mean(per)),
                 textcoords="offset points", xytext=(-6, 8), ha="right",
                 fontsize=9, color=INK2)
    ax2.set_xlabel("arm length (nt per half)")
    ax2.set_ylabel("index per nt of arm")
    ax2.set_ylim(0, max(per) * 1.45)
    ax2.set_title("…and nothing cancels the gain", fontsize=11, loc="left", color=INK)
    style_ax(ax2)
    fig.tight_layout()
    return fig_to_img(fig, "Left: activity index rises with arm length. Right: index "
                           "per nucleotide of arm is flat at about 1.7.")


def sec_model(model):
    v = model["per_sensor"]["SRau50"]
    sw = {s["arm"]: s for s in model["sweep"]}
    cards = [
        ("ΔG<sub>Guide</sub>", svg_hairpin(S[1], label="a guide folded on itself"),
         "Fold <b>one arm on its own</b>. If it ties itself into a hairpin, it is not "
         "available to bind the target. <b>Less negative is better.</b>"),
        ("ΔG<sub>RNAinput</sub>", svg_hairpin(INK2, label="the target folded on itself"),
         "Fold <b>the target window on its own</b>. A target locked inside its own "
         "structure cannot be reached. <b>Less negative is better.</b>"),
        ("ΔG<sub>ED</sub>", svg_duplex(label="both arms docked on the target"),
         "Fold <b>both arms and the target together</b> — the \"extended duplex\". "
         "This is the thing you are trying to build. <b>More negative is better.</b>"),
    ]
    cardhtml = "".join(
        f"<div class='card'><h4>{t}</h4>{svg}<p class='m' "
        f"style='margin:8px 0 0'>{d}</p></div>" for t, svg, d in cards)
    return f"""
<section id="model">
<div class="step">Step 4b</div>
<h2>RENDR's thermodynamic model — what it is, and what it says here</h2>
<p class="lead">RENDR did not just build sensors, they built a <b>predictor</b>. They
measured 80 designs and fitted output to four folding energies. It explains about
88% of the variance (R²≈0.88), which for a biological design rule is a lot.</p>

<div class="eqn">ln(FL/OD) &nbsp;~&nbsp; <span class="t2">ΔG<sub>Guide1</sub></span>
&nbsp;+&nbsp; <span class="t2">ΔG<sub>Guide2</sub></span>
&nbsp;+&nbsp; <span class="t3">ΔG<sub>RNAinput</sub></span>
&nbsp;−&nbsp; <span class="t1">ΔG<sub>ED</sub></span></div>

<p><b>FL/OD</b> is fluorescence per cell — the output. Each ΔG is a folding free energy
in kcal/mol: how much energy a piece of RNA releases by folding. More negative = folds
more tightly.</p>
<div class="cmp">{cardhtml}</div>
<p class="note">Why the minus sign: a strong duplex has a very negative ΔG<sub>ED</sub>,
so subtracting it <i>adds</i> to the index. The first three terms are penalties — energy
the RNA has already spent on folding by itself instead of saving it for the partnership.
In one sentence: <b>reward the duplex you want, punish the structures that compete
with it.</b></p>

<h3>Run on the three sensing constructs</h3>
<figure>{fig_waterfall(model)}
<figcaption>Each panel builds the index left to right: grey bars are the three
penalties (they subtract), the blue bar is the duplex gain, the black bar is the net
total. <b>Each panel has its own y-scale</b> — the three designs differ about tenfold in
magnitude, so a shared axis would flatten RENDR15 to nothing. Read the shape within a
panel and the totals across panels. Computed with ViennaRNA, not NUPACK — so compare
panels to each other, not to numbers printed in the paper.</figcaption></figure>

<div class="hero">
  <div><div class="k">SRau50 index</div><div class="v">{v['index']:.0f}</div></div>
  <div><div class="k">at 110-nt arms</div><div class="v">
    {sw[110]['index']:.0f}</div></div>
  <div><div class="k">at 200-nt arms</div><div class="v">
    {sw[200]['index']:.0f}</div></div>
  <div><div class="k">predicted gain</div><div class="v">
    {sw[200]['index']/v['index']:.1f}×</div>
    <div class="k" style="color:{CRIT};letter-spacing:0">not seen in the lab</div></div>
</div>

<h3>What the model says about arm length</h3>
<p>This is SRau50's own guides, extended along mCherry, <b>nothing else changed</b>:</p>
<figure>{fig_sweep(model)}
<figcaption>Left: the index climbs steadily — no plateau anywhere up to 200 nt.
Right: the same number divided by arm length is flat at ≈1.7, meaning the extra
grip you buy per nucleotide does not get eaten back by the guide folding on itself.</figcaption></figure>
<div class="key"><b>Honest reading of the right-hand panel.</b> The index <i>has</i> to grow
with length — ΔG<sub>ED</sub> is an extensive quantity, so a longer duplex is
automatically more negative. That alone would be circular. The informative part is
that <b>index-per-nucleotide is flat</b>: in SRau50's sequence context nothing cancels
the gain.</div>

<div class="key" style="border-left-color:{CRIT}"><b>And here the model is simply wrong,
which is worth recording.</b> It predicts a four-fold rise in activity index going from
50-nt to 200-nt guides. Nina built that range and saw no change: nothing fired at any
length. So RENDR's index — fitted on 80 designs in <i>E. coli</i>, R²≈0.88 there — does not
transfer to this construct. It is not a safe way to rank SRau50 variants.<br><br>
That matters beyond this project: it is the second quantitative tool on this page
(after the ChemBioChem dose-response) that points the wrong way here.</div>

<details><summary>the numbers behind both figures</summary>
<table class="t"><thead><tr><th class="num">arm nt</th>
<th class="num">ΔG guide A</th><th class="num">ΔG guide B</th>
<th class="num">ΔG target</th><th class="num">ΔG duplex (ED)</th>
<th class="num">index</th><th class="num">index / nt</th></tr></thead><tbody>
{''.join(f"<tr{' class=hi' if s['arm']==50 else ''}>"
         f"<td class='num'>{s['arm']}</td>"
         f"<td class='num'>{s['dG_guide1']:.1f}</td>"
         f"<td class='num'>{s['dG_guide2']:.1f}</td>"
         f"<td class='num'>{s['dG_input']:.1f}</td>"
         f"<td class='num'>{s['dG_ED']:.1f}</td>"
         f"<td class='num'>{s['index']:.1f}</td>"
         f"<td class='num'>{s['index_per_nt']:.2f}</td></tr>"
         for s in model['sweep'])}
</tbody></table>
<p class="note">All in kcal/mol. ViennaRNA Turner energies at 37 °C; RENDR used NUPACK
rna95 with 0.25 M Na⁺ / 0.02 M Mg²⁺, so absolute values are not comparable to the
paper's — the ranking is.</p></details>
</section>"""


# --------------------------------------------------------------------------- #
# Section 5 — ViennaRNA folding of the sensing constructs
# --------------------------------------------------------------------------- #
WORKS = {"CBC60": ("no", "no measurable increase in the paper"),
         "CBC110": ("yes", "7-fold"),
         "CBC200": ("yes", "24-fold"),
         "RENDR15": ("yes", "functional in E. coli"),
         "SRau50": ("no", "no signal in the lab"),
         "SRau50_110": ("?", "not built"),
         "SRau50_200": ("?", "not built")}

SENSORS_MAIN = ["CBC60", "CBC110", "CBC200", "RENDR15", "SRau50"]


def _row(d, k, st="AB_target"):
    return d[k]["rows"][st]


def ceiling_and_floor(path="results/ceiling.json"):
    """Core-integrity ceiling (bare ribozyme folded alone) and the shuffled-sequence
    floor, both computed with the same metric the sensors are scored with."""
    if os.path.exists(path):
        return json.load(open(path))
    import random
    import fold_and_score as fs
    from constructs import Construct, RZ_SPAN, Segment, icanon
    seq = icanon(*RZ_SPAN)
    c = Construct("bare", [Segment("rz3", seq, intron_from=RZ_SPAN[0])], [])
    f = fs.fold_state(c, "A_alone", [seq])
    ceiling = fs.metric_core_integrity(f)["_overall"]["nested_mean_bpp"]
    rng, vals = random.Random(0), []
    for _ in range(12):
        sh = list(seq); rng.shuffle(sh); sh = "".join(sh)
        cc = Construct("sh", [Segment("rz3", sh, intron_from=RZ_SPAN[0])], [])
        vals.append(fs.metric_core_integrity(
            fs.fold_state(cc, "A_alone", [sh]))["_overall"]["nested_mean_bpp"])
    out = {"ceiling": float(ceiling), "floor": float(np.mean(vals)),
           "floor_sd": float(np.std(vals)), "n_shuffles": len(vals)}
    json.dump(out, open(path, "w"), indent=2)
    return out


def fig_core(d, cf):
    ks = SENSORS_MAIN
    on = [_row(d, k)["core"] for k in ks]
    off = [_row(d, k, "AB")["core"] for k in ks]
    x = np.arange(len(ks))
    fig, ax = plt.subplots(figsize=(8.8, 4.0))
    b1 = ax.bar(x - 0.19, off, 0.36, color="#9dc8f7", label="OFF (no target)", zorder=3)
    b2 = ax.bar(x + 0.19, on, 0.36, color=S[0], label="ON (target bound)", zorder=3)
    for xi, (o, n) in enumerate(zip(off, on)):
        ax.annotate(f"{o:.2f}", (xi - 0.19, o), ha="center", va="bottom",
                    fontsize=8.5, color=INK2, xytext=(0, 2),
                    textcoords="offset points")
        ax.annotate(f"{n:.2f}", (xi + 0.19, n), ha="center", va="bottom",
                    fontsize=8.5, color=INK, xytext=(0, 2),
                    textcoords="offset points")
    lc = ax.axhline(cf["ceiling"], color=INK2, ls="--", lw=1.4,
                    label=f"ceiling {cf['ceiling']:.2f} — ribozyme alone")
    lf = ax.axhline(cf["floor"], color=AXIS, ls=":", lw=1.4,
                    label=f"floor {cf['floor']:.2f} — shuffled sequence")
    lab = []
    for k in ks:
        w = WORKS[k][0]
        mark = "✓ works" if w == "yes" else ("✗ no signal" if w == "no" else "?")
        lab.append(f"{k}\n{mark}")
    ax.set_xticks(x); ax.set_xticklabels(lab, fontsize=9.5)
    ax.set_ylabel("core integrity\n(mean pairing probability)")
    ax.set_ylim(0, 1.0)
    ax.legend(handles=[b1, b2, lc, lf], frameon=False, fontsize=8.8, ncol=4,
              loc="lower center", bbox_to_anchor=(0.5, 1.0))
    style_ax(ax)
    return fig_to_img(fig, "Core integrity for the five built sensors, OFF and ON. "
                           "All sit between 0.60 and 0.75, below the 0.83 ceiling and "
                           "far above the shuffled floor, regardless of whether the "
                           "construct works in the lab.")


def fig_helix_heat(d, hc=None):
    ks = SENSORS_MAIN
    hel = [h for h in _row(d, "SRau50")["helices"]
           if not np.isnan(_row(d, "SRau50")["helices"][h])]
    order = ["P2", "P2.1", "P4", "P7"] + [h for h in hel
                                          if h not in ("P2", "P2.1", "P4", "P7")]
    order = [h for h in order if h in hel]
    M = np.array([[_row(d, k)["helices"].get(h, np.nan) for h in order] for k in ks])
    labs = [f"{k}  {'OK' if WORKS[k][0] == 'yes' else 'x'}" for k in ks]
    if hc is not None:
        bare = {r["helix"]: r["bare"] for r in hc["rows"]}
        M = np.vstack([[bare.get(h, np.nan) for h in order], M])
        labs = ["bare ribozyme  —"] + labs
    fig, ax = plt.subplots(figsize=(11.4, 3.3))
    im = ax.imshow(M, cmap="Blues", vmin=0, vmax=1, aspect="auto")
    ax.set_xticks(range(len(order)))
    ax.set_xticklabels(order, rotation=55, ha="right", fontsize=8)
    ax.set_yticks(range(len(labs)))
    ax.set_yticklabels([l.replace("OK", "✓").replace("  x", "  ✗") for l in labs],
                       fontsize=9.5)
    if hc is not None:
        ax.axhline(0.5, color=INK, lw=1.4)
    for i in range(M.shape[0]):
        for j in range(M.shape[1]):
            if not np.isnan(M[i, j]):
                ax.text(j, i, f"{M[i,j]:.2f}".lstrip("0"), ha="center", va="center",
                        fontsize=6.6,
                        color="#ffffff" if M[i, j] > 0.55 else INK2)
    ax.tick_params(colors=INK2, length=0)
    for s in ax.spines.values():
        s.set_visible(False)
    cb = fig.colorbar(im, ax=ax, fraction=0.016, pad=0.012)
    cb.set_label("pairing probability", color=INK2, fontsize=9)
    cb.ax.tick_params(colors=INK2, labelsize=8)
    cb.outline.set_visible(False)
    ax.set_title("Helix by helix, ON state — with the intron folded alone on top, as "
                 "the model's own ceiling", fontsize=11, color=INK, loc="left", pad=10)
    return fig_to_img(fig, "Heatmap of per-helix pairing probability for five sensors.")


def fig_bridge(d):
    cbc = [(60, "CBC60"), (110, "CBC110"), (200, "CBC200")]
    sra = [(50, "SRau50"), (110, "SRau50_110"), (200, "SRau50_200")]
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(10.6, 3.5))
    for series, col, name, dy in ((cbc, S[0], "ChemBioChem 2006", -13),
                                  (sra, S[1], "SRau50 + mCherry", 9)):
        x = [a for a, _ in series]
        y = [_row(d, k)["bridge_at"] + _row(d, k)["bridge_bt"] for _, k in series]
        ax1.plot(x, y, "-o", color=col, lw=2, ms=7, markeredgecolor=SURF,
                 markeredgewidth=1.6, label=name, zorder=3)
        for xi, yi in zip(x, y):
            ax1.annotate(f"{yi:.0f}", (xi, yi), textcoords="offset points",
                         xytext=(7, dy), fontsize=8.5, color=col)
    ax1.set_xlabel("arm length (nt per half)")
    ax1.set_ylabel("expected base pairs\nholding the halves onto the target")
    ax1.set_title("The one thing that moves", fontsize=11, loc="left", color=INK,
                  pad=30)
    ax1.legend(frameon=False, fontsize=8.5, ncol=2, loc="lower center",
               bbox_to_anchor=(0.5, 1.01))
    style_ax(ax1)

    ks = SENSORS_MAIN
    ga = [_row(d, k).get("a", {}).get("frac_to_target", np.nan) for k in ks]
    gb = [_row(d, k).get("b", {}).get("frac_to_target", np.nan) for k in ks]
    x = np.arange(len(ks))
    ax2.bar(x - 0.19, ga, 0.36, color=S[0], label="arm on half A", zorder=3)
    ax2.bar(x + 0.19, gb, 0.36, color=S[1], label="arm on half B", zorder=3)
    ax2.set_xticks(x)
    ax2.set_xticklabels([k.replace("SRau50", "SRau50 ") for k in ks], rotation=28,
                        ha="right", fontsize=8.5)
    ax2.set_ylabel("fraction of the arm\npaired to the target")
    ax2.set_ylim(0, 1.08)
    ax2.set_title("One arm always loses — in the working designs too", fontsize=11,
                  loc="left", color=INK, pad=30)
    ax2.legend(frameon=False, fontsize=8.5, ncol=2, loc="lower center",
               bbox_to_anchor=(0.5, 1.01))
    style_ax(ax2)
    fig.tight_layout()
    return fig_to_img(fig, "Left: target-bridging base pairs rise with arm length. "
                           "Right: in every construct one arm is fully paired and the "
                           "other only partly, and which one flips between designs.")


def fig_exon_swap(swap):
    """Swap the reporter's 3' exon and the predicted ribozyme core comes back."""
    rows = swap["cases"]
    labs, vals, cols = [], [], []
    for r in rows:
        labs.append(r["label"].replace("Half B as built", "as built")
                    .replace("  with", " +").replace(" with", " +"))
        vals.append(r["overall"])
        cols.append(S[0] if r["kind"] == "same" else
                    (S[2] if r["kind"] == "swap" else INK2))
    fig, ax = plt.subplots(figsize=(10.4, 3.4))
    y = np.arange(len(labs))[::-1]
    ax.barh(y, vals, color=cols, height=0.62)
    for yi, v in zip(y, vals):
        ax.text(v + 0.012, yi, f"{v:.2f}", va="center", fontsize=9.5, color=INK)
    ax.axvline(swap.get("ceiling", 0.834), color=CRIT, lw=1.4, ls="--", zorder=4)
    ax.text(0.834, len(labs) - 0.2, " bare intron, 0.83", color=CRIT, fontsize=9,
            va="bottom")
    ax.set_yticks(y); ax.set_yticklabels(labs, fontsize=9)
    ax.set_xlim(0, 1.0); ax.set_xticks([0, 0.25, 0.5, 0.75, 1.0])
    ax.set_xlabel("ribozyme core integrity of Half B folded alone\n"
                  "(mean pairing probability over the cryo-EM core pairs)")
    style_ax(ax)
    ax.tick_params(axis="y", length=0)
    return fig_to_img(fig, "Replacing the sfGFP 3' exon with the 2006 design's bla exon "
                           "restores the predicted ribozyme core almost to the "
                           "bare-intron ceiling.")


def sec_helix(hc, swap):
    from collections import Counter
    rows = hc["rows"]
    cnt = Counter(r["verdict"] for r in rows)
    ks = hc["sensors"]
    split = [r for r in rows if r["verdict"] == "splits the designs, not the outcome"]
    never = [r["helix"] for r in rows if r["verdict"] == "model never forms it"]

    def cell(v):
        c = "ok" if v >= 0.5 else ("bad" if v < 0.15 else "warn")
        return f'<td class="num {c}">{v:.2f}</td>'

    trs = "".join(
        f'<tr><td class="mono">{E(r["helix"])}</td>'
        + cell(r["bare"])
        + "".join(cell(r["on"][k]) for k in ks)
        + "</tr>" for r in split)
    sw = "".join(
        f'<tr><td>{E(c["label"])}</td><td class="num">{c["overall"]:.3f}</td>'
        + "".join(f'<td class="num">{c["helices"][h]:.2f}</td>'
                  for h in ("P4", "H127_195", "H131_192", "P7"))
        + "</tr>" for c in swap["cases"])

    return f"""
<h3>The helices that differ between the designs — and whether that means anything</h3>
<p>Every helix named in the heatmap is <b>real</b>: the names come from the cryo-EM
structures of the <i>Tetrahymena</i> intron (7EZ0 / 7EZ2), so the question is never
whether the helix exists, only whether the model reproduces it. Two patterns in that
heatmap are worth taking seriously, because they are the two the eye lands on: some
helices form only in the 2006 design, and <span class="mono">P2.1</span> forms only in
RENDR and SRau50.</p>

<p>To read them you need the control the heatmap was missing: <b>the intron folded
entirely on its own</b>, nothing else in the tube. That is the best this model can do on
this molecule ({hc['bare_overall']:.2f} over the cryo-EM core pairs), so any helix absent
there is a limit of the model, not a fault of a design. It is now the top row.</p>

<div class="cmp" style="grid-template-columns:repeat(3,1fr)">
  <div class="card"><div class="big">{cnt['model never forms it']}</div>
  <p class="m">cryo-EM helices the model <b>never</b> builds, not even for the bare
  intron: <span class="mono">{E(', '.join(never))}</span>. Nothing can be concluded from
  these.</p></div>
  <div class="card"><div class="big">{cnt['forms in every design']}</div>
  <p class="m">helices that form in <b>every</b> design, working and broken alike. These
  cannot separate anything either.</p></div>
  <div class="card" style="border-color:{CRIT}">
  <div class="big" style="color:{CRIT}">0</div>
  <p class="m">helices that <b>track whether the sensor works</b>. Not one — out of
  {len(rows)} tested.</p></div>
</div>

<p>The remaining {cnt['splits the designs, not the outcome']} do differ between designs,
and they differ sharply. But look at which way they cut:</p>

<table class="t"><thead><tr><th>helix</th>
<th class="num">intron alone</th>{''.join(f'<th class="num">{E(k)}</th>' for k in ks)}
</tr></thead><tbody>{trs}</tbody></table>
<p class="m" style="margin-top:6px"><b>CBC110 / CBC200 and RENDR15 splice in the lab;
CBC60 and SRau50 do not.</b> Every row above splits 2006-design vs RENDR-design — it
never splits working vs broken. RENDR and SRau50 have nearly the same profile, and one
of them works.</p>

<div class="key"><b>The sharpest case is <span class="mono">P7</span>.</b> P7 is the
guanosine-binding site: no group I intron can splice without it. The model gives it
0.77 for the bare intron, 0.85 for the 2006 design — and <b>0.00 for RENDR</b>, which is
a published, working sensor. The same goes for <span class="mono">P4</span>, which the
bare intron forms at 0.87 and <i>every</i> sensor at 0.00. A model that abolishes the
catalytic core of a sensor that demonstrably splices is not a model you can use to
condemn a sensor that does not.</p></div>

<h3>So where do those differences come from? The reporter, not the ribozyme</h3>
<p>The split is already visible in <b>Half B folded on its own</b>, before the target or
the other half is anywhere near — so the cause is inside Half B. The three designs differ
there in the 3′ exon they carry: β-lactamase in 2006, sfGFP in RENDR and SRau50. Tracing
where the core bases go instead settles it: in the 2006 half they stay inside the
ribozyme; in RENDR and SRau50 a third to a half of them are paired to
<span class="mono">reporter3</span> — the sfGFP exon itself.</p>
<p>The swap confirms it. Put the 2006 design's exon on SRau50's Half B, change nothing
else, and the predicted core climbs from 0.66 to <b>0.82</b> — the bare-intron ceiling —
with P4 going 0.07 → 0.83 and P7 0.55 → 0.76.</p>

<figure>{fig_exon_swap(swap)}
<figcaption>Half B folded alone, with its 3′ exon swapped. Blue = as built;
green = the other design's exon; grey = no 3′ exon at all.</figcaption></figure>

<table class="t"><thead><tr><th>Half B, folded alone</th><th class="num">core</th>
<th class="num">P4</th><th class="num">H127_195</th><th class="num">H131_192</th>
<th class="num">P7</th></tr></thead><tbody>{sw}</tbody></table>

<div class="note"><b>Read this as a property of the model, not a verdict on sfGFP.</b>
RENDR carries the same sfGFP exon, scores the <i>worst</i> predicted core of the three
(0.62), and works in the lab. What the swap shows is that ViennaRNA's score for the
ribozyme core is dominated by whatever long exon is bolted to it — which is exactly why
that score cannot be used to rank sensors. The real intron is held together by tertiary
contacts this model cannot represent at all; that is also why the bare intron tops out at
{hc['bare_overall']:.2f} rather than 1.00.</div>
"""


def sec_p1_why(why):
    """Why RENDR15's P1 does not form: one knockout settles it."""
    p = why["parts"]
    R = {r["label"]: r for r in why["RENDR15"]}
    S_ = {r["label"]: r for r in why["SRau50"]}
    built, loopless = R["as built"], R["P1 loop deleted"]
    silent, both = R["5′ exon's near-repeat rewritten silently"], R["both"]
    cen = built["exon_census"]

    cells = ""
    for z in cen:
        held = z["partners"][0] if z["partners"] else {"where": "—", "p": 0.0}
        who = ("the P1 loop" if held["where"].startswith("igs[") and
               int(held["where"][4:-1]) < 11 else
               "the IGS" if held["where"].startswith("igs[") else held["where"])
        cells += (f"<tr><td class='mono'>{E(z['base'])}</td>"
                  f"<td class='num'>{z['paired']:.2f}</td>"
                  f"<td>{E(who)}</td><td class='num'>{held['p']:.2f}</td></tr>")

    def krow(lab, r, note, cls=""):
        return (f"<tr class='{cls}'><td>{E(lab)}</td><td class='num'>{r['p1']:.3f}</td>"
                f"<td class='num'>{r['splice_paired']:.2f}</td><td>{note}</td></tr>")

    return f"""
<p><b>So why doesn't it form? One knockout settles it.</b></p>

<p>The IGS does not sit on its own. Immediately 5′ of it, on the same molecule, is
RENDR's P1 loop — <span class="mono">{E(p['p1_loop'])}</span>, their part
<span class="mono">P1_loop_03</span>, 11 nucleotides upstream of the guide sequence it
is meant to support. And because RENDR's IGS is
<span class="mono">{E(p['igs'])}</span>, the split site <i>has</i> to end
<span class="mono">...{E(p['designed_site'])}</span>. Line those two up and the problem
is visible by eye: the loop's <span class="mono">GUUA</span> reads the exon's
<span class="mono">UGAC</span> — the first four bases of P1's own target.
<b>The loop and the IGS are competing for the same four nucleotides.</b></p>

<p>In the folded complex the loop wins. Here is what each of the six P1 bases is
actually holding on to:</p>

<table class="t"><thead><tr><th>exon base</th><th class="num">paired at all</th>
<th>held by</th><th class="num">how often</th></tr></thead><tbody>{cells}</tbody></table>
<p class="m" style="margin-top:6px">The first four are taken by the loop ~90% of the
time. The last two — including the splice site itself — are simply left dangling. The
displaced IGS slides a few nucleotides upstream onto the C-rich stretch
<span class="mono">ACCACCC</span> and makes four or five pairs there instead.</p>

<p><b>Knock the suspects out one at a time.</b> Each row is the same ON-state fold with
one thing changed:</p>

<table class="t"><thead><tr><th>RENDR15, ON state</th><th class="num">P1</th>
<th class="num">splice site paired</th><th>what it tells you</th></tr></thead><tbody>
{krow("as built", built, "the result we started from")}
{krow("5′ exon's near-repeat rewritten (silent)", silent,
      "<span class='bad'>no rescue</span> — the upstream register was a symptom")}
{krow("P1 loop deleted", loopless,
      "<b class='ok'>rescued</b> — this is the cause", "hi")}
{krow("both", both, "no better than deleting the loop alone")}
</tbody></table>

<p>Deleting eleven nucleotides takes P1 from <b>{built['p1']:.3f} to
{loopless['p1']:.2f}</b> and the splice site from {built['splice_paired']:.2f} to
{loopless['splice_paired']:.2f}. Nothing else comes close. Rewriting the exon's
near-repeat — a silent change, same protein — moves P1 from {built['p1']:.3f} to only
{silent['p1']:.3f}.</p>

<div class="key"><b>And the control says the loop is not a bad part.</b> SRau50 carries
the same P1 loop — Nina kept it — and her P1 is fine at
{S_['as built']['p1']:.3f}, because her split site ends
<span class="mono">CGAGGU</span>, which the loop cannot read. Take the loop
<i>out</i> of SRau50 and it gets <b>worse</b>:
{S_['as built']['p1']:.2f} → {S_['P1 loop deleted']['p1']:.2f}. The loop helps her and
hurts RENDR, purely because of the sequence each design's IGS forces at the split
site.</div>

<div class="note"><b>Is the competition real, or is it the model?</b> Both parts are
RENDR's own and the four-nucleotide overlap is forced by their IGS, so the
<i>sequence</i> conflict is real. Whether it matters in a cell is another question:
in a folded group I intron the region 5′ of the IGS is not a loose strand — it is
built into the P1 extension and is not free to go fishing. An equilibrium, nested,
naked-RNA model has no way to know that, so it lets the loop roam and capture the
exon. That is a concrete, named failure mode of the method, and the reason the
P1 numbers above should not be read as a verdict on either sensor.</div>
"""


def sec_p1_test(cp, pc, why):
    """The one helix that gates splicing, measured in both designs."""
    sr, rn = cp["SRau50"], cp["RENDR15"]
    sd = next(r for r in sr["candidates"] if r["designed"])
    sc = next((r for r in sr["candidates"] if not r["designed"]), None)
    rd = next(r for r in rn["candidates"] if r["designed"])
    rc = next((r for r in rn["candidates"] if not r["designed"]), None)
    ctx = {r["label"]: r for r in pc}
    full = ctx["SRau50, full 711-nt mCherry"]
    trim = ctx["SRau50, target trimmed to the footprints"]
    ren = ctx["RENDR15, reconstructed 45-nt RNA input"]

    def crow(nm, r, igs):
        tag = ("<b class='ok'>designed</b>" if r["designed"]
               else "<span class='bad'>cryptic</span>")
        return (f"<tr><td>{E(nm)}</td><td>{tag}</td>"
                f"<td class='num'>{r['cut_nt']}</td><td class='num'>{r['bp']}</td>"
                f"<td class='mono'>{E(r['exon'])} · {E(igs)}</td>"
                f"<td class='num'>{r['dG']:.1f}</td>"
                f"<td class='num'>{r['bpp']:.3f}</td></tr>")

    rows = (crow("SRau50", sd, sr["igs"]) + (crow("SRau50", sc, sr["igs"]) if sc else "")
            + crow("RENDR15", rd, rn["igs"]) + (crow("RENDR15", rc, rn["igs"]) if rc else ""))
    import math
    marg_s = sc["dG"] - sd["dG"] if sc else float("nan")
    marg_r = rc["dG"] - rd["dG"] if rc else float("nan")

    return f"""
<h3>First, the one helix that decides everything: is P1 built correctly?</h3>
<p>Before asking whether the core folds, it is worth asking whether the ribozyme is even
<b>aimed</b> properly. That is P1 — the 3′ end of the 5′ exon paired with the IGS, with a
G·U wobble sitting on the cut. Get P1 wrong and nothing else matters. Three things were
checked, none of them assumed.</p>

<p><b>1. Is the helix the right shape?</b> Yes, in both designs, and it had to be worked
out rather than read off. SRau50's IGS is <span class="mono">{E(sr['igs'])}</span> and it
makes <b>six</b> base pairs with the exon's last six, <span class="mono">{E(sd['exon'])}</span>,
with the wobble exactly on the cut — the same length the natural intron uses. The sixth
pair is made by the <i>first nucleotide of the ribozyme itself</i>, which is why an
earlier pass here reported five: it had stopped at a part boundary.
Nina built this by keeping RENDR's P1 loop and replacing the six IGS nucleotides with
ones matched to her own split site. <b>That part of the design is right.</b></p>

<p><b>2. Could the ribozyme cut somewhere else?</b> Any other stretch of the exon the
same IGS can pair, with a U at the cut, is a candidate cryptic splice site — and cutting
there would ligate sfGFP's second half onto the wrong place and give a dead protein,
which looks exactly like no fluorescence. SRau50 has one real rival, at nt
{sc['cut_nt'] if sc else '—'}: also six base pairs, only
<b>{abs(marg_s):.1f} kcal/mol</b> weaker — about {math.exp(abs(marg_s)/0.6163):.0f}× in
favour of the right site. RENDR's margin is {abs(marg_r):.1f} kcal/mol, roughly
{math.exp(abs(marg_r)/0.6163):.0f}×. On paper SRau50's splice site is <b>far less
distinct</b> than RENDR's.</p>

<p><b>But in the folded complex the rival never appears.</b> Measured inside the ON
state, SRau50's designed register sits at <b>{sd['bpp']:.3f}</b> and the cryptic one at
<b>{sc['bpp']:.3f}</b>. The thin isolated margin does not survive context: the rival is
300 nt from the anchor and nothing holds the IGS near it.</p>

<table class="t"><thead><tr><th>sensor</th><th>site</th><th class="num">cut after nt</th>
<th class="num">bp</th><th>exon · IGS</th><th class="num">ΔG</th>
<th class="num">in the ON state</th></tr></thead><tbody>{rows}</tbody></table>

<p><b>3. Does P1 actually form?</b> Here the result is the sharpest thing in this whole
document, and it runs backwards.</p>

<div class="cmp" style="grid-template-columns:1fr 1fr">
  <div class="card" style="border-color:{CRIT}">
    <div class="big" style="color:{CRIT}">{full['p1']:.3f}</div>
    <p class="m"><b>SRau50</b> — the sensor that gives <b>no signal</b> in the lab.
    All six designed pairs made, the splice site paired to Half B
    {full['splice_paired']*100:.0f}% of the time.</p></div>
  <div class="card" style="border-color:{S[0]}">
    <div class="big" style="color:{S[0]}">{ren['p1']:.3f}</div>
    <p class="m"><b>RENDR15</b> — a <b>published, working</b> sensor. P1 essentially does
    not form, and its splice site is not sequestered either: it is simply unpaired
    {100-ren['splice_paired']*100:.0f}% of the time.</p></div>
</div>

<p>The obvious objection is that RENDR is reconstructed here with a short synthetic RNA
input ({ren['target_nt']} nt, the window its two supplementary guides are the reverse
complement of), while Nina's target is the whole {full['target_nt']}-nt mCherry mRNA. So
the control was run: <b>trim Nina's target to just the two footprints</b> and fold again.</p>

<table class="t"><thead><tr><th>ON state</th><th class="num">target</th>
<th class="num">P1</th><th class="num">splice site paired</th></tr></thead><tbody>
<tr><td>SRau50, full mCherry</td><td class="num">{full['target_nt']} nt</td>
<td class="num ok">{full['p1']:.3f}</td><td class="num">{full['splice_paired']:.2f}</td></tr>
<tr><td>SRau50, target trimmed to the footprints</td><td class="num">{trim['target_nt']} nt</td>
<td class="num ok">{trim['p1']:.3f}</td><td class="num">{trim['splice_paired']:.2f}</td></tr>
<tr class="hi"><td>RENDR15, reconstructed input</td><td class="num">{ren['target_nt']} nt</td>
<td class="num bad">{ren['p1']:.3f}</td><td class="num">{ren['splice_paired']:.2f}</td></tr>
</tbody></table>
<p class="m" style="margin-top:6px">Identical to three decimals with a 7× shorter target.
Target length is not the explanation.</p>

{sec_p1_why(why)}

<div class="key"><b>Where that leaves P1.</b> On the one measurement that gates
splicing the model ranks the broken sensor far above the working one —
{full['p1']:.2f} against {ren['p1']:.2f} — and the knockout above shows exactly why:
eleven nucleotides of RENDR's own P1 loop, which a naked equilibrium model lets roam
and a folded intron would not. So the honest reading is not "RENDR can't splice" and
not "SRau50's P1 is fine". It is that <b>P1 as computed here is not a verdict on
either sensor.</b><br><br>
The project's central claim does not rest on it. <b>CBC60 and CBC200 are built from
exact published sequences</b>, with no graft and no reconstruction, one gives no signal
and the other 24-fold — and they score the same, 0.75. That, plus 0 of 33 cryo-EM
helices tracking whether a sensor works, is what says <b>these folding numbers cannot
diagnose SRau50.</b></div>

<div class="note"><b>A correction, and what it cost.</b> This section only became possible
after fixing the RENDR reconstruction. RENDR's supplementary lists both a
<span class="mono">P1_loop_03</span> and a separate <span class="mono">IGS_01</span>; an
earlier pass here used the loop <i>as</i> the IGS and cut sfGFP at the residue-66
boundary. That assembly has no P1 at all — no register of four base pairs or more
anywhere in the exon. The real parts line up exactly: P1_loop_03 is intron 11–21 (one
substitution from wild type), IGS_01 is intron 22–27, and the supplementary ribozyme is
28–414. Asking where <span class="mono">{E(rn['igs'])}</span> makes a full six-pair P1
with a wobble gives <b>one</b> answer in the entire 730-nt sfGFP CDS: nt {rd['cut_nt']},
inside codon 67 — the chromophore split the paper describes. Everything RENDR-related in
this document has been recomputed from that assembly.</div>
"""


def sec_folding(d, cf, hc, swap, cp, pc, why, legacy=None):
    rows = ""
    for k in SENSORS_MAIN + ["SRau50_110", "SRau50_200"]:
        r, ro = _row(d, k), _row(d, k, "AB")
        w, wn = WORKS[k]
        v = ("<span class='ok'>✓ works</span>" if w == "yes" else
             "<span class='bad'>✗ no signal</span>" if w == "no" else
             "<span class='m'>not built</span>")
        hi = " class='hi'" if k == "SRau50" else ""
        rows += (f"<tr{hi}><td><b>{k}</b><br><span class='m'>{wn}</span></td>"
                 f"<td>{v}</td>"
                 f"<td class='num'>{ro['core']:.2f}</td>"
                 f"<td class='num'>{r['core']:.2f}</td>"
                 f"<td class='num'>{r['p2']:.2f}</td>"
                 f"<td class='num'>{r['interf']:.2f}</td>"
                 f"<td class='num'>{r['bridge_at']+r['bridge_bt']:.0f}</td>"
                 f"<td class='num'>{r['agree']['f1']:.2f}</td></tr>")
    lesson = sec_order_lesson(legacy, d) if legacy else ""
    return f"""
<section id="folding">
<div class="step">Step 6</div>
<h2>The three published sensors, folded the same way</h2>
<p class="lead">If the method cannot tell a sensor that works from one that doesn't, its
verdict on SRau50 is worth little. So here are the published designs put through the
identical pipeline. Every number is measured against one yardstick: the 113 base pairs
of the ribozyme core in the cryo-EM structure (PDB 7EZ0/7EZ2).</p>

{sec_p1_test(cp, pc, why)}

<figure>{fig_core(d, cf)}
<figcaption><b>Core integrity</b> = how much of the catalytic core the software thinks
is correctly paired, averaged over the 113 cryo-EM pairs. Two reference lines, both
computed here with the same metric: the <b>ceiling</b> is the bare ribozyme folded on
its own with nothing attached ({cf['ceiling']:.2f}) — no construct can beat it; the
<b>floor</b> is the same ribozyme with its bases shuffled ({cf['floor']:.2f},
{cf['n_shuffles']} shuffles), i.e. what "no real structure" looks like.</figcaption></figure>

<div class="key"><b>The bars do not separate the working sensors from the broken one.</b>
CBC200 gives 24-fold in cells and scores {_row(d,'CBC200')['core']:.2f}. SRau50 gives
nothing and scores {_row(d,'SRau50')['core']:.2f}. RENDR15 works and scores
{_row(d,'RENDR15')['core']:.2f} — the lowest of all. The ordering is not just weak, it
runs the wrong way.<br><br>
This also settles the hypothesis this project started from: <b>the payload does not
wreck the ribozyme fold.</b> The core survives in all of them.</div>

<figure>{fig_helix_heat(d, hc)}
<figcaption>Same story at helix resolution. Helices are named by the intron positions
they join; P2, P4 and P7 are the landmark ones. Dark = confidently paired. Several
helices are missed in <i>every</i> construct, the working ones included, and no row is
systematically worse than the others. The top row is the intron folded entirely on its
own — the best this model can do on this molecule.</figcaption></figure>

{sec_helix(hc, swap)}

<figure>{fig_bridge(d)}
<figcaption>Left: base pairs holding the halves onto the target — the only quantity
that moves with design, and it moves because longer guides pair more bases. Right: with
the strands in the right order (below), <b>both</b> guides bind fully in every
construct.</figcaption></figure>

<h3>All the numbers</h3>
<table class="t"><thead><tr><th>sensor</th><th>in the lab</th>
<th class="num">core OFF</th><th class="num">core ON</th><th class="num">P2 ON</th>
<th class="num">interference</th><th class="num">target pairs</th>
<th class="num">F1 vs cryo-EM</th></tr></thead><tbody>{rows}</tbody></table>
<p class="note"><b>core</b> mean pairing probability over the 113 cryo-EM core pairs ·
<b>P2</b> the P2 stem-loop · <b>interference</b> mean probability that a core
nucleotide pairs with something outside the core (lower is better) ·
<b>target pairs</b> expected base pairs joining either half to the target ·
<b>F1</b> agreement between the predicted lowest-energy fold and the cryo-EM core
(ceiling {cf['ceiling']:.2f} for the bare ribozyme). Note SRau50 has the <i>highest</i>
F1 of the set.</p>

{lesson}

<div class="key"><b>So: are the ViennaRNA folds meaningful?</b><br>
<b>Not as a pass/fail test.</b> Five built constructs, three that work and two that
don't, land in one band on every structural metric, and the ranking is backwards. Run
before the experiment, this would have passed SRau50 comfortably.<br><br>
<b>Yes for answering a specific mechanical question.</b> "Does the splice site dock when
the target arrives, and stay shut when it doesn't?" is a question about base pairs, and
Step 5 answers it cleanly and reproducibly. The trick is to ask about the one
interaction your design turns on — not to read a global score.<br><br>
<b>Yes as a change detector.</b> Fold the redesign next to the original and look for
something that was intact and is now broken. SRau50 at 110 and 200 nt scores identically
to SRau50 on every core metric, so those variants introduce no new fold trap — which
is what you want to know before ordering DNA, and is all the method can honestly tell
you.</div>
</section>"""


# --------------------------------------------------------------------------- #
# Section 6 — SRau50's geometry, measured
# --------------------------------------------------------------------------- #
def sec_geometry(sensors):
    from sensors import GAP, LINKER_A, rna
    from constructs import revcomp
    c = sensors["SRau50"]
    tA = next(s.seq for s in c.half_a if s.role == "guide")
    tB = next(s.seq for s in c.half_b if s.role == "guide")
    (a0, a1), (b0, b1) = c.sites
    t = rna(c.target)
    idA = sum(x == y for x, y in zip(revcomp(tA), t[a0:a1])) / len(tA)
    idB = sum(x == y for x, y in zip(revcomp(tB), t[b0:b1])) / len(tB)
    rows = [
        ("complementarity to mCherry", f"{idA*100:.0f}% / {idB*100:.0f}%",
         "exact antisense", "ok"),
        ("gap between the two target sites", f"{b0-a1} nt", "5 nt (both papers)", "ok"),
        ("toehold / linker", f"{len(LINKER_A)} nt", "6 nt (both papers)", "ok"),
        ("guide length", f"<b>{len(tA)} nt</b>",
         "110–200 nt in the papers", "open"),
    ]
    tr = "".join(
        f"<tr><td><b>{a}</b></td><td class='num'>{b}</td><td>{cc}</td>"
        f"<td class='{'ok' if v=='ok' else 'm'}'>"
        f"{'correct' if v=='ok' else 'the odd one out — tested in Step 5'}</td></tr>"
        for a, b, cc, v in rows)
    return f"""
<section id="geometry">
<div class="step">Step 3</div>
<h2>SRau50's geometry, measured from its own sequence</h2>
<p class="lead">Nothing taken on trust: these are measured off the supplied FASTA by
sliding each arm's reverse complement along mCherry and taking the best match.</p>
<div class="trklab"><span><b>mCherry</b> — {len(t)} nt</span><span>5′ → 3′</span></div>
{track([("tgt", a0), ("siteA", a1-a0), ("gap", b0-a1), ("siteB", b1-b0),
        ("tgt", len(t)-b1)], total=len(t), height=30)}
{legend(["siteA", "gap", "siteB", "tgt"])}
<p>Arm A lands on mCherry nt <b>{a0+1}–{a1}</b>, arm B on <b>{b0+1}–{b1}</b>, leaving a
<b>{b0-a1}-nt gap</b> between them. Both are perfect reverse complements.</p>
<table class="t"><thead><tr><th>parameter</th><th class="num">SRau50</th>
<th>what the sensor papers use</th><th>verdict</th></tr></thead><tbody>{tr}</tbody></table>
<div class="key">Every geometric rule the sensor papers specify is followed exactly.
The single parameter that differs from them is the <b>guide length</b> — which is why it
was the first suspect, and why Step 5 tests it directly against Nina's own 50–300 nt
series.</div>
</section>"""


# --------------------------------------------------------------------------- #
# Section 7 — what to build
# --------------------------------------------------------------------------- #
def sec_sources():
    return """
<section id="sources">
<h2>Sources</h2>
<ol>
<li>Hasegawa S. &amp; Rao J. (2006) <i>Modulating the splicing activity of Tetrahymena
ribozyme via RNA self-assembly.</i> <b>FEBS Lett</b> 580:1592–1596.
doi:10.1016/j.febslet.2006.01.090</li>
<li>Hasegawa S., Gowrishankar G. &amp; Rao J. (2006) <i>Detection of mRNA in mammalian
cells with a split ribozyme reporter.</i> <b>ChemBioChem</b> 7:925–928.
doi:10.1002/cbic.200600061</li>
<li>Gambill L., Staubus A., Mo K.W., Ameruoso A. &amp; Chappell J. (2023) <i>A split
ribozyme that links detection of a native RNA to orthogonal protein outputs.</i>
<b>Nat Commun</b> 14:543. doi:10.1038/s41467-023-36073-3 (main text + supplementary)</li>
</ol>
<h3>Sequence provenance</h3>
<table class="t"><thead><tr><th>sequence</th><th>source</th><th>status</th>
</tr></thead><tbody>
<tr><td>Tetrahymena intron, canonical 1–414</td><td>GenBank <code>V01416</code></td>
<td><span class="badge b-exact">exact</span></td></tr>
<tr><td>Ribozyme core 3D reference</td><td>PDB <code>7EZ0</code>, <code>7EZ2</code>
(cryo-EM)</td><td><span class="badge b-exact">exact</span></td></tr>
<tr><td>TEM-1 β-lactamase CDS</td><td>GenBank <code>J01749</code> / pBR322</td>
<td><span class="badge b-exact">exact</span></td></tr>
<tr><td>DsRed2 CDS</td><td>GenBank <code>AY640628</code></td>
<td><span class="badge b-exact">exact</span></td></tr>
<tr><td>RENDR parts (Ribozyme, P1 loops, stems, guides)</td>
<td>Nat Commun 14:543 Suppl. Tables 1 &amp; 5</td>
<td><span class="badge b-exact">exact</span></td></tr>
<tr><td>SRau50 Half A / Half B / mCherry</td><td>supplied by Nina (unpublished)</td>
<td><span class="badge b-exact">exact</span></td></tr>
<tr><td>ChemBioChem TRzL/TRzR assembly</td><td>built from the paper's recipe</td>
<td><span class="badge b-recon">reconstructed</span></td></tr>
<tr><td>RENDR split-15 assembly</td><td>exact parts, modelled layout</td>
<td><span class="badge b-recon">reconstructed</span></td></tr>
</tbody></table>
<p class="foot">Folding: ViennaRNA 2.8.0 Python API, multi-strand fold compounds with
the target strand placed BETWEEN the two halves (see Step 6),
Turner 2004 energies at 37 °C, partition function rescaled by the MFE.
Reference pairs extracted from the cryo-EM structures and split into 113 nested and
14 pseudoknot pairs; only the nested set is scorable.
Charts follow a colourblind-validated categorical palette; every colour-coded element
is also labelled in text and backed by a table view.
Generated by <code>walkthrough.py</code> from <code>sensors.py</code>,
<code>fold_sensors.py</code> and <code>rendr_model.py</code>.</p>
</section>"""


# --------------------------------------------------------------------------- #
# Assembly
# --------------------------------------------------------------------------- #
TOC = [("papers", "0 · The three papers"), ("rules", "1 · Design rules"),
       ("sequences", "2 · The sequences"), ("geometry", "3 · SRau50 measured"),
       ("dose", "4 · The hypothesis"), ("model", "4b · RENDR's model"),
       ("sweep", "5 · The 50–300 nt test"),
       ("folding", "6 · Can we trust the folds?"),
       ("rhofold", "7 · A 3D check"),
       ("left", "8 · What's left"), ("sources", "Sources")]


def build():
    import pickle
    from sensors import all_sensors
    for need, how in (("results/sensors.pkl", "python3 fold_sensors.py  # ~8 min"),
                      ("results/guide_sweep.pkl", "python3 guide_sweep.py  # ~8 min"),
                      ("results/rendr_model.json", "python3 rendr_model.py"),
                      ("results/p1_detail.json", "python3 p1_detail.py  # ~3 min"),
                      ("results/rtpcr.json", "python3 rtpcr_design.py"),
                      ("results/p1_detail_sweep.json",
                       "python3 p1_detail.py 50 100 150 200 250 300"),
                      ("results/helix_compare.json", "python3 helix_compare.py"),
                      ("results/helix_cause.json", "python3 helix_cause.py"),
                      ("results/cryptic_p1.json", "python3 cryptic_p1.py"),
                      ("results/p1_context.json", "python3 p1_context.py"),
                      ("results/p1_why.json", "python3 p1_why.py")):
        if not os.path.exists(need):
            raise SystemExit(f"missing {need} — run:  {how}")
    sensors = all_sensors()
    if "SRau50" not in sensors:
        raise SystemExit("Nina's sequences are not in data/ — nothing to build.")
    d = pickle.load(open("results/sensors.pkl", "rb"))
    model = json.load(open("results/rendr_model.json"))
    cf = ceiling_and_floor()
    sw = pickle.load(open("results/guide_sweep.pkl", "rb"))
    pd = json.load(open("results/p1_detail.json"))
    rt = json.load(open("results/rtpcr.json"))
    ps = json.load(open("results/p1_detail_sweep.json"))
    hc = json.load(open("results/helix_compare.json"))
    swap = json.load(open("results/helix_cause.json"))
    cp = json.load(open("results/cryptic_p1.json"))
    pc = json.load(open("results/p1_context.json"))
    w = json.load(open("results/p1_why.json"))
    rf = p4 = ctrl = None
    if os.path.exists("results/rhofold/compare.json"):
        rf = json.load(open("results/rhofold/compare.json"))
        if os.path.exists("results/rhofold/compare_p4p6.json"):
            p4 = json.load(open("results/rhofold/compare_p4p6.json"))
        if os.path.exists("results/rhofold/control.json"):
            ctrl = json.load(open("results/rhofold/control.json"))
    legacy = None
    if os.path.exists("results/sensors_legacy_order.pkl"):
        legacy = pickle.load(open("results/sensors_legacy_order.pkl", "rb"))
    toc = " ".join(f'<a href="#{i}">{E(t)}</a>' for i, t in TOC)
    viewer_css = viewer_js = ""
    if rf:
        import structure_3d as s3
        viewer_css = s3.CSS_3D
        viewer_js = "<script>" + s3.load_3dmol() + "</script>"
    body = "".join([
        sec_papers(), sec_rules(), sec_sequences(sensors), sec_geometry(sensors),
        sec_dose(), sec_model(model), sec_sweep(pd, ps, sw), sec_folding(d, cf, hc, swap, cp, pc, w, legacy),
        (sec_rhofold(rf, p4, ctrl) if rf else ""),
        sec_whats_left(sw, rt), sec_sources()])
    return f"""<!DOCTYPE html>
<html lang="en"><head><meta charset="utf-8">
<meta name="viewport" content="width=device-width,initial-scale=1">
<title>Split ribozyme RNA sensors — where SRau50 fits</title>
<style>{CSS}
{role_css()}
{viewer_css}
nav.toc{{display:flex;flex-wrap:wrap;gap:6px 14px;font-size:13px;margin:0 0 28px}}
nav.toc a{{color:#1757ac;text-decoration:none;border-bottom:1px solid transparent}}
nav.toc a:hover{{border-bottom-color:#1757ac}}
</style>{viewer_js}</head><body><div class="page">
<h1>Split ribozyme RNA sensors — where SRau50 fits</h1>
<p class="sub">Nina's sensor <b>SRau50</b> should detect <b>mCherry mRNA</b> and light up
<b>sfGFP</b>. It doesn't — at any guide length from 50 to 300 nt. This page works
through what that rules out, against the two published papers the design descends from.
<b>Short version: the guides are not the problem, and the next experiment is an RT-PCR,
not another build.</b></p>
<nav class="toc">{toc}</nav>
{body}
</div></body></html>"""




# --------------------------------------------------------------------------- #
# Nina's own guide-length series, 50–300 nt
# --------------------------------------------------------------------------- #
def fig_switch(sw):
    Ls = sorted(sw)
    off = [sw[L]["OFF"]["p1"] for L in Ls]
    on = [sw[L]["ON"]["p1"] for L in Ls]
    fig, ax = plt.subplots(figsize=(8.6, 3.6))
    ax.fill_between(Ls, off, on, color=S[0], alpha=0.08, lw=0)
    ax.plot(Ls, on, "-o", color=S[0], lw=2.4, ms=8, markeredgecolor=SURF,
            markeredgewidth=2, zorder=4)
    ax.plot(Ls, off, "-o", color=INK2, lw=2.4, ms=8, markeredgecolor=SURF,
            markeredgewidth=2, zorder=4)
    ax.annotate("ON — mCherry present\nsplice site docked", (Ls[-1], on[-1]),
                xytext=(-8, -16), textcoords="offset points", ha="right",
                va="top", fontsize=10, color=S[0], weight="bold")
    ax.annotate("OFF — no mCherry\nsplice site closed", (Ls[-1], off[-1]),
                xytext=(-8, 16), textcoords="offset points", ha="right",
                va="bottom", fontsize=10, color=INK2, weight="bold")
    ax.set_xlabel("guide length (nt per half) — the series Nina built")
    ax.set_ylabel("P1 splice-site docking\n(probability)")
    ax.set_ylim(-0.08, 1.12); ax.set_xticks(Ls)
    ax.set_yticks([0, 0.5, 1.0])
    style_ax(ax)
    return fig_to_img(fig, "Splice-site docking is 0.00 without mCherry and 1.00 with "
                           "it, identically at every guide length from 50 to 300 nt.")


def fig_sweep_panels(sw):
    Ls = sorted(sw)
    series = [
        ("arm ↔ mCherry base pairs", [sw[L]["ON"]["at"] + sw[L]["ON"]["bt"] for L in Ls],
         S[1], "rises — but that is just length restated", None),
        ("half A ↔ half B base pairs", [sw[L]["ON"]["ab"] for L in Ls],
         S[0], "flat — the clamp is the same clamp", None),
        ("splice-site docking (ON)", [sw[L]["ON"]["p1"] for L in Ls],
         S[2], "flat at 1.00 — already perfect at 50", (0, 1.08)),
        ("ribozyme core integrity (ON)", [sw[L]["ON"]["core"] for L in Ls],
         S[5], "flat — the fold does not care", (0, 1.08)),
    ]
    fig, axes = plt.subplots(1, 4, figsize=(12.6, 3.1))
    for ax, (title, y, col, note, ylim) in zip(axes, series):
        ax.plot(Ls, y, "-o", color=col, lw=2, ms=6, markeredgecolor=SURF,
                markeredgewidth=1.5, zorder=3)
        # axes start at zero so "flat" is flat and not an artefact of zooming
        ax.set_ylim(*(ylim if ylim else (0, max(y) * 1.18)))
        ax.set_title(note, fontsize=8.4, color=INK2, loc="left", pad=6)
        ax.annotate(title, (0.0, 1.0), xycoords="axes fraction",
                    xytext=(0, 22), textcoords="offset points", fontsize=9.5,
                    color=INK, va="bottom", weight="bold")
        ax.set_xticks([50, 150, 300])
        ax.set_xlabel("guide nt", fontsize=8.5)
        style_ax(ax)
    fig.tight_layout()
    return fig_to_img(fig, "Four metrics across guide length: only arm-to-target "
                           "pairing changes; assembly, splice-site docking and core "
                           "integrity are flat.")


def fig_decoy_sweep(ps):
    """The decoy competes at 50 nt; at 100 nt and beyond the splice site is simply
    loose.  Either way P1 stays shut without mCherry."""
    Ls = sorted(int(k) for k in ps)
    dec = [float(np.mean([z["p"] for z in ps[str(L)]["OFF"]["decoy"]])) for L in Ls]
    spl = [ps[str(L)]["OFF"]["splice"]["p_paired"] for L in Ls]
    p1o = [float(np.mean([z["p"] for z in ps[str(L)]["OFF"]["p1"]])) for L in Ls]
    p1n = [float(np.mean([z["p"] for z in ps[str(L)]["ON"]["p1"]])) for L in Ls]
    fig, ax = plt.subplots(figsize=(9.2, 3.9))
    for y, col, lab in ((spl, S[1], "splice site paired to anything (no mCherry)"),
                        (dec, CRIT, "the decoy helix itself"),
                        (p1n, S[0], "P1, with mCherry"),
                        (p1o, INK2, "P1, without mCherry")):
        ax.plot(Ls, y, "-o", color=col, lw=2.2, ms=7, markeredgecolor=SURF,
                markeredgewidth=1.8, label=lab, zorder=3)
    ax.annotate("at 50 nt the splice site is\nlocked inside the decoy", (50, 0.936),
                xytext=(20, -2), textcoords="offset points", fontsize=9.2,
                color=S[1], va="top", weight="bold")
    ax.annotate("from 100 nt on it is simply loose —\nand P1 still does not form",
                (200, 0.192), xytext=(-10, -8), textcoords="offset points",
                fontsize=9.2, color=S[1], va="top", ha="center", weight="bold")
    ax.set_xticks(Ls); ax.set_ylim(-0.08, 1.14)
    ax.set_yticks([0, 0.5, 1.0])
    ax.set_xlabel("guide length (nt per half)")
    ax.set_ylabel("pairing probability")
    ax.legend(loc="upper center", bbox_to_anchor=(0.5, -0.26), ncol=2, fontsize=9,
              frameon=False, labelcolor=INK2)
    style_ax(ax)
    return fig_to_img(fig, "Across 50-300 nt P1 stays 0.00 without mCherry and 1.00 "
                           "with it; only the way the OFF state is reached changes.")


def sec_sweep(pd, ps, sw):
    Ls = sorted(sw)
    rows = ""
    for L in Ls:
        r = sw[L]
        rows += (f"<tr><td><b>{L} nt</b></td>"
                 f"<td class='num'>{r['OFF']['p1']:.2f}</td>"
                 f"<td class='num'>{r['ON']['p1']:.2f}</td>"
                 f"<td class='num'>{r['ON']['grip_a']:.2f} / {r['ON']['grip_b']:.2f}</td>"
                 f"<td class='num'>{r['ON']['ab']:.0f}</td>"
                 f"<td class='num'>{r['ON']['at']+r['ON']['bt']:.0f}</td>"
                 f"<td class='num'>{r['ON']['core']:.2f}</td>"
                 f"<td class='ok'>yes</td><td class='bad'>no signal</td></tr>")
    n = sw[Ls[0]]["anchor"][2]
    return f"""
<section id="sweep">
<div class="step">Step 5</div>
<h2>Nina's own length series, 50 → 300 nt, folded</h2>
<p class="lead">This is the experiment that was actually run, so it is the one worth
predicting. All three pieces — Half A, Half B and mCherry — co-folded together at each
length, twice: <b>without</b> the target and <b>with</b> it.</p>

<h3>What P1 is, and why everything hangs on it</h3>
<p>Bringing the two halves together is not enough. A ribozyme has to be <b>told where to
cut</b>. It is told by a short helix called <b>P1</b>: the 5′ exon's last few bases pair
with a matching stretch on the ribozyme, called the <b>IGS</b> (internal guide sequence).
That helix is the ruler that puts the cut site in the active site. In SRau50 it is
<b>six base pairs</b> — the same length the natural intron uses — and its last pair is
made by the first nucleotide of the ribozyme itself.</p>
<p>In SRau50 those two pieces are on <b>different molecules</b> — the exon on Half A, the
IGS on Half B. So P1 can only form once mCherry has pulled the halves together, and that
is exactly what makes it the right thing to measure. It was located from the sequence,
not assumed.</p>
{p1_visual(pd)}
<p style="margin-top:20px">Reading the figures, top to bottom:</p>
<ul>
<li><b>The two schematics.</b> Without mCherry (left) <i>neither</i> designed helix
exists. Both lose to something closer by: the six P1 bases pair a look-alike stretch
~140 nt back in the same exon (97%), and four of the six toehold bases pair the start of
guide A, just 2 nt downstream (87%). The splice site ends up buried 94% of the time.
<b>That is exactly the OFF state you want</b> — it is not an accident, it is what the
sequence does. With mCherry (right) both guides lie down on the target 5 nt apart, the
toehold clamps across that gap, the splice site is pulled out of hiding and handed to the
IGS, and P1 closes.</li>
<li><b>The toehold, base by base.</b> The toehold is six nucleotides on Half A
(<span class="mono">GGAUCA</span>) and their exact reverse complement on Half B
(<span class="mono">UGAUCC</span>) — six Watson–Crick pairs. It is the only part of Half A
that touches Half B directly; it never touches mCherry at all. Its job is mechanical:
mCherry parks the two guides 5 nt apart, and the toehold staples that gap shut, which is
what delivers the exon end to within reach of the IGS. Read the two number rows: all six
pairs sit at 0.00 without mCherry and at 1.00 with it, bar the terminal A·U, which frays
to 0.81 the way a helix end normally does.</li>
<li><b>P1, and what it competes against.</b> The two panels show the <i>same six exon
bases</i> with their two possible partners. On the right is P1 proper: four ordinary pairs
plus a <b style="color:#dc3c3d">G·U wobble</b> sitting exactly on the cut site — the
fingerprint of a group I intron, which every one of them uses to mark its splice site.
On the left is the decoy inside Half A. Notice why it is a real competitor: where P1 wants
a weak, lopsided G·U, the decoy offers the splice-site U a <b>full A·U pair</b>. Base for
base the wrong helix is the stronger one, and without mCherry it wins. What mCherry buys
is not a better helix, it is <b>proximity</b> — the IGS is held right there, so P1 wins
on entropy rather than on strength. The two number rows in each panel are the switch
itself: the decoy runs 0.97 → 0.00 and P1 runs 0.00 → 0.99 as mCherry is added. They swap
cleanly, with nothing in between.</li>
</ul>
<p>Every number in those figures is a <b>base-pair probability</b>: the fraction of
molecules, at equilibrium and at 37 °C, in which those two particular bases are paired to
each other. 0.00 does not mean "not modelled", it means the pair is essentially never
made. The box below says exactly how it is computed.</p>
{p1_math()}
<h3>Does that decoy survive longer guides?</h3>
<p>The decoy was measured at the 50-nt design point, so it is fair to ask whether it is
an artefact of that one length. Repeating the whole measurement at 100, 150, 200, 250 and
300 nt says no — but it does change the story a little.</p>

<figure>{fig_decoy_sweep(ps)}
<figcaption>The same four quantities at each guide length Nina built. The two P1 lines
never move. The two OFF-state lines do.</figcaption></figure>

<ul>
<li><b>The switch is untouched.</b> P1 is 0.000 without mCherry and 0.994 with it at
every length, and the toehold is 0.000 / 0.967 at every length. The decoy is gone in the
ON state everywhere (0.000).</li>
<li><b>But the OFF state is reached differently.</b> At 50 nt the splice site is
<i>locked</i> — 94% paired, in the decoy helix 140 nt upstream. From 100 nt on, that
decoy loses: the exon end instead makes a weaker, local contact near the guide junction,
and the splice site itself is paired only <b>19%</b> of the time. The decoy's own strength
drops from 0.97 to 0.38 and then stays there — 100, 150, 200, 250 and 300 nt give
<i>identical</i> numbers to three decimals.</li>
</ul>

<div class="note"><b>Worth knowing, but it does not rescue the length hypothesis.</b> A
loose splice site is arguably a worse OFF state than a locked one — there is less holding
it out of trouble — yet P1 still does not form, because the thing P1 needs is not a free
splice site, it is Half B's IGS held next to it. Longer guides do not do that; only
mCherry does.</div>

<div class="note">The readout is therefore binary and easy to read: <b>P1 shut = no
splicing possible. P1 open = splicing is on the table.</b> A working sensor needs it shut
without mCherry and open with it. The chart below asks whether guide length changes
that.</div>

<figure>{fig_switch(sw)}
<figcaption>Splice-site docking, with and without mCherry, at each guide length Nina
built. The two lines are flat and maximally far apart: <b>0.000 off, 0.994 on, at every
length.</b></figcaption></figure>

<div class="key"><b>The switch is predicted to work — and to work identically at 50 nt
and at 300 nt.</b> No mCherry, the splice site is shut (0.000). Add mCherry and it docks
(0.994). Lengthening the guides does not improve it, because there is nothing left to
improve.</div>

<figure>{fig_sweep_panels(sw)}
<figcaption>The same six constructs, four different readouts. Only the first panel
moves, and it moves because longer guides pair more nucleotides — that is the
definition of a longer guide, not a result. Everything that determines whether the
sensor can fire is already flat.</figcaption></figure>

<h3>Every number</h3>
<table class="t"><thead><tr><th>guide length</th>
<th class="num">P1 off</th><th class="num">P1 on</th>
<th class="num">guide A / B bound</th><th class="num">A↔B pairs</th>
<th class="num">guide↔mCherry pairs</th><th class="num">core</th>
<th>predicted</th><th>in the lab</th></tr></thead><tbody>{rows}</tbody></table>
<p class="note"><b>P1</b> probability the splice site is docked on the ribozyme's guide ·
<b>guide A / B bound</b> fraction of each guide paired to mCherry ·
<b>A↔B pairs</b> expected base pairs joining the two halves ·
<b>core</b> ribozyme core integrity against the cryo-EM structure.</p>

<div class="key" style="border-left-color:{CRIT}"><b>Model and experiment disagree, and
that is the useful part.</b><br><br>
The folding says: assembly works, the splice site docks, the core is intact, at every
length from 50 to 300. The lab says: no signal, at every length from 50 to 300.<br><br>
Both cannot be right about the same step. Since the folding covers base pairing and
nothing else, <b>the failure is almost certainly downstream of base pairing</b> — in
catalysis, in the protein, or in the cell. Lengthening the guides further is the one
thing that can now be ruled out: it has been tried across a sixfold range and the model
says there was never anything there to gain.</div>
</section>"""


# --------------------------------------------------------------------------- #
# Strand-order lesson + the new conclusion
# --------------------------------------------------------------------------- #
def sec_order_lesson(legacy, fixed):
    def g(d, k, f):
        r = d[k]["rows"]["AB_target"]
        return f(r)
    rows = ""
    for k in SENSORS_MAIN:
        if k not in legacy or k not in fixed:
            continue
        la = g(legacy, k, lambda r: r.get("a", {}).get("frac_to_target", float("nan")))
        lb = g(legacy, k, lambda r: r.get("b", {}).get("frac_to_target", float("nan")))
        fa = g(fixed, k, lambda r: r.get("a", {}).get("frac_to_target", float("nan")))
        fb = g(fixed, k, lambda r: r.get("b", {}).get("frac_to_target", float("nan")))
        lab = g(legacy, k, lambda r: r["bridge_ab"])
        fab = g(fixed, k, lambda r: r["bridge_ab"])
        rows += (f"<tr><td><b>{k}</b></td>"
                 f"<td class='num'>{la:.2f} / {lb:.2f}</td>"
                 f"<td class='num'>{lab:.0f}</td>"
                 f"<td class='num'>{fa:.2f} / {fb:.2f}</td>"
                 f"<td class='num'>{fab:.0f}</td></tr>")
    return f"""
<h3>A trap worth knowing about, because it changed the answer</h3>
<p>ViennaRNA folds several RNA strands by laying them end to end and only allowing
<b>nested</b> structures — pairs are not allowed to cross. Which strand you put in the
middle therefore decides which interactions are even <i>possible</i>.</p>
<p>A split sensor has three: guide A on the target, guide B on the target, and the two
halves clamped to each other. Written as <code>A &amp; B &amp; target</code>, the two
guide–target duplexes cross, so the software can only build one of them. Written as
<code>A &amp; target &amp; B</code>, with the target in the middle, all three fit.</p>
<table class="t"><thead><tr><th rowspan="2">sensor</th>
<th colspan="2" style="text-align:center">A &amp; B &amp; target <span class="m">(wrong)</span></th>
<th colspan="2" style="text-align:center">A &amp; target &amp; B <span class="m">(right)</span></th></tr>
<tr><th class="num">guide A / B bound</th><th class="num">A↔B pairs</th>
<th class="num">guide A / B bound</th><th class="num">A↔B pairs</th></tr></thead>
<tbody>{rows}</tbody></table>
<div class="key"><b>This is also a retraction.</b> An earlier version of this page
reported that one guide is always poorly engaged, and treated it as a finding about the
designs. It was an artefact of strand order. With the target in the middle,
<b>both guides bind fully in every construct</b>. Any conclusion that rested on the
asymmetry is withdrawn.<br><br>
Practical rule if you use this yourself: <b>put the target strand between the two
halves</b>, and check that the structure it returns actually contains the interactions
your design depends on, rather than trusting the energy number.</div>"""


def fig_rhofold_dev(rf, p4):
    """How far the prediction drifts, nucleotide by nucleotide."""
    pr = {int(k): v for k, v in rf["per_residue"].items()}
    xs = sorted(pr)
    ys = [pr[x] for x in xs]
    fig, ax = plt.subplots(figsize=(8.8, 3.1))
    # one bad nucleotide lands 800 A away; clipping keeps the plot readable and
    # the off-scale points are drawn on the ceiling as markers.
    top = min(max(max(ys), 20) * 1.04, 60.0)
    for lo, hi, c in ((0, 4, "#00b894"), (4, 8, "#f2a600"),
                      (8, 16, "#f47230"), (16, top, "#ec4647")):
        ax.axhspan(lo, hi, color=c, alpha=.09, zorder=0)
    ys_c = [min(y, top) for y in ys]
    ax.plot(xs, ys_c, lw=1.2, color=INK2, zorder=3,
            label="whole ribozyme, 387 nt")
    offs = [(x, y) for x, y in zip(xs, ys) if y > top]
    if offs:
        ax.plot([x for x, _ in offs], [top] * len(offs), "^", ms=4.5,
                color=CRIT, zorder=5, clip_on=False)
        ax.annotate(f"{len(offs)} nucleotides off the scale (up to "
                    f"{max(y for _, y in offs):.0f} Å)",
                    xy=(0.5, 1.04), xycoords="axes fraction", ha="center",
                    fontsize=9, color=CRIT)
    if p4:
        p4r = {int(k): v for k, v in p4["per_residue"].items()}
        xs4 = sorted(p4r)
        ax.plot(xs4, [p4r[x] for x in xs4], lw=2.0, color=S[0], zorder=4,
                label="P4–P6 domain folded on its own, 155 nt")
        ax.axvspan(min(xs4), max(xs4), color=S[0], alpha=.06, zorder=0)
    ax.set_xlabel("position in the intron (canonical numbering)")
    ax.set_ylabel("distance from the\nreal nucleotide (Å)")
    ax.set_xlim(min(xs), max(xs))
    ax.set_ylim(0, top)
    ax.legend(frameon=False, fontsize=9, loc="upper center",
              bbox_to_anchor=(0.5, -0.30), ncol=2)
    for sp in ("top", "right"):
        ax.spines[sp].set_visible(False)
    ax.spines["bottom"].set_color(AXIS)
    ax.spines["left"].set_color(AXIS)
    ax.tick_params(colors=INK2, labelsize=9)
    ax.grid(axis="y", color=GRID, lw=.7, zorder=1)
    ax.set_axisbelow(True)
    fig.tight_layout()
    return fig_to_img(fig, "per-nucleotide deviation of the RhoFold prediction")


def sec_rhofold(rf, p4, ctrl):
    """Step 8 — an independent check, in three dimensions."""
    import structure_3d as s3
    pr = {int(k): v for k, v in rf["per_residue"].items()}
    pl = {int(k): v for k, v in rf.get("plddt", {}).items()}
    extra = None
    if p4 and os.path.exists("results/rhofold/pred_fit_p4p6.pdb"):
        extra = {"pdb": open("results/rhofold/pred_fit_p4p6.pdb").read(),
                 "dev": {int(k): v for k, v in p4["per_residue"].items()},
                 "label": "P4–P6 domain alone"}
    view = s3.build_compare_view(open("results/rhofold/cryoem.pdb").read(),
                                 open("results/rhofold/pred_fit.pdb").read(),
                                 pr, pl, extra=extra)
    ss, ss4 = rf.get("ss", {}), (p4 or {}).get("ss", {})

    def srow(lab, r, cls=""):
        tm = r["tm_score"]
        v = ("ok" if tm >= 0.45 else "bad")
        return (f"<tr class='{cls}'><td>{E(lab)}</td>"
                f"<td class='num'>{r['n_residues']}</td>"
                f"<td class='num {v}'>{tm:.2f}</td>"
                f"<td class='num'>{r['rmsd_all']:.1f}</td>"
                f"<td class='num'>{r['frac_within_5A']*100:.0f}%</td>"
                f"<td class='num'>{r['n_unplaced']}</td>"
                f"<td class='num'>{r.get('plddt_mean', float('nan')):.2f}</td></tr>")

    rows = srow("the whole ribozyme", rf, "hi")
    if p4:
        rows += srow("just the P4–P6 domain", p4)
    if ctrl:
        rows += (f"<tr><td>control: a 88-nt riboswitch (3OWZ), "
                 f"the same pipeline</td><td class='num'>{ctrl['n']}</td>"
                 f"<td class='num m'>—</td><td class='num m'>—</td>"
                 f"<td class='num m'>—</td><td class='num'>{ctrl['unplaced']}</td>"
                 f"<td class='num ok'>{ctrl['plddt']:.2f}</td></tr>")

    return f"""
<section id="rhofold">
<div class="step">Step 7</div>
<h2>An independent check, in three dimensions</h2>
<p class="lead">Everything above is <b>secondary</b> structure — which base pairs which.
That is all ViennaRNA models, and it is exactly where it turned out to be unreliable.
So here is a check of a different kind: give the bare ribozyme to <b>RhoFold+</b>, a
deep-learning model that predicts RNA in <b>three</b> dimensions, and lay its answer
over the cryo-EM structure.</p>

<p>Input: the {rf['n_residues']} nucleotides of the intron that 7EZ0 actually resolves
(canonical {rf['span'][0]}–{rf['span'][1]}) — sequence only, no alignment, no template,
nothing from the structure. The prediction is then superposed on the real chain and
every nucleotide measured.</p>

<div class="cmp" style="grid-template-columns:1fr 1fr 1fr">
  <div class="card" style="border-color:{S[0]}">
    <div class="big" style="color:{S[0]}">{ss['tp']}/{ss['n_exp']}</div>
    <p class="m"><b>base pairs found.</b> The flat, 2D answer is nearly right —
    {ss['recall']*100:.0f}% of the cryo-EM pairs recovered.</p></div>
  <div class="card" style="border-color:{CRIT}">
    <div class="big" style="color:{CRIT}">{rf['tm_score']:.2f}</div>
    <p class="m"><b>TM-score.</b> Above 0.45 means the overall 3D fold is right.
    This is not: the shape is wrong.</p></div>
  <div class="card" style="border-color:{CRIT}">
    <div class="big" style="color:{CRIT}">{rf['n_unplaced']}</div>
    <p class="m"><b>nucleotides it could not place at all</b> — flung metres (in
    model units) from the chain they belong to.</p></div>
</div>

<p><b>Read that again, because it is the same lesson as the rest of this document.</b>
The model gets the <i>pairing</i> almost perfectly and the <i>architecture</i> not at
all. Base pairing is the easy part.</p>

{view}

<p><b>Is the pipeline at fault, or the molecule?</b> Two controls say the molecule —
specifically its size.</p>

<table class="t"><thead><tr><th>prediction</th><th class="num">nt</th>
<th class="num">TM-score</th><th class="num">RMSD Å</th><th class="num">within 5 Å</th>
<th class="num">unplaced</th><th class="num">its own confidence</th></tr></thead>
<tbody>{rows}</tbody></table>
<p class="m" style="margin-top:6px">“Its own confidence” is RhoFold's pLDDT, which it
reports without seeing any answer. At {rf.get('plddt_mean', 0):.2f} for the whole
ribozyme it is telling you plainly that it failed.</p>

<p>Fold <b>P4–P6 alone</b> — the classic independently-folding domain of this very
intron, {p4['n_residues'] if p4 else 0} nt — and the same software, same weights, same
settings, gets it right: TM-score <b>{p4['tm_score']:.2f}</b>, RMSD
<b>{p4['rmsd_all']:.1f} Å</b>, {p4['frac_within_5A']*100:.0f}% of nucleotides within
5 Å, nothing unplaced. An 88-nt riboswitch from RhoFold's own examples comes out clean
too. The method works; it falls over on the 387-nt whole.</p>

<figure>{fig_rhofold_dev(rf, p4)}
<figcaption>Every nucleotide, in order along the intron, and how far it ends up from
the real one. Grey = the whole ribozyme folded at once. Blue = the same stretch when
P4–P6 is folded on its own. Green band is under 4 Å, about one nucleotide's width.
</figcaption></figure>

<div class="key"><b>What this adds to the case.</b> A state-of-the-art 3D model,
trained on real structures, reproduces this ribozyme's base pairs and still cannot
assemble them into the right machine. The part of the molecule that <b>does the
chemistry</b> is the part no model here predicts. That is the same boundary the
ViennaRNA work ran into, found independently: <b>pairing is tractable, architecture is
not</b> — so a sensor that fails for architectural or catalytic reasons will not show
up in any of these numbers, SRau50 included.</div>

<div class="note"><b>Caveats, plainly.</b> RhoFold was run in <b>single-sequence</b>
mode: its full pipeline builds a multiple alignment by BLASTing nt and RNAcentral,
which are tens of gigabytes and not available here, and an alignment would likely
improve the result. The prediction was also not Amber-relaxed (OpenMM is not
installed), which affects local geometry but not the global fold measured here. And
387 nt is at the long end of what any RNA 3D predictor handles today. None of that
changes the comparison between the whole and the domain, which used identical
settings.</div>
</section>
"""


def sec_whats_left(sw, rt=None):
    Ls = sorted(sw)
    return f"""
<section id="left">
<div class="step">Step 7</div>
<h2>What is ruled out, and what to test next</h2>

<h3>Ruled out</h3>
<table class="t"><thead><tr><th>possible cause</th><th>evidence</th>
<th>status</th></tr></thead><tbody>
<tr><td><b>Guides too short</b></td>
<td>Nina built 50 → 300 nt; none fired. Folding those same six constructs shows every
functional readout already maxed out at 50 nt.</td>
<td class="bad">ruled out</td></tr>
<tr><td><b>The halves don't find each other</b></td>
<td>Both guides pair mCherry completely, and the 6-nt toehold clamps (≈83 base pairs
joining the halves) at every length.</td>
<td class="bad">ruled out <span class="m">in the model</span></td></tr>
<tr><td><b>The splice site never docks</b></td>
<td>P1 goes 0.00 → 1.00 on adding mCherry, at every length, with the G·U wobble on the
splice site.</td>
<td class="bad">ruled out <span class="m">in the model</span></td></tr>
<tr><td><b>The payload wrecks the ribozyme fold</b></td>
<td>Core integrity 0.64 with the target bound — the same band as CBC200 and RENDR15,
both of which work.</td>
<td class="bad">ruled out</td></tr>
<tr><td><b>Reading frame / wrong product</b></td>
<td>Ligating the 5′ exon at the splice site to the 3′ exon gives a <b>complete 239-residue
GFP, one stop codon</b>, junction <code>…KTRAEV|KFEGDTL…</code>. The junction codon is
built from two exon bases plus one — it is in frame.</td>
<td class="bad">ruled out</td></tr>
</tbody></table>

{sec_rtpcr(rt) if rt else ""}

<h3>Still open — in the order worth testing</h3>
<ol>
<li><b>Does splicing happen at all? Ask the RNA, not the fluorescence.</b><br>
The assay above. Fluorescence has been the only readout so far, which is why "no signal"
is still consistent with four different failures. This is the one experiment that splits
the problem in half, and everything else gets cheaper to interpret once it is done.</li>

<li><b>Is this ribozyme catalytically competent with these exons?</b><br>
Build the same thing in <i>cis</i> — one RNA, exon–ribozyme–exon, no splitting, no guides.
If that does not splice, the fault is in the ribozyme or the exon/IGS junction, and no
amount of sensor engineering helps. Pair it with the dead mutant (G264A) so you can
tell a real band from background. <b>Folding software cannot see catalysis at all</b> —
the dead mutant folds identically to the live one.</li>

<li><b>Are both halves and the target in the same place at the same time?</b><br>
Trans-splicing is a concentration game. Check expression of each half, and that mCherry
mRNA is abundant in the same compartment. A sensor that is predicted to assemble
perfectly still does nothing if the partners never meet.</li>

<li><b>Co-transcriptional folding.</b><br>
Everything on this page is equilibrium folding of naked RNA at 37 °C. In a cell, RNA
folds as it is made, 5′ first, and is coated with proteins. A 400-nt exon emerging
before the ribozyme does could trap a structure the equilibrium model never visits.
This is a known blind spot, not a speculation.</li>

<li><b>The sfGFP split position — lower priority than it looks.</b><br>
SRau50 splits sfGFP after nt 338, inside codon 113; RENDR split after nt 199,
inside codon 67 (the Y66 chromophore). This is <i>not</i> split-GFP
complementation — the protein is made whole by RNA ligation, so the halves never need
to find each other as proteins, and the split position cannot block signal. It only
affects background, and GFP(1–112) is not fluorescent on its own, so even that is
unlikely. Worth changing only if you see high background, not absent signal.</li>
</ol>

<div class="key"><b>If you change one thing, make it the first item.</b> Fluorescence is
currently the only thing that has been measured, so "no signal" is consistent with at
least four different failures. One RT-PCR tells you which half of the problem you are
in, and every subsequent experiment gets cheaper. Whatever you run next, include a construct known to work in your hands in the
same plate — otherwise a negative result cannot be attributed.</div>

<h3>What none of this can tell you</h3>
<ul>
<li><b>Whether the ribozyme splices.</b> Folding sees base pairs, not chemistry. The
catalytically dead G264A mutant scores identically to the working ribozyme on every
number on this page.</li>
<li><b>Pseudoknots.</b> P3 and P7 are pseudoknots; the model cannot represent P3 at all
and P7 only partly. Those are core catalytic helices.</li>
<li><b>Three dimensions.</b> Base pairs are not a fold. Two constructs with identical
secondary structure can have different tertiary architecture and different activity.</li>
<li><b>The cell.</b> No proteins, no ribosomes, no transcription kinetics, no turnover,
no localisation.</li>
<li><b>Two of the comparison constructs are reconstructions</b> (Step 2), and the
ChemBioChem arm-length numbers come from a different target, reporter and cell type.</li>
</ul>
</section>"""




# --------------------------------------------------------------------------- #
# P1, drawn
# --------------------------------------------------------------------------- #
def _nt(x, y, ch, col, tint, w=30, h=26, fs=14.5):
    """One nucleotide, drawn as a lettered box centred on x."""
    return (f'<rect x="{x-w/2:.1f}" y="{y:.1f}" width="{w}" height="{h}" rx="5" '
            f'fill="{tint}" stroke="{col}" stroke-width="1.4"/>'
            f'<text x="{x:.1f}" y="{y+h/2+5.2:.1f}" font-size="{fs}" font-weight="700" '
            f'fill="{INK}" text-anchor="middle" '
            f'font-family="ui-monospace,Menlo,monospace">{ch}</text>')


def _pcol(p):
    return INK2 if p < 0.15 else (WARN if p < 0.7 else S[0])


def _seg(x, y, w, h, role, label="", fs=9.5, rx=4):
    lab, acc, tint = ROLE.get(role, (role, INK2, "#eee"))
    t = (f'<text x="{x+w/2:.0f}" y="{y+h/2+3.5:.0f}" font-size="{fs}" fill="{INK}" '
         f'text-anchor="middle">{E(label)}</text>') if label else ""
    return (f'<g><title>{E(lab)}</title>'
            f'<rect x="{x:.1f}" y="{y:.1f}" width="{w:.1f}" height="{h:.1f}" rx="{rx}" '
            f'fill="{tint}" stroke="{acc}" stroke-width="1.5"/>{t}</g>')


def _rungs(x0, y0, x1, y1, n, color, lw=1.6, pad=0):
    """n evenly spaced base-pair ticks between two parallel bars."""
    out = []
    for k in range(n):
        f = (k + 0.5) / n
        x = x0 + (x1 - x0) * f
        out.append(f'<line x1="{x:.1f}" y1="{y0+pad:.1f}" x2="{x:.1f}" '
                   f'y2="{y1-pad:.1f}" stroke="{color}" stroke-width="{lw}" '
                   f'opacity=".75"/>')
    return "".join(out)


def _scissors(x, y, color=CRIT):
    return (f'<g transform="translate({x:.1f},{y:.1f})">'
            f'<circle cx="-3" cy="5" r="2.6" fill="none" stroke="{color}" stroke-width="1.5"/>'
            f'<circle cx="3" cy="5" r="2.6" fill="none" stroke="{color}" stroke-width="1.5"/>'
            f'<line x1="-3" y1="3" x2="3" y2="-6" stroke="{color}" stroke-width="1.5"/>'
            f'<line x1="3" y1="3" x2="-3" y2="-6" stroke="{color}" stroke-width="1.5"/></g>')


# --------------------------------------------------------------------------- #
# The toehold, drawn base by base
# --------------------------------------------------------------------------- #
def _footprints(lengths=(50, 150, 300)):
    """Where each guide length lands on mCherry.  Cheap: no folding."""
    from sensors import build_srau
    comp = {"A": "U", "U": "A", "G": "C", "C": "G"}
    out, tgt = [], None
    for L in lengths:
        c = build_srau(L)
        tgt = c.target
        f = []
        for half in (c.half_a, c.half_b):
            g = next(s.seq for s in half if s.role == "guide")
            r = "".join(comp[x] for x in reversed(g))
            i = tgt.find(r)
            f.append((i + 1, i + len(r)))
        out.append((L, f[0], f[1]))
    return len(tgt), out


def svg_toehold(d):
    """What the 6-nt toehold is, what it bridges, and whether it is paired.

    Band 1 is drawn in the idiom of Fig. 1A of the 2006 paper: the target mRNA
    as a scaled line across the top with its coordinates, the antisense arms
    below it at the positions they cover, and the construct itself at the
    bottom -- with the toehold standing vertically, bridging the gap.
    """
    topA = d["linkerA"]                       # 5'->3' on Half A
    botB = d["linkerB"][::-1]                 # the partner under each, 3'->5' on Half B
    off = [z["p"] for z in d["OFF"]["toehold"]]
    on = [z["p"] for z in d["ON"]["toehold"]]
    NT, FP = _footprints()
    CA, CB = S[0], S[3]

    W, H = 900, 700
    def xN(n):                                # nucleotide -> x, to scale
        return 92 + (n - 1) / (NT - 1) * 688

    s = [f'<svg viewBox="0 0 {W} {H}" width="100%" role="img" '
         f'aria-label="A map of mCherry mRNA with the guide footprints below it and '
         f'the sensor construct at the bottom. The 6-nt toehold stands vertically '
         f'between the two halves, directly under the 5-nt gap between the two '
         f'footprints.">']
    s.append(f'<text x="0" y="16" font-size="13" font-weight="700" fill="{INK}">'
             f'The toehold — the only piece of Half A that touches Half B directly</text>')
    s.append(f'<text x="0" y="34" font-size="11.5" fill="{INK2}">It never touches '
             f'mCherry. Its job is to close the 5-nt gap between the two guide '
             f'footprints, so the exon end is delivered right next to the IGS.</text>')
    s.append(f'<text x="0" y="52" font-size="10.5" fill="{INK2}">Laid out like Fig. 1A '
             f'of the 2006 paper: target on top, guides underneath at the positions '
             f'they cover, the construct at the bottom — toehold standing upright.</text>')

    # ---- the target ------------------------------------------------------- #
    yT = 112
    (_, (a0, a1), (b0, b1)) = FP[0]
    s.append(f'<rect x="760" y="66" width="128" height="22" rx="4" fill="none" '
             f'stroke="{INK}" stroke-width="1.2"/>')
    s.append(f'<text x="824" y="81" font-size="11" font-weight="700" fill="{INK}" '
             f'text-anchor="middle">mCherry mRNA</text>')
    s.append(f'<circle cx="62" cy="{yT}" r="5" fill="{INK}"/>')
    s.append(f'<line x1="62" y1="{yT}" x2="792" y2="{yT}" stroke="{INK}" '
             f'stroke-width="2.6"/>')
    s.append(f'<text x="796" y="{yT+4}" font-size="11" fill="{INK}" '
             f'font-family="ui-monospace,Menlo,monospace">AAAAA</text>')
    s.append(f'<text x="{xN(1):.0f}" y="{yT+17}" font-size="10.5" fill="{INK}" '
             f'text-anchor="middle" font-weight="700">AUG</text>')
    for n in (1, FP[2][1][0], FP[1][1][0], a0):
        s.append(f'<line x1="{xN(n):.1f}" y1="{yT-6}" x2="{xN(n):.1f}" y2="{yT+6}" '
                 f'stroke="{INK}" stroke-width="1.2"/>')
    for n in (FP[0][2][1], FP[1][2][1], FP[2][2][1]):
        s.append(f'<line x1="{xN(n):.1f}" y1="{yT-6}" x2="{xN(n):.1f}" y2="{yT+6}" '
                 f'stroke="{INK}" stroke-width="1.2"/>')
    for n in (a1, b0):
        s.append(f'<line x1="{xN(n):.1f}" y1="{yT-6}" x2="{xN(n):.1f}" y2="{yT+6}" '
                 f'stroke="{INK}" stroke-width="1.2"/>')
    lab = [(FP[2][1][0], "mid"), (FP[1][1][0], "mid"), (a0, "mid"),
           (FP[0][2][1], "mid"), (FP[1][2][1], "mid"), (FP[2][2][1], "mid")]
    for n, _ in lab:
        s.append(f'<text x="{xN(n):.1f}" y="{yT-11}" font-size="9.5" fill="{INK}" '
                 f'text-anchor="middle">{n}</text>')
    s.append(f'<text x="{xN(a1)-7:.1f}" y="{yT-11}" font-size="9.5" fill="{INK}" '
             f'text-anchor="end">{a1}</text>')
    s.append(f'<text x="{xN(b0)+7:.1f}" y="{yT-11}" font-size="9.5" fill="{INK}" '
             f'text-anchor="start">{b0}</text>')
    xg = (xN(a1) + xN(b0)) / 2
    s.append(f'<text x="{xg:.1f}" y="{yT-30}" font-size="10" fill="{CRIT}" '
             f'text-anchor="middle" font-weight="700">5-nt gap</text>')
    s.append(f'<line x1="{xg:.1f}" y1="{yT-26}" x2="{xg:.1f}" y2="{yT-16}" '
             f'stroke="{CRIT}" stroke-width="1.2"/>')

    # ---- the guides, one lane per length ---------------------------------- #
    s.append(f'<text x="0" y="{yT+34}" font-size="10" fill="{INK2}">guides, to '
             f'scale — both run 3′→5′, left to right</text>')
    lanes = {}
    for i, (L, (p0, p1), (q0, q1)) in enumerate(FP):
        y = yT + 50 + i * 34
        lanes[L] = y
        s.append(f'<text x="0" y="{y+4}" font-size="10.5" fill="{INK2}">{L} nt</text>')
        for j, (u, v) in enumerate(((p0, p1), (q0, q1))):
            s.append(f'<line x1="{xN(u):.1f}" y1="{y}" x2="{xN(v):.1f}" y2="{y}" '
                     f'stroke="{INK}" stroke-width="2.4"/>')
            # only the outer end of each arm is labelled: the two inner ends are
            # 6 px apart at this scale and would collide.
            if j == 0:
                s.append(f'<text x="{xN(u)-4:.1f}" y="{y+3.5}" font-size="9.5" '
                         f'fill="{INK2}" text-anchor="end" '
                         f'font-family="ui-monospace,Menlo,monospace">3′</text>')
            else:
                s.append(f'<text x="{xN(v)+4:.1f}" y="{y+3.5}" font-size="9.5" '
                         f'fill="{INK2}" text-anchor="start" '
                         f'font-family="ui-monospace,Menlo,monospace">5′</text>')
    s.append(f'<text x="{xN(FP[0][2][1])+28:.0f}" y="{lanes[FP[0][0]]+4}" '
             f'font-size="10" fill="{CRIT}" font-weight="700">← the sensor Nina '
             f'built</text>')
    s.append(f'<text x="{xN(FP[2][2][1])+28:.0f}" y="{lanes[FP[2][0]]+4}" '
             f'font-size="10" fill="{INK2}">longest tested</text>')
    s.append(f'<text x="{(xN(FP[0][1][0])+xN(FP[0][1][1]))/2:.0f}" '
             f'y="{lanes[FP[0][0]]-10}" font-size="10" fill="{S[1]}" '
             f'font-weight="700" text-anchor="middle">guide A</text>')
    s.append(f'<text x="{(xN(FP[0][2][0])+xN(FP[0][2][1]))/2:.0f}" '
             f'y="{lanes[FP[0][0]]-10}" font-size="10" fill="{S[1]}" '
             f'font-weight="700" text-anchor="middle">guide B</text>')

    # ---- the construct, with the toehold standing up ---------------------- #
    yC, cw, ch = 430, 26, 21
    yTop = yC - 48 - 6 * ch                    # top letter's top edge
    s.append(f'<line x1="{xg:.1f}" y1="{yT+8}" x2="{xg:.1f}" y2="{yTop-16:.1f}" '
             f'stroke="{CRIT}" stroke-width="1" stroke-dasharray="3 4" opacity=".6"/>')
    xA, xB = xg - 17, xg + 17
    for k in range(6):
        y = yC - 48 - (k + 1) * ch
        s.append(_nt(xA, y, topA[k], S[2], "#cdf5ec", w=cw, h=ch, fs=12))
        s.append(_nt(xB, y, botB[k], S[2], "#cdf5ec", w=cw, h=ch, fs=12))
        s.append(f'<line x1="{xA+cw/2:.1f}" y1="{y+ch/2:.1f}" x2="{xB-cw/2:.1f}" '
                 f'y2="{y+ch/2:.1f}" stroke="{INK2}" stroke-width="1.8" opacity=".6"/>')
    s.append(f'<text x="{xB+28:.0f}" y="{yC-48-3*ch+4:.0f}" font-size="10.5" '
             f'fill="{S[2]}" font-weight="700">6 bp — the whole of the</text>')
    s.append(f'<text x="{xB+28:.0f}" y="{yC-48-3*ch+18:.0f}" font-size="10.5" '
             f'fill="{S[2]}" font-weight="700">Half A ↔ Half B contact</text>')
    for x, t, y, anc, col in ((xA-cw/2-5, "5′", yC-48-ch+14, "end", CA),
                              (xA-cw/2-5, "3′", yTop+14, "end", CA),
                              (xB+cw/2+5, "3′", yC-48-ch+14, "start", CB),
                              (xB+cw/2+5, "5′", yTop+14, "start", CB)):
        s.append(f'<text x="{x:.1f}" y="{y:.0f}" font-size="9.5" fill="{col}" '
                 f'text-anchor="{anc}" font-weight="700" '
                 f'font-family="ui-monospace,Menlo,monospace">{t}</text>')

    # the guides leave the top of each riser and run up to the footprints
    s.append(f'<path d="M{xA:.1f} {yTop} C {xA:.1f} {yTop-18}, {xN(a1)-2:.1f} '
             f'{yTop-14}, {xN(a1):.1f} {lanes[FP[2][0]]+8:.0f}" fill="none" '
             f'stroke="{S[1]}" stroke-width="2"/>')
    s.append(f'<path d="M{xB:.1f} {yTop} C {xB:.1f} {yTop-18}, {xN(b0)+2:.1f} '
             f'{yTop-14}, {xN(b0):.1f} {lanes[FP[2][0]]+8:.0f}" fill="none" '
             f'stroke="{S[1]}" stroke-width="2"/>')

    # the tails leave the bottom of each riser
    s.append(f'<path d="M{xA:.1f} {yC-48} L{xA:.1f} {yC-13} L{xA-14:.1f} {yC-13}" '
             f'fill="none" stroke="{CA}" stroke-width="2.4"/>')
    s.append(f'<path d="M{xB:.1f} {yC-48} L{xB:.1f} {yC-13} L{xB+14:.1f} {yC-13}" '
             f'fill="none" stroke="{CB}" stroke-width="2.4"/>')
    s.append(_seg(150, yC - 26, 244, 26, "reporter5", "sfGFP 5′ exon, 338 nt"))
    s.append(f'<line x1="394" y1="{yC-13}" x2="{xA-14:.1f}" y2="{yC-13}" '
             f'stroke="{CA}" stroke-width="2.4"/>')
    s.append(f'<line x1="394" y1="{yC}" x2="394" y2="{yC+6}" stroke="{CRIT}" '
             f'stroke-width="1.6"/>')
    s.append(_scissors(406, yC + 12))
    s.append(f'<text x="416" y="{yC+18}" font-size="9.5" fill="{CRIT}" '
             f'text-anchor="start" font-weight="700">splice site</text>')
    s.append(f'<line x1="{xB+14:.1f}" y1="{yC-13}" x2="474" y2="{yC-13}" '
             f'stroke="{CB}" stroke-width="2.4"/>')
    s.append(_seg(474, yC - 26, 40, 26, "igs", "IGS"))
    s.append(_seg(514, yC - 26, 148, 26, "rz3", "ribozyme, 388 nt"))
    s.append(_seg(662, yC - 26, 160, 26, "reporter3", "sfGFP 3′ exon, 392 nt"))
    s.append(f'<text x="250" y="{yC+18}" font-size="11" fill="{CA}" '
             f'text-anchor="middle" font-weight="700">Half A</text>')
    s.append(f'<text x="680" y="{yC+18}" font-size="11" fill="{CB}" '
             f'text-anchor="middle" font-weight="700">Half B</text>')
    s.append(f'<text x="0" y="{yC+18}" font-size="10" fill="{INK2}">the sensor</text>')

    # ---- band 2: the six pairs, and whether they are made ------------------ #
    x0, dx, yA2 = 300, 52, yC + 68
    s.append(f'<line x1="0" y1="{yA2-20}" x2="{W}" y2="{yA2-20}" stroke="{GRID}" '
             f'stroke-width="1"/>')
    s.append(f'<text x="0" y="{yA2-4}" font-size="11" font-weight="700" fill="{INK}">'
             f'Are those six pairs actually made?</text>')
    yA2 += 16
    s.append(f'<text x="0" y="{yA2+18}" font-size="10.5" fill="{INK2}">Half A</text>')
    s.append(f'<text x="0" y="{yA2+32}" font-size="9.5" fill="{INK2}">3′ end of toehold</text>')
    s.append(f'<text x="0" y="{yA2+96}" font-size="10.5" fill="{INK2}">Half B</text>')
    s.append(f'<text x="0" y="{yA2+110}" font-size="9.5" fill="{INK2}">read 3′→5′</text>')
    s.append(f'<text x="{x0-36}" y="{yA2+18}" font-size="12.5" fill="{INK2}" '
             f'font-family="ui-monospace,Menlo,monospace">5′</text>')
    s.append(f'<text x="{x0-36}" y="{yA2+96}" font-size="12.5" fill="{INK2}" '
             f'font-family="ui-monospace,Menlo,monospace">3′</text>')
    for k in range(6):
        x = x0 + k * dx
        s.append(_nt(x, yA2, topA[k], S[2], "#cdf5ec"))
        s.append(_nt(x, yA2 + 68, botB[k], S[2], "#cdf5ec"))
        s.append(f'<line x1="{x}" y1="{yA2+28}" x2="{x}" y2="{yA2+66}" stroke="{INK2}" '
                 f'stroke-width="2.2" opacity=".55"/>')
    s.append(f'<text x="{x0+5*dx+44}" y="{yA2+54}" font-size="10.5" fill="{INK2}">'
             f'six Watson–Crick pairs</text>')
    for row, (lab2, vals, tint) in enumerate((
            ("no mCherry", off, "#f7f8f9"), ("with mCherry", on, "#eef5fe"))):
        y = yA2 + 108 + row * 30
        s.append(f'<rect x="{x0-dx/2-4}" y="{y}" width="{6*dx+8}" height="24" rx="5" '
                 f'fill="{tint}"/>')
        s.append(f'<text x="{x0-dx/2-14}" y="{y+16}" font-size="10.5" fill="{INK2}" '
                 f'text-anchor="end">{lab2}</text>')
        for k, p in enumerate(vals):
            s.append(f'<text x="{x0+k*dx}" y="{y+16}" font-size="11" '
                     f'font-weight="700" fill="{_pcol(p)}" text-anchor="middle" '
                     f'font-family="ui-monospace,Menlo,monospace">{p:.2f}</text>')
    s.append(f'<text x="{x0+5*dx+44}" y="{yA2+124}" font-size="10" fill="{INK2}">'
             f'all six stuck elsewhere →</text>')
    s.append(f'<text x="{x0+5*dx+44}" y="{yA2+154}" font-size="10" fill="{S[0]}">'
             f'clamped; only the last pair frays</text>')
    s.append("</svg>")
    return "".join(s)


# --------------------------------------------------------------------------- #
# P1: the same six bases, two possible partners
# --------------------------------------------------------------------------- #
def svg_p1_choice(d):
    exon = d["exon5"]                 # GAGGU, 5'->3', last base = the splice site
    igs = d["igs5"][::-1]             # partner under each exon base, 3'->5'
    # the decoy: the same bases paired back inside Half A (measured, not assumed)
    decoy = [z.get("base", "?") for z in d["OFF"]["decoy"]]
    NB = len(exon)
    dec_on = [z["p"] for z in d["ON"]["decoy"]]
    dec_off = [z["p"] for z in d["OFF"]["decoy"]]
    p1_on = [z["p"] for z in d["ON"]["p1"]]
    p1_off = [z["p"] for z in d["OFF"]["p1"]]
    W, H = 900, 376
    s = [f'<svg viewBox="0 0 {W} {H}" width="100%" role="img" '
         f'aria-label="The same six exon bases have two possible partners: a decoy helix '
         f'inside Half A, which wins without mCherry, and Half B’s IGS, which forms P1 '
         f'and wins with mCherry.">']
    s.append(f'<text x="0" y="16" font-size="13" font-weight="700" fill="{INK}">'
             f'P1 — the same six bases, two possible partners</text>')
    s.append(f'<text x="0" y="34" font-size="11.5" fill="{INK2}">The 3′ end of the sfGFP '
             f'exon can pair with Half B’s IGS — that helix is P1 — or with a '
             f'look-alike stretch 140 nt back inside Half A. Only one can happen at a time.</text>')

    def panel(ox, title, sub, partner, rows, col, tint, cut, verdict, vcol, vtint,
              foot, bulge=None):
        g = [f'<rect x="{ox}" y="54" width="420" height="304" rx="8" fill="#ffffff" '
             f'stroke="{col}" stroke-width="1.6"/>']
        g.append(f'<text x="{ox+16}" y="78" font-size="12" font-weight="700" fill="{col}">'
                 f'{title}</text>')
        g.append(f'<text x="{ox+16}" y="95" font-size="10.5" fill="{INK2}">{sub}</text>')
        x0, dx, yT = ox + 104, 48, 116
        g.append(f'<text x="{ox+16}" y="{yT+18}" font-size="10" fill="{INK2}">exon 5′→3′</text>')
        g.append(f'<text x="{ox+16}" y="{yT+96}" font-size="10" fill="{INK2}">partner 3′→5′</text>')
        for k in range(NB):
            x = x0 + k * dx
            last = k == NB - 1
            g.append(_nt(x, yT, exon[k], CRIT if last else S[0],
                         "#fdeaea" if last else "#dbeafe"))
            g.append(_nt(x, yT + 78, partner[k], CRIT if last else col,
                         "#fdeaea" if last else tint))
            if last and cut:
                g.append(f'<circle cx="{x}" cy="{yT+53}" r="4.2" fill="{CRIT}"/>')
            else:
                g.append(f'<line x1="{x}" y1="{yT+28}" x2="{x}" y2="{yT+76}" '
                         f'stroke="{INK2}" stroke-width="2.2" opacity=".55"/>')
        if bulge is not None:
            bx = x0 + 0.5 * dx
            g.append(_nt(bx, yT + 104, bulge, col, tint, 24, 20, 11.5))
            g.append(f'<path d="M{x0+13} {yT+95} C {bx-6} {yT+112}, {bx+6} {yT+112}, '
                     f'{x0+dx-13} {yT+95}" fill="none" stroke="{col}" stroke-width="1.3"/>')
            g.append(f'<text x="{bx+22}" y="{yT+118}" font-size="8.5" fill="{INK2}">'
                     f'bulged out</text>')
        if cut:
            xl = x0 + (NB - 1) * dx
            g.append(_scissors(xl + 28, yT + 44))
            g.append(f'<text x="{xl+30}" y="{yT+72}" font-size="9" fill="{CRIT}" '
                     f'text-anchor="middle" font-weight="700">cut</text>')
        g.append(f'<text x="{ox+404}" y="{yT+142}" font-size="9.5" fill="{CRIT}" '
                 f'text-anchor="end">{foot}</text>')
        for r, (lab, vals, bg) in enumerate(rows):
            y = yT + 152 + r * 28
            g.append(f'<rect x="{x0-dx/2-4}" y="{y}" width="{NB*dx+8}" height="22" rx="5" '
                     f'fill="{bg}"/>')
            g.append(f'<text x="{x0-dx/2-12}" y="{y+15}" font-size="10" fill="{INK2}" '
                     f'text-anchor="end">{lab}</text>')
            for k, p in enumerate(vals):
                g.append(f'<text x="{x0+k*dx}" y="{y+15}" font-size="10.5" '
                         f'font-weight="700" fill="{_pcol(p)}" text-anchor="middle" '
                         f'font-family="ui-monospace,Menlo,monospace">{p:.2f}</text>')
        g.append(f'<rect x="{ox+16}" y="{yT+212}" width="388" height="28" rx="6" '
                 f'fill="{vtint}"/>')
        g.append(f'<text x="{ox+28}" y="{yT+231}" font-size="11" font-weight="700" '
                 f'fill="{vcol}">{verdict}</text>')
        return "".join(g)

    s.append(panel(0, "Partner 1 — a decoy inside Half A",
                   "a look-alike stretch ~140 nt back in the sfGFP exon",
                   decoy,
                   [("no mCherry", dec_off, "#fdeaea"), ("with mCherry", dec_on, "#f7f8f9")],
                   S[7], "#fdeaea", False,
                   "wins when mCherry is absent — and it is the stronger helix",
                   CRIT, "#fdeaea",
                   "a full A·U on the splice site, not a wobble"))
    s.append(panel(480, "Partner 2 — Half B’s IGS  =  this is P1",
                   "the productive helix: it puts the cut site in the active site",
                   list(igs),
                   [("no mCherry", p1_off, "#f7f8f9"), ("with mCherry", p1_on, "#eef5fe")],
                   S[3], "#fdefc9", True,
                   "wins when mCherry is present — on proximity, not strength",
                   S[0], "#eef5fe",
                   "G·U wobble, exactly on the cut site"))
    s.append(f'<path d="M424 200 L470 200" stroke="{INK2}" stroke-width="1.5" '
             f'stroke-dasharray="3 3"/>')
    s.append(f'<text x="447" y="192" font-size="15" fill="{INK2}" text-anchor="middle">'
             f'vs</text>')
    s.append("</svg>")
    return "".join(s)


def _duplex(x, y, w, n, top, bot, p, label, sub="paired", rung=INK2):
    """A short duplex: two stacked bars with n rungs, and its pairing number."""
    (rt, tl), (rb, bl) = top, bot
    g = [f'<text x="{x}" y="{y-6}" font-size="10.5" fill="{INK}" font-weight="700">'
         f'{label}</text>']
    g.append(_seg(x, y, w, 18, rt, tl, 9))
    g.append(_seg(x, y + 40, w, 18, rb, bl, 9))
    for k in range(n):
        xx = x + 6 + (w - 12) * (k + 0.5) / n
        g.append(f'<line x1="{xx:.1f}" y1="{y+18}" x2="{xx:.1f}" y2="{y+40}" '
                 f'stroke="{rung}" stroke-width="2" opacity=".65"/>')
    g.append(f'<text x="{x+w+10}" y="{y+34}" font-size="13" font-weight="700" '
             f'fill="{_pcol(p)}" font-family="ui-monospace,Menlo,monospace">{p:.2f}</text>')
    g.append(f'<text x="{x+w+58}" y="{y+34}" font-size="9" fill="{INK2}">{sub}</text>')
    return "".join(g)


def svg_p1_off(d):
    """OFF: both designed helices lose to a partner inside Half A."""
    W, H = 470, 352
    dec = float(np.mean([z["best_p"] for z in d["OFF"]["alt_exon"]]))
    toe4 = float(np.mean([z["best_p"] for z in d["OFF"]["alt_linker"][:4]]))
    s = [f'<svg viewBox="0 0 {W} {H}" width="100%" role="img" '
         f'aria-label="Without mCherry both designed helices lose: the toehold pairs the '
         f'start of guide A and the P1 bases pair a decoy inside the exon.">']
    s.append(f'<text x="0" y="15" font-size="13" font-weight="700" fill="{INK}">'
             f'OFF — no mCherry</text>')
    s.append(f'<text x="0" y="33" font-size="10.5" fill="{INK2}">'
             f'Neither designed helix forms. Both lose to a closer partner inside Half A.</text>')
    s.append(_duplex(0, 72, 230, len(d["OFF"]["p1"]),
                     ("reporter5", "the exon’s last 6 bases"),
                     ("reporter5", "a look-alike ~140 nt back"), dec,
                     "P1 — instead it pairs a decoy",
                     "paired — wrong partner", S[7]))
    s.append(_scissors(458, 56))
    s.append(f'<text x="442" y="64" font-size="9" fill="{CRIT}" text-anchor="end">'
             f'splice site · 94% buried</text>')
    s.append(_duplex(0, 178, 230, 4,
                     ("linker", "toehold on Half A"),
                     ("guide", "start of guide A, 2 nt away"), toe4,
                     "the toehold — 4 of its 6 bases fold back",
                     "paired — wrong partner", S[2]))
    s.append(f'<text x="0" y="266" font-size="10.5" fill="{INK}" font-weight="700">'
             f'Half B</text>')
    s.append(_seg(0, 274, 110, 18, "linker", "toehold", 9))
    s.append(_seg(116, 274, 60, 18, "igs", "IGS", 9))
    s.append(f'<text x="186" y="287" font-size="10" fill="{INK2}">'
             f'both free — nothing within reach to grab</text>')
    s.append(f'<rect x="0" y="296" width="{W}" height="52" rx="6" fill="#f7f8f9"/>')
    s.append(f'<text x="12" y="313" font-size="10.5" fill="{INK}" font-weight="700">'
             f'the designed helices: toehold 0.00 · P1 0.00</text>')
    s.append(f'<text x="12" y="327" font-size="10" fill="{INK2}">'
             f'what you see above is what formed instead</text>')
    s.append(f'<text x="12" y="341" font-size="10" fill="{GOOD}">'
             f'this is the OFF state you want — and the model says you have it</text>')
    s.append("</svg>")
    return "".join(s)


def svg_p1_on(d):
    """ON: mCherry docks both guides, the toehold clamps, P1 closes."""
    W, H = 470, 352
    p1 = float(np.mean([z["p"] for z in d["ON"]["p1"]]))
    toe = float(np.mean([z["p"] for z in d["ON"]["toehold"]]))
    s = [f'<svg viewBox="0 0 {W} {H}" width="100%" role="img" '
         f'aria-label="With mCherry both guides dock, the toehold clamps across the 5-nt '
         f'gap and P1 closes on the IGS.">']
    s.append(f'<text x="0" y="15" font-size="13" font-weight="700" fill="{S[0]}">'
             f'ON — mCherry present</text>')
    s.append(f'<text x="0" y="33" font-size="10.5" fill="{INK2}">'
             f'The same four pieces, now paired the way they were designed to be.</text>')
    s.append(_duplex(0, 72, 230, len(d["ON"]["p1"]),
                     ("reporter5", "the exon’s last 6 bases"),
                     ("igs", "the IGS on Half B"), p1,
                     "P1 — closed", "paired", S[3]))
    s.append(_scissors(458, 56))
    s.append(f'<text x="442" y="64" font-size="9" fill="{CRIT}" text-anchor="end">'
             f'splice site · in the active site</text>')
    s.append(_duplex(0, 178, 230, 6,
                     ("linker", "toehold on Half A"),
                     ("linker", "toehold on Half B"), toe,
                     "the toehold — clamped", "paired", S[2]))
    s.append(f'<text x="0" y="266" font-size="10.5" fill="{INK}" font-weight="700">'
             f'and both guides are on mCherry</text>')
    s.append(_seg(0, 274, 150, 18, "guide", "guide A", 9))
    s.append(_seg(156, 274, 150, 18, "guide", "guide B", 9))
    s.append(f'<text x="316" y="287" font-size="13" font-weight="700" fill="{S[0]}" '
             f'font-family="ui-monospace,Menlo,monospace">1.00</text>')
    s.append(f'<text x="364" y="287" font-size="9" fill="{INK2}">paired, both</text>')
    s.append(f'<rect x="0" y="296" width="{W}" height="52" rx="6" fill="#eef5fe"/>')
    s.append(f'<text x="12" y="313" font-size="10.5" fill="{S[0]}" font-weight="700">'
             f'the designed helices: toehold {toe:.2f} · P1 {p1:.2f}</text>')
    s.append(f'<text x="12" y="327" font-size="10" fill="{INK2}">'
             f'every designed pair is made; only the toehold’s last pair frays</text>')
    s.append(f'<text x="12" y="341" font-size="10" fill="{GOOD}">'
             f'this is the ON state you want — and the model says you have it too</text>')
    s.append("</svg>")
    return "".join(s)


def p1_visual(d):
    return f"""
<div class="cmp" style="grid-template-columns:1fr 1fr">
  <div class="card">{svg_p1_off(d)}</div>
  <div class="card" style="border-color:{S[0]}">{svg_p1_on(d)}</div>
</div>
<div class="card" style="margin-top:18px">{svg_toehold(d)}</div>
<div class="card" style="margin-top:18px">{svg_p1_choice(d)}</div>
"""


def p1_math():
    return """<details style="margin-top:14px"><summary>Where the numbers under each base pair come from</summary>
<p class="m">They all come out of <b>ViennaRNA 2.8.0</b>, the same way, in three steps:</p>
<ol class="m">
<li>The three molecules are folded <b>as one complex</b> — <span class="mono">Half A &amp;
mCherry &amp; Half B</span> — at 37 °C with the Turner 2004 energy rules
(<span class="mono">RNA.fold_compound</span>, dangling ends on).</li>
<li><span class="mono">mfe()</span> gives the single best structure; that energy is then
used to rescale the Boltzmann factors
(<span class="mono">exp_params_rescale</span>) so the next step does not overflow on a
1,200-nt complex.</li>
<li><span class="mono">pf()</span> sums over <b>every</b> structure the complex could
adopt, weighting each by e<sup>−ΔG/RT</sup>. <span class="mono">bpp()</span> then reads
out, for each pair of positions <i>i,j</i>, the share of that total which comes from
structures where <i>i</i> is paired to <i>j</i>.</li>
</ol>
<p class="m">So <b>0.98 means: in 98% of the molecules at equilibrium, those two bases are
paired to each other.</b> It is a population fraction, not a confidence or a score.</p>
<p class="m">For a helix (P1, the toehold) the pairs are <b>not</b> taken from the folded
structure — they are located in the sequence first, by walking out from the splice site
and checking which bases can legally pair, and the probability of each of those
<i>designed</i> pairs is then looked up. The single figure quoted as "P1 = 1.00" or
"toehold = 0.00" is the mean over the 5 (or 6) designed pairs. Looking up designed pairs
rather than reading off the fold is what makes "the helix did not form" a measurable
statement instead of an absence.</p>
<p class="m">Two caveats worth keeping in mind. The model is <b>nested</b>: pairs cannot
cross, so the strand order matters and some real arrangements are not representable at
all (Step 6). And it is an <b>equilibrium</b> model with no ribosomes, no helicases and
no co-transcriptional folding — it says which structures are favourable, not which ones
the cell actually reaches.</p>
</details>"""



# --------------------------------------------------------------------------- #
# The diagnostic RT-PCR
# --------------------------------------------------------------------------- #
def svg_rtpcr(r):
    W, H = 900, 250
    amp = r["spliced"]["amplicon_nt"]
    s = [f'<svg viewBox="0 0 {W} {H}" width="100%" role="img" '
         f'aria-label="The primer pair spans two separate molecules when unspliced, so '
         f'it gives no product; after splicing both sites are on one mRNA and it gives '
         f'a {amp} bp band.">']

    def arrow(x, y, w, color, flip=False):
        d = (f'M{x+w} {y} L{x+8} {y} L{x+8} {y-4} L{x} {y+3} L{x+8} {y+10} L{x+8} {y+6} '
             f'L{x+w} {y+6} Z') if flip else \
            (f'M{x} {y} L{x+w-8} {y} L{x+w-8} {y-4} L{x+w} {y+3} L{x+w-8} {y+10} '
             f'L{x+w-8} {y+6} L{x} {y+6} Z')
        return f'<path d="{d}" fill="{color}"/>'

    # --- unspliced ---
    s.append(f'<text x="0" y="16" font-size="12.5" font-weight="700" fill="{INK}">'
             f'If it did NOT splice — two separate molecules</text>')
    s.append(_seg(0, 34, 250, 22, "reporter5", "sfGFP 5′ exon"))
    s.append(_seg(250, 34, 18, 22, "linker", ""))
    s.append(_seg(268, 34, 90, 22, "guide", "guide A"))
    s.append(arrow(150, 26, 54, S[7]))
    s.append(f'<text x="177" y="22" font-size="9" fill="{S[7]}" text-anchor="middle" '
             f'font-weight="700">F</text>')
    s.append(f'<text x="366" y="50" font-size="11" fill="{INK2}">Half A</text>')
    s.append(_seg(470, 34, 70, 22, "guide", "guide B"))
    s.append(_seg(540, 34, 16, 22, "linker", ""))
    s.append(_seg(556, 34, 26, 22, "igs", ""))
    s.append(_seg(582, 34, 130, 22, "rz3", "ribozyme"))
    s.append(_seg(712, 34, 150, 22, "reporter3", "sfGFP 3′ exon"))
    s.append(arrow(770, 26, 54, S[7], flip=True))
    s.append(f'<text x="797" y="22" font-size="9" fill="{S[7]}" text-anchor="middle" '
             f'font-weight="700">R</text>')
    s.append(f'<text x="870" y="50" font-size="11" fill="{INK2}">Half B</text>')
    s.append(f'<path d="M210 76 L760 76" stroke="{CRIT}" stroke-width="1.6" '
             f'stroke-dasharray="6 5"/>')
    s.append(f'<circle cx="485" cy="76" r="11" fill="#fdeaea" stroke="{CRIT}" '
             f'stroke-width="1.6"/>')
    s.append(f'<text x="485" y="80.5" font-size="12" fill="{CRIT}" text-anchor="middle" '
             f'font-weight="700">✕</text>')
    s.append(f'<text x="485" y="100" font-size="11" fill="{CRIT}" text-anchor="middle" '
             f'font-weight="700">no product — the primers are on different RNAs</text>')

    # --- spliced ---
    s.append(f'<text x="0" y="148" font-size="12.5" font-weight="700" fill="{S[0]}">'
             f'If it DID splice — one continuous mRNA</text>')
    s.append(_seg(120, 166, 300, 22, "reporter5", "sfGFP 5′ exon"))
    s.append(_seg(420, 166, 360, 22, "reporter3", "sfGFP 3′ exon"))
    s.append(f'<line x1="420" y1="160" x2="420" y2="194" stroke="{INK}" stroke-width="2"/>')
    s.append(f'<text x="420" y="156" font-size="10" fill="{INK}" text-anchor="middle" '
             f'font-weight="700">junction</text>')
    s.append(arrow(246, 158, 54, S[7]))
    s.append(f'<text x="273" y="154" font-size="9" fill="{S[7]}" text-anchor="middle" '
             f'font-weight="700">F</text>')
    s.append(arrow(546, 158, 54, S[7], flip=True))
    s.append(f'<text x="573" y="154" font-size="9" fill="{S[7]}" text-anchor="middle" '
             f'font-weight="700">R</text>')
    s.append(f'<path d="M246 208 L600 208" stroke="{S[6]}" stroke-width="2"/>')
    s.append(f'<path d="M246 203 L246 213 M600 203 L600 213" stroke="{S[6]}" '
             f'stroke-width="2"/>')
    s.append(f'<text x="423" y="228" font-size="12" fill="{S[6]}" text-anchor="middle" '
             f'font-weight="700">one band, {amp} bp — sequence it to confirm</text>')
    s.append(f'<text x="0" y="244" font-size="10" fill="{INK2}">'
             f'Drawn to scale within each row; the two rows are not to the same scale.</text>')
    s.append("</svg>")
    return "".join(s)


def sec_rtpcr(r):
    sp = r["spliced"]
    a, b = r["halfA_present"], r["halfB_present"]
    j = sp["junction_30"]
    return f"""
<h3>The assay, spelled out</h3>
<p>The architecture does the work for you. Before splicing, the sfGFP 5′ exon and the
sfGFP 3′ exon are on <b>two different RNA molecules</b>, so a forward primer in one and a
reverse primer in the other cannot make anything. After splicing they are on
<b>one</b> molecule. No probe, no junction-spanning primer, no quantitation — a band or
no band.</p>
<div class="card">{svg_rtpcr(r)}</div>

<table class="t" style="margin-top:18px"><thead><tr><th>primer</th>
<th>sequence 5′→3′</th><th class="num">nt</th><th class="num">Tm</th>
<th>sits in</th></tr></thead><tbody>
<tr><td><b>F</b> — diagnostic</td><td><code>{sp['fwd']}</code></td>
<td class="num">{len(sp['fwd'])}</td><td class="num">{sp['fwd_tm']} °C</td>
<td>sfGFP 5′ exon (Half A)</td></tr>
<tr><td><b>R</b> — diagnostic</td><td><code>{sp['rev']}</code></td>
<td class="num">{len(sp['rev'])}</td><td class="num">{sp['rev_tm']} °C</td>
<td>sfGFP 3′ exon (Half B)</td></tr>
<tr class="hi"><td colspan="5"><b>Product only from spliced mRNA: {sp['amplicon_nt']} bp</b>,
with the junction {sp['junction_at']} bp in — far enough from either end to read cleanly
by Sanger.</td></tr>
<tr><td>F — Half A present</td><td><code>{a['fwd']}</code></td><td class="num">{len(a['fwd'])}</td>
<td class="num">{a['fwd_tm']} °C</td><td rowspan="2">both inside the sfGFP 5′ exon →
{a['amplicon_nt']} bp</td></tr>
<tr><td>R — Half A present</td><td><code>{a['rev']}</code></td><td class="num">{len(a['rev'])}</td>
<td class="num">{a['rev_tm']} °C</td></tr>
<tr><td>F — Half B present</td><td><code>{b['fwd']}</code></td><td class="num">{len(b['fwd'])}</td>
<td class="num">{b['fwd_tm']} °C</td><td rowspan="2">both inside the ribozyme →
{b['amplicon_nt']} bp</td></tr>
<tr><td>R — Half B present</td><td><code>{b['rev']}</code></td><td class="num">{len(b['rev'])}</td>
<td class="num">{b['rev_tm']} °C</td></tr>
</tbody></table>
<p class="note">Tm by nearest-neighbour (SantaLucia 1998) at 50 mM Na⁺, 250 nM primer —
all four pairs within 0.5 °C of each other, so one annealing temperature works for the
whole plate. Each diagnostic primer site occurs <b>exactly once</b> across both halves,
checked against the real sequences.</p>

<details><summary>the expected junction sequence, for checking the Sanger read</summary>
<div class="seqwrap"><pre class="seq">    <span class="r r-reporter5">{j[:30]}</span><span class="r r-reporter3">{j[30:]}</span>
    <span style="color:{INK2}">{'^'*30}|{'^'*29}</span>
    <span style="color:{INK2}">sfGFP 5′ exon, ends at the splice site   sfGFP 3′ exon</span></pre></div>
<p>The last base before the junction is the <b>U</b> of the G·U wobble (read as <b>T</b> in
the cDNA). If the read runs straight from one exon into the other with nothing in
between, the ribozyme spliced correctly.</p></details>

<h3>How to read the result</h3>
<table class="t"><thead><tr><th class="num">{sp['amplicon_nt']} bp band</th>
<th>halves detected</th><th>what it means</th><th>next</th></tr></thead><tbody>
<tr><td class="num"><span class="ok">yes</span></td><td>both</td>
<td><b>The ribozyme works.</b> mRNA is being made and spliced correctly. The problem is
downstream — protein folding, maturation, or simply too little product.</td>
<td>quantify it (qPCR or ddPCR) against a construct that does fluoresce</td></tr>
<tr><td class="num"><span class="bad">no</span></td><td>both</td>
<td><b>The halves are there and are not splicing.</b> The sensor logic or the catalysis
is at fault — which is what the <i>cis</i> control below separates.</td>
<td>build the <i>cis</i> positive control, plus the G264A dead mutant</td></tr>
<tr><td class="num"><span class="bad">no</span></td><td>one or neither</td>
<td><b>It never got started.</b> Expression, stability or delivery — nothing to do with
the design.</td>
<td>fix expression before anything else</td></tr>
</tbody></table>
<p class="note">Run a <b>no-RT control</b> on every sample. If both halves are expressed
from the same plasmid, that plasmid is a perfect template for the diagnostic pair and
will give the band without any RNA involved — the no-RT lane is what tells you the
difference. If the halves are on separate plasmids, the pair cannot amplify from DNA at
all, which is cleaner; worth checking which case you are in before running it.</p>"""


if __name__ == "__main__":
    os.makedirs("results", exist_ok=True)
    out = "results/walkthrough.html"
    h = build()
    open(out, "w").write(h)
    print(f"wrote {out}  ({len(h)/1024:.0f} KB)")
