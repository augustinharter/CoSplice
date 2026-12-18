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
         "sfGFP, split ≈ res 116"),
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
                    "exons cut at residue 66, and the RNA input taken as the window "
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
        mark = "\u2713 works" if w == "yes" else ("\u2717 no signal" if w == "no" else "?")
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


def fig_helix_heat(d):
    ks = SENSORS_MAIN
    hel = [h for h in _row(d, "SRau50")["helices"]
           if not np.isnan(_row(d, "SRau50")["helices"][h])]
    order = ["P2", "P2.1", "P4", "P7"] + [h for h in hel
                                          if h not in ("P2", "P2.1", "P4", "P7")]
    order = [h for h in order if h in hel]
    M = np.array([[_row(d, k)["helices"].get(h, np.nan) for h in order] for k in ks])
    fig, ax = plt.subplots(figsize=(11.4, 2.9))
    im = ax.imshow(M, cmap="Blues", vmin=0, vmax=1, aspect="auto")
    ax.set_xticks(range(len(order)))
    ax.set_xticklabels(order, rotation=55, ha="right", fontsize=8)
    ax.set_yticks(range(len(ks)))
    ax.set_yticklabels([f"{k}  {'✓' if WORKS[k][0]=='yes' else '✗'}" for k in ks],
                       fontsize=9.5)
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
    ax.set_title("Helix by helix, ON state — the pattern does not sort working from "
                 "broken", fontsize=11, color=INK, loc="left", pad=10)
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


def sec_folding(d, cf, legacy=None):
    rows = ""
    for k in SENSORS_MAIN + ["SRau50_110", "SRau50_200"]:
        r, ro = _row(d, k), _row(d, k, "AB")
        w, wn = WORKS[k]
        v = ("<span class='ok'>\u2713 works</span>" if w == "yes" else
             "<span class='bad'>\u2717 no signal</span>" if w == "no" else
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

<figure>{fig_core(d, cf)}
<figcaption><b>Core integrity</b> = how much of the catalytic core the software thinks
is correctly paired, averaged over the 113 cryo-EM pairs. Two reference lines, both
computed here with the same metric: the <b>ceiling</b> is the bare ribozyme folded on
its own with nothing attached ({cf['ceiling']:.2f}) \u2014 no construct can beat it; the
<b>floor</b> is the same ribozyme with its bases shuffled ({cf['floor']:.2f},
{cf['n_shuffles']} shuffles), i.e. what "no real structure" looks like.</figcaption></figure>

<div class="key"><b>The bars do not separate the working sensors from the broken one.</b>
CBC200 gives 24-fold in cells and scores 0.75. SRau50 gives nothing and scores 0.64.
RENDR15 works and scores 0.61 \u2014 the lowest of all. The ordering is not just weak, it
runs the wrong way.<br><br>
This also settles the hypothesis this project started from: <b>the payload does not
wreck the ribozyme fold.</b> The core survives in all of them.</div>

<figure>{fig_helix_heat(d)}
<figcaption>Same story at helix resolution. Helices are named by the intron positions
they join; P2, P4 and P7 are the landmark ones. Dark = confidently paired. Several
helices are missed in <i>every</i> construct, the working ones included, and no row is
systematically worse than the others.</figcaption></figure>

<figure>{fig_bridge(d)}
<figcaption>Left: base pairs holding the halves onto the target \u2014 the only quantity
that moves with design, and it moves because longer guides pair more bases. Right: with
the strands in the right order (below), <b>both</b> guides bind fully in every
construct.</figcaption></figure>

<h3>All the numbers</h3>
<table class="t"><thead><tr><th>sensor</th><th>in the lab</th>
<th class="num">core OFF</th><th class="num">core ON</th><th class="num">P2 ON</th>
<th class="num">interference</th><th class="num">target pairs</th>
<th class="num">F1 vs cryo-EM</th></tr></thead><tbody>{rows}</tbody></table>
<p class="note"><b>core</b> mean pairing probability over the 113 cryo-EM core pairs \u00b7
<b>P2</b> the P2 stem-loop \u00b7 <b>interference</b> mean probability that a core
nucleotide pairs with something outside the core (lower is better) \u00b7
<b>target pairs</b> expected base pairs joining either half to the target \u00b7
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
interaction your design turns on \u2014 not to read a global score.<br><br>
<b>Yes as a change detector.</b> Fold the redesign next to the original and look for
something that was intact and is now broken. SRau50 at 110 and 200 nt scores identically
to SRau50 on every core metric, so those variants introduce no new fold trap \u2014 which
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
       ("left", "7 · What's left"), ("sources", "Sources")]


def build():
    import pickle
    from sensors import all_sensors
    for need, how in (("results/sensors.pkl", "python3 fold_sensors.py  # ~8 min"),
                      ("results/guide_sweep.pkl", "python3 guide_sweep.py  # ~8 min"),
                      ("results/rendr_model.json", "python3 rendr_model.py")):
        if not os.path.exists(need):
            raise SystemExit(f"missing {need} — run:  {how}")
    sensors = all_sensors()
    if "SRau50" not in sensors:
        raise SystemExit("Nina's sequences are not in data/ — nothing to build.")
    d = pickle.load(open("results/sensors.pkl", "rb"))
    model = json.load(open("results/rendr_model.json"))
    cf = ceiling_and_floor()
    sw = pickle.load(open("results/guide_sweep.pkl", "rb"))
    legacy = None
    if os.path.exists("results/sensors_legacy_order.pkl"):
        legacy = pickle.load(open("results/sensors_legacy_order.pkl", "rb"))
    toc = " ".join(f'<a href="#{i}">{E(t)}</a>' for i, t in TOC)
    body = "".join([
        sec_papers(), sec_rules(), sec_sequences(sensors), sec_geometry(sensors),
        sec_dose(), sec_model(model), sec_sweep(sw), sec_folding(d, cf, legacy),
        sec_whats_left(sw), sec_sources()])
    return f"""<!DOCTYPE html>
<html lang="en"><head><meta charset="utf-8">
<meta name="viewport" content="width=device-width,initial-scale=1">
<title>Split ribozyme RNA sensors — where SRau50 fits</title>
<style>{CSS}
{role_css()}
nav.toc{{display:flex;flex-wrap:wrap;gap:6px 14px;font-size:13px;margin:0 0 28px}}
nav.toc a{{color:#1757ac;text-decoration:none;border-bottom:1px solid transparent}}
nav.toc a:hover{{border-bottom-color:#1757ac}}
</style></head><body><div class="page">
<h1>Split ribozyme RNA sensors — where SRau50 fits</h1>
<p class="sub">Nina's sensor <b>SRau50</b> should detect <b>mCherry mRNA</b> and light up
<b>sfGFP</b>. It doesn't \u2014 at any guide length from 50 to 300 nt. This page works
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
        ("arm \u2194 mCherry base pairs", [sw[L]["ON"]["at"] + sw[L]["ON"]["bt"] for L in Ls],
         S[1], "rises \u2014 but that is just length restated", None),
        ("half A \u2194 half B base pairs", [sw[L]["ON"]["ab"] for L in Ls],
         S[0], "flat \u2014 the clamp is the same clamp", None),
        ("splice-site docking (ON)", [sw[L]["ON"]["p1"] for L in Ls],
         S[2], "flat at 1.00 \u2014 already perfect at 50", (0, 1.08)),
        ("ribozyme core integrity (ON)", [sw[L]["ON"]["core"] for L in Ls],
         S[5], "flat \u2014 the fold does not care", (0, 1.08)),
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


def sec_sweep(sw):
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

<h3>The thing that has to happen</h3>
<p>Bringing the two halves together is not enough. For splicing, the 5′ exon must hand
its last base to the ribozyme's internal guide — a short helix called <b>P1</b>. In
SRau50 the exon is on Half A and the guide is on Half B, so this is a genuine
three-way interaction the software can see. It was located from the sequence, not
assumed:</p>
<div class="eqn" style="line-height:1.55;font-size:13.5px">
Half A  5′ exon &nbsp;… C G C G C C <span class="t2">G A G G U</span> | A A A U A G C A A &nbsp;&nbsp;<span style="color:{INK2}">← then 9 nt of intron</span><br>
Half B  guide &nbsp;&nbsp;&nbsp;U A G U U A C C U U U <span class="t3">G C C U C</span><br><br>
&nbsp;&nbsp;G:C&nbsp;&nbsp; A:U&nbsp;&nbsp; G:C&nbsp;&nbsp; G:C&nbsp;&nbsp; <b>U·G</b> &nbsp;&nbsp;← {n} base pairs, and the
<b>U·G wobble sits exactly on the splice site</b><br>
<span style="color:{INK2}">that wobble is the signature of a group I intron — it is how the
ribozyme knows where to cut</span></div>
<p>So the readout is simple: <b>P1 closed = no splicing possible. P1 open = splicing is
on the table.</b> A working sensor needs P1 shut without mCherry and open with it.</p>

<figure>{fig_switch(sw)}
<figcaption>Splice-site docking, with and without mCherry, at each guide length Nina
built. The two lines are flat and maximally far apart: <b>0.00 off, 1.00 on, at every
length.</b></figcaption></figure>

<div class="key"><b>The switch is predicted to work — and to work identically at 50 nt
and at 300 nt.</b> No mCherry, the splice site is shut (0.00). Add mCherry and it docks
(1.00). Lengthening the guides does not improve it, because there is nothing left to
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


def sec_whats_left(sw):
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

<h3>Still open — in the order worth testing</h3>
<ol>
<li><b>Does splicing happen at all? Ask the RNA, not the fluorescence.</b><br>
RT-PCR across the predicted junction, then sequence the product. This is the one
experiment that splits the problem in half: if the spliced mRNA is there, the ribozyme
works and the problem is protein-level or quantitative; if it is not, the ribozyme is
the problem. Everything else is cheaper to interpret once this is known.</li>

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
SRau50 splits sfGFP at ≈ residue 112 where RENDR used 66. This is <i>not</i> split-GFP
complementation — the protein is made whole by RNA ligation, so the halves never need
to find each other as proteins, and the split position cannot block signal. It only
affects background, and GFP(1–112) is not fluorescent on its own, so even that is
unlikely. Worth changing only if you see high background, not absent signal.</li>
</ol>

<div class="key"><b>If you change one thing, make it the first item.</b> Right now
"no fluorescence" is consistent with at least four different failures. One RT-PCR
tells you which half of the problem you are in, and every subsequent experiment gets
cheaper. Whatever you run next, include a construct known to work in your hands in the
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


if __name__ == "__main__":
    os.makedirs("results", exist_ok=True)
    out = "results/walkthrough.html"
    h = build()
    open(out, "w").write(h)
    print(f"wrote {out}  ({len(h)/1024:.0f} KB)")
