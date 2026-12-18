#!/usr/bin/env python3
"""Build interactive 3D views of the ribozyme (3Dmol.js) for the report.

Uses the real cryo-EM coordinates in refs/7EZ2.cif (chain N, author numbering =
canonical intron numbering) and paints them with quantities computed elsewhere
in this repo:

  view 1  anatomy        -- where P2 / the split site / the pseudoknots actually are
  view 2  what ViennaRNA -- per-pair: predicted correctly / missed / unpredictable
  view 3  Nina           -- per-nucleotide interference in the ON state

Emits a dict of self-contained HTML fragments; report.py embeds them.

The 3Dmol.js library is vendored (not committed). Fetch it once with:

    mkdir -p vendor && npm pack 3dmol \
      && tar -xzf 3dmol-*.tgz package/build/3Dmol-min.js \
      && mv package/build/3Dmol-min.js vendor/ && rm -rf package 3dmol-*.tgz

Without it report.py still builds, just without the 3D views.
"""
from __future__ import annotations

import os
import warnings

warnings.filterwarnings("ignore")

CIF = "refs/7EZ2.cif"
RZ_LO, RZ_HI = 22, 414
VIEWER_JS = None  # filled by load_3dmol()


# --------------------------------------------------------------------------- #
def load_3dmol():
    """Locate the vendored 3Dmol-min.js (npm tarball extracted into vendor/)."""
    global VIEWER_JS
    if VIEWER_JS is not None:
        return VIEWER_JS
    for p in ("vendor/3Dmol-min.js",
              "/tmp/claude-0/s/993886547123/scratchpad/viewer/package/build/3Dmol-min.js"):
        if os.path.exists(p):
            VIEWER_JS = open(p).read()
            return VIEWER_JS
    raise FileNotFoundError("3Dmol-min.js not found; see load_3dmol()")


def backbone_pdb(cif=CIF, lo=RZ_LO, hi=RZ_HI, atoms=("P", "C1'", "C4'", "O3'")):
    """Minimal PDB of chain N over the ribozyme span — few atoms, small file."""
    from Bio.PDB import MMCIFParser
    st = MMCIFParser(QUIET=True).get_structure("x", cif)
    ch = st[0]["N"]
    lines, serial = [], 1
    for res in ch:
        n = res.id[1]
        if not (lo <= n <= hi):
            continue
        rn = res.get_resname().strip()[-1]          # A/U/G/C
        for an in atoms:
            if an not in res:
                continue
            x, y, z = res[an].get_coord()
            # strict PDB columns: name 13-16, resName 18-20, chain 22,
            # resSeq 23-26, xyz 31-54, element 77-78
            nm = an if len(an) >= 4 else " " + an.ljust(3)
            lines.append(
                f"ATOM  {serial:5d} {nm}"          # 1-16
                f" {rn:>3s} N{n:4d}    "            # 17-30
                f"{x:8.3f}{y:8.3f}{z:8.3f}"         # 31-54
                f"  1.00  0.00          "           # 55-76
                f"{an[0]:>2s}")                     # 77-78
            serial += 1
    lines.append("END")
    return "\n".join(lines)


def resolve_data():
    """Everything the three views need, in canonical intron numbering."""
    import RNA
    import fold_and_score as fs
    from constructs import icanon, RZ_SPAN

    ref = fs.ref()
    nested = {(p.i, p.j) for p in ref.nested}
    pk = {(p.i, p.j) for p in ref.pseudoknot}

    # bare-ribozyme prediction (the method ceiling)
    seq = icanon(RZ_SPAN[0], RZ_SPAN[1])
    fc = RNA.fold_compound(seq)
    db, _ = fc.mfe()
    pos2intron = {k + 1: RZ_SPAN[0] + k for k in range(len(seq))}
    pred = fs.dotbracket_to_pairs(db, pos2intron)

    hit = nested & pred          # predicted correctly
    miss = nested - pred         # real, but missed
    # per-residue status
    status = {}
    for (i, j) in pk:
        status[i] = status[j] = "pk"
    for (i, j) in miss:
        status[i] = status[j] = "miss"
    for (i, j) in hit:
        status[i] = status[j] = "hit"

    # helices by name, for the anatomy view
    helix = {}
    for h in ref.helices:
        helix.setdefault(h.name, []).extend(h.positions())

    # Nina interference track (ON state)
    nina_track = {}
    try:
        import pickle
        nd = pickle.load(open("results/nina.pkl", "rb"))
        nina_track = {int(k): float(v)
                      for k, v in nd["rows"]["AB_target"]["track"].items()}
    except Exception:
        pass

    return {"nested": nested, "pk": pk, "hit": hit, "miss": miss,
            "status": status, "helix": helix, "nina_track": nina_track,
            "n_nested": len(nested), "n_hit": len(hit), "n_pk": len(pk)}


# --------------------------------------------------------------------------- #
VIEW_TMPL = """
<div class="v3d">
  <div class="v3dhead"><b>{title}</b> <span class="v3dhint">drag to rotate · scroll to zoom</span></div>
  <div id="{vid}" class="v3dbox"><div class="v3dwait">Loading 3D view…<br><span>needs JavaScript and WebGL</span></div></div>
  <div class="v3dbtns">{buttons}<button class="v3dbtn v3dreload" data-v="{vid}" data-act="reload" title="rebuild this 3D view">&#10227; reload</button></div>
  <div class="v3dlegend">{legend}</div>
</div>
<script>
(function(){{
  var pdb = `{pdb}`;
  var MODES = {modes};
  var el = document.getElementById("{vid}");
  var v = null, mode = "{default_mode}", dead = false;

  function fail(msg){{
    dead = true;
    el.innerHTML = '<div class="v3dfail"><b>3D view could not start here.</b><br>' +
      msg + '<br>This needs WebGL — try opening the file in a desktop browser ' +
      '(Chrome/Firefox/Safari) rather than a preview pane.</div>';
  }}

  function paint(){{
    if (!v) return;
    var m = MODES[mode]; if (!m) return;
    v.setStyle({{}}, {{cartoon:{{style:"trace", color:"#e2e5e9", thickness:1.1}}}});
    m.paint.forEach(function(p){{
      if (!p.resi || !p.resi.length) return;
      v.setStyle({{resi:p.resi}},
        {{cartoon:{{style:"trace", color:p.color, thickness:p.thick||2.0}}}});
    }});
    (m.spheres||[]).forEach(function(s){{
      if (!s.resi || !s.resi.length) return;
      v.addStyle({{resi:s.resi, atom:"C1'"}},
        {{sphere:{{color:s.color, radius:s.radius||2.2}}}});
    }});
    v.render();
    var bs = document.querySelectorAll("[data-v='{vid}']");
    for (var i=0;i<bs.length;i++) bs[i].classList.toggle("on", bs[i].dataset.mode===mode);
  }}

  function init(){{
    if (v || dead) return;
    if (!window.$3Dmol || !window.$3Dmol.createViewer) {{
      fail("The 3Dmol viewer library did not load."); return;
    }}
    try {{
      var c = document.createElement("canvas");
      if (!(c.getContext("webgl") || c.getContext("experimental-webgl"))) {{
        fail("WebGL is not available in this browser/view."); return;
      }}
      el.innerHTML = "";
      v = $3Dmol.createViewer(el, {{backgroundColor:"white"}});
      v.addModel(pdb, "pdb");
      window.{vid}_v = v;
      paint();
      v.zoomTo(); v.zoom(1.25); v.render();
      // container may still have been settling; settle it once more
      setTimeout(function(){{ try {{ v.resize(); v.zoomTo(); v.zoom(1.25); v.render(); }} catch(e){{}} }}, 120);
    }} catch(e) {{ fail(String(e && e.message || e)); }}
  }}

  function setMode(name){{ mode = name; init(); paint(); }}
  function reload(){{
    try {{ if (v) v.clear(); }} catch(e) {{}}
    v = null; dead = false; el.innerHTML = "";
    init();
    if (v) setTimeout(function(){{ try {{ v.resize(); v.zoomTo(); v.zoom(1.25); v.render(); }} catch(e){{}} }}, 120);
  }}
  // Listeners are attached here rather than via inline onclick= handlers:
  // some embedded/preview renderers strip inline handlers but keep the markup,
  // which left the buttons present but throwing "... is not a function".
  var btns = document.querySelectorAll("[data-v='{vid}']");
  for (var i=0;i<btns.length;i++) {{
    (function(btn){{
      btn.addEventListener("click", function(ev){{
        ev.preventDefault();
        if (btn.dataset.act === "reload") reload(); else setMode(btn.dataset.mode);
      }});
    }})(btns[i]);
  }}

  // Create the viewer only once its box is actually on screen and sized —
  // 3Dmol produces a 0x0 canvas if built inside a hidden/zero-height element.
  if ("IntersectionObserver" in window) {{
    var io = new IntersectionObserver(function(entries){{
      entries.forEach(function(e){{
        if (e.isIntersecting) {{ io.disconnect(); init(); }}
      }});
    }}, {{rootMargin:"300px"}});
    io.observe(el);
  }} else {{
    if (document.readyState === "complete") init();
    else window.addEventListener("load", init);
  }}
  window.addEventListener("resize", function(){{
    if (v) {{ try {{ v.resize(); v.render(); }} catch(e){{}} }}
  }});
}})();
</script>
"""


def _btn(vid, mode, label):
    return (f'<button class="v3dbtn" data-v="{vid}" data-mode="{mode}">'
            f'{label}</button>')


def _resi(positions):
    """3Dmol resi selector. Must be a list of ints — this build of 3Dmol does
    NOT parse comma-separated strings (verified: {resi:"43,44"} selects 0)."""
    return sorted({int(p) for p in positions})


def build_views():
    import json
    d = resolve_data()
    pdb = backbone_pdb()
    views = {}

    GREEN, GREY, PURPLE, RED, AMBER, BLUE = ("#2f8f4e", "#b9bec5", "#6b4fbb",
                                             "#c23b22", "#d08700", "#2b6cb0")

    # ---- view 1 : anatomy ------------------------------------------------ #
    h = d["helix"]
    modes1 = {
        "p2": {"paint": [{"resi": _resi(h.get("P2", [])), "color": AMBER, "thick": 2.4}],
               "spheres": [{"resi": [43, 44], "color": RED, "radius": 2.6}]},
        "pk": {"paint": [{"resi": _resi(h.get("P3", [])), "color": PURPLE, "thick": 2.4},
                         {"resi": _resi(h.get("P7", [])), "color": BLUE, "thick": 2.4}]},
        "core": {"paint": [{"resi": _resi(h.get("P4", [])), "color": GREEN, "thick": 2.4},
                           {"resi": _resi(h.get("P7", [])), "color": BLUE, "thick": 2.4},
                           {"resi": _resi(h.get("P3", [])), "color": PURPLE, "thick": 2.4}]},
    }
    views["anatomy"] = VIEW_TMPL.format(
        vid="v3d1", pdb=pdb, modes=json.dumps(modes1), default_mode="p2",
        title="The ribozyme in 3D — where things actually are",
        buttons=(_btn("v3d1", "p2", "P2 + split site")
                 + _btn("v3d1", "pk", "pseudoknots P3 / P7")
                 + _btn("v3d1", "core", "catalytic core")),
        legend=('<span style="color:#d08700">█</span> P2 &nbsp;'
                '<span style="color:#c23b22">●</span> the 43/44 split site &nbsp;'
                '<span style="color:#6b4fbb">█</span> P3 &nbsp;'
                '<span style="color:#2b6cb0">█</span> P7 &nbsp;'
                '<span style="color:#2f8f4e">█</span> P4 &nbsp;'
                '<span style="color:#b9bec5">█</span> rest of the ribozyme'))

    # ---- view 2 : what ViennaRNA gets right ------------------------------ #
    hits = [p for p, s in d["status"].items() if s == "hit"]
    miss = [p for p, s in d["status"].items() if s == "miss"]
    pks = [p for p, s in d["status"].items() if s == "pk"]
    modes2 = {
        "all": {"paint": [{"resi": _resi(hits), "color": GREEN, "thick": 2.2},
                          {"resi": _resi(miss), "color": RED, "thick": 2.6},
                          {"resi": _resi(pks), "color": PURPLE, "thick": 2.6}]},
        "hit": {"paint": [{"resi": _resi(hits), "color": GREEN, "thick": 2.2}]},
        "fail": {"paint": [{"resi": _resi(miss), "color": RED, "thick": 2.8},
                           {"resi": _resi(pks), "color": PURPLE, "thick": 2.8}]},
    }
    views["accuracy"] = VIEW_TMPL.format(
        vid="v3d2", pdb=pdb, modes=json.dumps(modes2), default_mode="all",
        title="What ViennaRNA gets right, mapped onto the real structure",
        buttons=(_btn("v3d2", "all", "everything")
                 + _btn("v3d2", "hit", "only what it got right")
                 + _btn("v3d2", "fail", "only what it missed")),
        legend=(f'<span style="color:#2f8f4e">█</span> predicted correctly '
                f'({d["n_hit"]}/{d["n_nested"]} pairs) &nbsp;'
                '<span style="color:#c23b22">█</span> real pair, missed &nbsp;'
                f'<span style="color:#6b4fbb">█</span> pseudoknot — impossible for '
                f'ViennaRNA ({d["n_pk"]} pairs)'))

    # ---- view 3 : Nina interference -------------------------------------- #
    tr = d["nina_track"]
    if tr:
        def bucket(lo, hi):
            return _resi([p for p, v in tr.items() if lo <= v < hi])
        modes3 = {
            "heat": {"paint": [
                {"resi": bucket(0.00, 0.05), "color": "#dcdfe3", "thick": 1.0},
                {"resi": bucket(0.05, 0.20), "color": "#ffd79a", "thick": 1.6},
                {"resi": bucket(0.20, 0.50), "color": "#f0883e", "thick": 2.4},
                {"resi": bucket(0.50, 1.01), "color": "#c23b22", "thick": 3.0}]},
            "worst": {"paint": [{"resi": bucket(0.50, 1.01), "color": RED, "thick": 3.2}],
                      "spheres": [{"resi": bucket(0.50, 1.01), "color": RED, "radius": 1.8}]},
        }
        views["nina"] = VIEW_TMPL.format(
            vid="v3d3", pdb=pdb, modes=json.dumps(modes3), default_mode="heat",
            title="Where mCherry binding disturbs Nina's ribozyme core",
            buttons=(_btn("v3d3", "heat", "all disturbance")
                     + _btn("v3d3", "worst", "worst-hit nucleotides only")),
            legend=('disturbance in the ON state: '
                    '<span style="color:#dcdfe3">█</span> none '
                    '<span style="color:#ffd79a">█</span> slight '
                    '<span style="color:#f0883e">█</span> moderate '
                    '<span style="color:#c23b22">█</span> strong'))
    return views, d



# --------------------------------------------------------------------------- #
# RhoFold+ prediction vs cryo-EM: two models in one viewer
# --------------------------------------------------------------------------- #
CMP_TMPL = """
<div class="v3d">
  <div class="v3dhead"><b>{title}</b> <span class="v3dhint">drag to rotate · scroll to zoom</span></div>
  <div id="{vid}" class="v3dbox" style="height:440px"><div class="v3dwait">Loading 3D view…<br><span>needs JavaScript and WebGL</span></div></div>
  <div class="v3dbtns">{buttons}<button class="v3dbtn v3dreload" data-v="{vid}" data-act="reload" title="rebuild this 3D view">&#10227; reload</button></div>
  <div class="v3dlegend">{legend}</div>
</div>
<script>
(function(){{
  var PDB_A = `{pdb_a}`;          // cryo-EM, 7EZ0 chain N
  var PDB_B = `{pdb_b}`;          // RhoFold+, superposed on it
  var PDB_C = `{pdb_c}`;          // optional: a second prediction (a domain alone)
  var MODES = {modes};
  var el = document.getElementById("{vid}");
  var v = null, mode = "{default_mode}", dead = false;

  function fail(msg){{
    dead = true;
    el.innerHTML = '<div class="v3dfail"><b>3D view could not start here.</b><br>' +
      msg + '<br>This needs WebGL — try opening the file in a desktop browser ' +
      '(Chrome/Firefox/Safari) rather than a preview pane.</div>';
  }}

  function paint(){{
    if (!v) return;
    var m = MODES[mode]; if (!m) return;
    v.setStyle({{}}, {{}});                       // clear both models
    (m.base||[]).forEach(function(b){{
      v.setStyle({{model:b.model}},
        {{cartoon:{{style:"trace", color:b.color, thickness:b.thick||1.0,
                   opacity:(b.opacity===undefined?1.0:b.opacity)}}}});
    }});
    (m.paint||[]).forEach(function(p){{
      if (!p.resi || !p.resi.length) return;
      v.addStyle({{model:p.model, resi:p.resi}},
        {{cartoon:{{style:"trace", color:p.color, thickness:p.thick||2.0}}}});
    }});
    v.render();
    var bs = document.querySelectorAll("[data-v='{vid}']");
    for (var i=0;i<bs.length;i++) bs[i].classList.toggle("on", bs[i].dataset.mode===mode);
  }}

  function init(){{
    if (v || dead) return;
    if (!window.$3Dmol || !window.$3Dmol.createViewer) {{
      fail("The 3Dmol viewer library did not load."); return;
    }}
    try {{
      var c = document.createElement("canvas");
      if (!(c.getContext("webgl") || c.getContext("experimental-webgl"))) {{
        fail("WebGL is not available in this browser/view."); return;
      }}
      el.innerHTML = "";
      v = $3Dmol.createViewer(el, {{backgroundColor:"white"}});
      v.addModel(PDB_A, "pdb");
      v.addModel(PDB_B, "pdb");
      if (PDB_C) v.addModel(PDB_C, "pdb");
      window.{vid}_v = v;
      paint();
      v.zoomTo(); v.zoom(1.2); v.render();
      setTimeout(function(){{ try {{ v.resize(); v.zoomTo(); v.zoom(1.2); v.render(); }} catch(e){{}} }}, 120);
    }} catch(e) {{ fail(String(e && e.message || e)); }}
  }}

  function setMode(name){{ mode = name; init(); paint(); }}
  function reload(){{
    try {{ if (v) v.clear(); }} catch(e) {{}}
    v = null; dead = false; el.innerHTML = "";
    init();
    if (v) setTimeout(function(){{ try {{ v.resize(); v.zoomTo(); v.zoom(1.2); v.render(); }} catch(e){{}} }}, 120);
  }}
  var btns = document.querySelectorAll("[data-v='{vid}']");
  for (var i=0;i<btns.length;i++) {{
    (function(btn){{
      btn.addEventListener("click", function(ev){{
        ev.preventDefault();
        if (btn.dataset.act === "reload") reload(); else setMode(btn.dataset.mode);
      }});
    }})(btns[i]);
  }}
  if ("IntersectionObserver" in window) {{
    var io = new IntersectionObserver(function(entries){{
      entries.forEach(function(e){{ if (e.isIntersecting) {{ io.disconnect(); init(); }} }});
    }}, {{rootMargin:"300px"}});
    io.observe(el);
  }} else {{
    if (document.readyState === "complete") init();
    else window.addEventListener("load", init);
  }}
  window.addEventListener("resize", function(){{
    if (v) {{ try {{ v.resize(); v.render(); }} catch(e){{}} }}
  }});
}})();
</script>
"""


def _bucket(d, edges, colors):
    """Group {resi: value} into colour bands."""
    out = [[] for _ in colors]
    for k, val in d.items():
        b = len(edges)
        for i, e in enumerate(edges):
            if val < e:
                b = i
                break
        out[b].append(int(k))
    return [{"resi": sorted(r), "color": c} for r, c in zip(out, colors) if r]


def build_compare_view(cryo_pdb, pred_pdb, dev, plddt=None, vid="v3dcmp",
                       extra=None):
    """One viewer holding the cryo-EM chain and the superposed RhoFold+ model.

    dev    {canonical residue: deviation in Angstrom after superposition}
    plddt  {canonical residue: RhoFold's own confidence, 0-1 or 0-100}
    """
    import json

    DEV_EDGES = [4.0, 8.0, 16.0]
    DEV_COLS = ["#00b894", "#f2a600", "#f47230", "#ec4647"]
    bands = _bucket(dev, DEV_EDGES, DEV_COLS)

    pl = None
    if plddt:
        sc = 100.0 if max(plddt.values()) > 1.5 else 1.0
        pl = _bucket({k: v / sc for k, v in plddt.items()},
                     [0.5, 0.7, 0.85], ["#ec4647", "#f47230", "#f2a600", "#00b894"])

    faint = {"model": 0, "color": "#dfe3e8", "thick": 0.9, "opacity": 0.55}
    modes = {
        "dev": {"base": [faint, {"model": 1, "color": "#c9ced4", "thick": 1.4}],
                "paint": [dict(model=1, **b) for b in bands]},
        "both": {"base": [{"model": 0, "color": "#257de0", "thick": 1.7},
                          {"model": 1, "color": "#f47230", "thick": 1.7}]},
        "cryo": {"base": [{"model": 0, "color": "#257de0", "thick": 2.0}]},
        "pred": {"base": [{"model": 1, "color": "#f47230", "thick": 2.0}]},
    }
    if pl:
        modes["plddt"] = {"base": [{"model": 1, "color": "#c9ced4", "thick": 1.4}],
                          "paint": [dict(model=1, **b) for b in pl]}
    if extra:
        eb = _bucket(extra["dev"], DEV_EDGES, DEV_COLS)
        modes["extra"] = {
            "base": [faint, {"model": 2, "color": "#c9ced4", "thick": 1.4}],
            "paint": [dict(model=2, **b) for b in eb]}
    buttons = (_btn(vid, "dev", "whole ribozyme, by error")
               + (_btn(vid, "extra", extra["label"]) if extra else "")
               + (_btn(vid, "plddt", "colour by confidence") if pl else "")
               + _btn(vid, "both", "both structures")
               + _btn(vid, "cryo", "cryo-EM only")
               + _btn(vid, "pred", "prediction only"))

    legend = ('<b>colour by error</b> — how far each nucleotide of the prediction '
              'ends up from the real one, after best-fit superposition: '
              '<span style="color:#00b894">█</span> under 4 Å '
              '<span style="color:#f2a600">█</span> 4–8 Å '
              '<span style="color:#f47230">█</span> 8–16 Å '
              '<span style="color:#ec4647">█</span> over 16 Å. '
              'Grey ghost = the cryo-EM chain; the handful of nucleotides the '
              'model threw hundreds of angstrom away are left out of the '
              'picture, or it would zoom out to nothing. '
              '<b>both structures</b> — '
              '<span style="color:#257de0">█</span> cryo-EM, '
              '<span style="color:#f47230">█</span> RhoFold+.')
    return CMP_TMPL.format(
        title="RhoFold+ prediction vs the cryo-EM ribozyme, superposed",
        vid=vid, pdb_a=cryo_pdb, pdb_b=pred_pdb,
        pdb_c=(extra["pdb"] if extra else ""),
        modes=json.dumps(modes), default_mode="dev",
        buttons=buttons, legend=legend)


CSS_3D = """
.v3d{border:1px solid #e6e8eb;border-radius:7px;padding:9px 11px;margin:10px 0;background:#fff}
.v3dhead{font-size:13.5px;margin-bottom:6px}
.v3dhint{color:#8a8f98;font-size:11.5px;font-weight:400}
.v3dbox{position:relative;width:100%;height:380px;border-radius:5px;background:#fff}
.v3dbtns{margin-top:7px}
.v3dbtn{font:inherit;font-size:12px;padding:3px 9px;margin:2px 4px 2px 0;cursor:pointer;
 border:1px solid #cfd4da;background:#f7f8fa;border-radius:20px;color:#2b6cb0}
.v3dbtn.on{background:#2b6cb0;color:#fff;border-color:#2b6cb0}
.v3dreload{color:#8a8f98;float:right}
.v3dlegend{margin-top:6px;font-size:11.5px;color:#4a5560}
.v3dwait{padding:34px 16px;text-align:center;color:#8a8f98;font-size:13px}
.v3dwait span{font-size:11.5px}
.v3dfail{padding:22px 16px;font-size:13px;color:#8a5a00;background:#fffaf0;
 border:1px dashed #e0c48a;border-radius:6px;line-height:1.5}
"""


if __name__ == "__main__":
    v, d = build_views()
    print(f"views: {list(v)}")
    print(f"nested={d['n_nested']} hit={d['n_hit']} pk={d['n_pk']} "
          f"nina_track={len(d['nina_track'])}")
