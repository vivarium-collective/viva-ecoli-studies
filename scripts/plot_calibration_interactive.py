#!/usr/bin/env python3
"""Interactive companion figure: the vEcoli / v2ecoli difference, and what it is made of.

Panel A  tau vs generation for all 189 generations, oriC-at-birth encoded by colour, so the
         60.1 min C+D ceiling separating born-at-1 from born-at-2 is visible point by point.
Panel B  per-seed doubling time, vEcoli vs v2ecoli -- the headline: the ranges do not overlap.
Panel C  per-seed clean 2->4 origin doubling -- the ranges do not overlap here either, which is
         what shows the engines differ in CYCLING rather than in bulk growth.

The two v2ecoli configurations are pooled in B and C, justified because they do not differ
(p = 0.621); their points stay individually identifiable by marker shape and on hover.

charts/, NOT viz/: .gitignore excludes workspace/studies/*/viz/ as regenerable output, so a
figure placed there would never reach the repository. The study declares this file with an
`address: html:` scheme, which is what makes it count as an interactive figure.

Self-contained: reads only the vendored dataset committed with this investigation.

    .venv/bin/python scripts/plot_calibration_interactive.py
"""
from __future__ import annotations
import json, os
from scipy import stats

LO, HI = 44.0, 60.1
HERE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
DATA = os.path.join(HERE, "workspace", "investigations", "whole-cell-model-comparison",
                    "inputs", "datasets", "calibration_series.json")
OUT = os.path.join(HERE, "workspace", "studies", "vecoli-cmp-01-calibration-baseline",
                   "charts", "01_calibration_interactive.html")

ARM_LABEL = {"upstream": "vEcoli (no DnaA)", "with": "v2ecoli WITH hydrolysis",
             "pre": "v2ecoli hydrolysis reverted"}
BORN_COLOR = {1: "#b91c1c", 2: "#16a34a", 4: "#1d4ed8"}
ARM_SYMBOL = {"upstream": "square", "with": "circle", "pre": "triangle-up"}
ENGINE_COLOR = {"vEcoli": "#1d4ed8", "v2ecoli": "#c2410c"}

D = json.load(open(DATA))


def per_seed(arm):
    """Per-seed mean tau and clean-2->4 share over generations 4-21 (the settled window)."""
    out = []
    for a in D["arms"][arm]:
        gens = [r for g, r in a["per_generation"].items() if int(g) >= 4]
        n = len(gens)
        out.append({"tau": sum(r["tau_min"] for r in gens) / n,
                    "clean": 100 * sum(1 for r in gens if r["path"] == "2->4") / n, "n": n})
    return out


SEED = {arm: per_seed(arm) for arm in ("upstream", "with", "pre")}
ENGINE = {"vEcoli": [("upstream", i, d) for i, d in enumerate(SEED["upstream"])],
          "v2ecoli": [(a, i, d) for a in ("with", "pre") for i, d in enumerate(SEED[a])]}

traces = []

# ---- Panel A: every generation, coloured by oriC at birth -------------------------
pops = {1: [], 2: []}
for arm in ("upstream", "with", "pre"):
    for born in (1, 2):
        xs, ys, txt = [], [], []
        for si, a in enumerate(D["arms"][arm]):
            for g, r in sorted(a["per_generation"].items(), key=lambda kv: int(kv[0])):
                if int(r["path"].split("->")[0]) != born:
                    continue
                xs.append(int(g)); ys.append(r["tau_min"])
                txt.append(f"{ARM_LABEL[arm]}<br>seed {si}, generation {g}"
                           f"<br>τ = {r['tau_min']:.1f} min<br>oriC path {r['path']}")
                pops[born].append(r["tau_min"])
        if xs:
            traces.append({"x": xs, "y": ys, "mode": "markers", "type": "scatter",
                           "name": f"{ARM_LABEL[arm]} — born at {born}",
                           "legendgroup": arm, "xaxis": "x", "yaxis": "y",
                           "marker": {"color": BORN_COLOR[born], "symbol": ARM_SYMBOL[arm],
                                      "size": 7, "line": {"width": 1, "color": "#fff"}},
                           "text": txt, "hoverinfo": "text"})

# ---- Panels B and C: per-seed separation -------------------------------------------
for panel, key, ax in (("B", "tau", "2"), ("C", "clean", "3")):
    for ei, eng in enumerate(("vEcoli", "v2ecoli")):
        vals = [d[key] for _, _, d in ENGINE[eng]]
        txt = [f"{ARM_LABEL[a]}<br>seed {i}<br>"
               + (f"mean τ = {d['tau']:.1f} min" if key == "tau"
                  else f"clean 2→4 = {d['clean']:.1f} %")
               + f"<br>over {d['n']} generations" for a, i, d in ENGINE[eng]]
        traces.append({
            "x": [ei] * len(vals), "y": vals, "mode": "markers", "type": "scatter",
            "name": eng, "legendgroup": eng, "showlegend": (panel == "B"),
            "xaxis": "x" + ax, "yaxis": "y" + ax,
            "marker": {"color": ENGINE_COLOR[eng],
                       "symbol": [ARM_SYMBOL[a] for a, _, _ in ENGINE[eng]],
                       "size": 11, "line": {"width": 1.2, "color": "#fff"}},
            "text": txt, "hoverinfo": "text"})

# the separation gap, shaded, per panel
def gap(key, ax, v2_is_higher):
    u = [d[key] for _, _, d in ENGINE["vEcoli"]]
    v = [d[key] for _, _, d in ENGINE["v2ecoli"]]
    lo, hi = (max(u), min(v)) if v2_is_higher else (max(v), min(u))
    p = stats.mannwhitneyu(v, u, alternative="greater" if v2_is_higher else "less").pvalue
    return lo, hi, p


gt, gt_hi, p_tau = gap("tau", "2", True)
gc, gc_hi, p_cln = gap("clean", "3", False)

shapes = [
    # Panel A acceptance band
    {"type": "rect", "xref": "x", "yref": "y", "x0": 0.3, "x1": 21.7, "y0": LO, "y1": HI,
     "fillcolor": "#dcfce7", "opacity": 0.5, "line": {"width": 0}, "layer": "below"},
    {"type": "line", "xref": "x", "yref": "y", "x0": 0.3, "x1": 21.7, "y0": HI, "y1": HI,
     "line": {"color": "#b91c1c", "width": 1.3, "dash": "dash"}},
    {"type": "line", "xref": "x", "yref": "y", "x0": 0.3, "x1": 21.7, "y0": LO, "y1": LO,
     "line": {"color": "#16a34a", "width": 1.3, "dash": "dash"}},
    # the separation gaps
    {"type": "rect", "xref": "x2 domain", "yref": "y2", "x0": 0, "x1": 1, "y0": gt, "y1": gt_hi,
     "fillcolor": "#fde68a", "opacity": 0.75, "line": {"width": 0}, "layer": "below"},
    {"type": "rect", "xref": "x3 domain", "yref": "y3", "x0": 0, "x1": 1, "y0": gc, "y1": gc_hi,
     "fillcolor": "#fde68a", "opacity": 0.75, "line": {"width": 0}, "layer": "below"},
]

layout = {
    "title": {"text": "vEcoli and v2ecoli do not overlap — and the difference is origin "
                      "cycling, not bulk growth"
                      "<br><sub>3 vEcoli vs 6 v2ecoli lineages · 21 mass-gated generations "
                      "each · glucose minimal · the two v2ecoli builds are pooled "
                      "(they do not differ, p = 0.621) and stay distinguishable by marker "
                      "shape</sub>", "x": 0.03, "font": {"size": 15}},
    "xaxis": {"title": {"text": "generation"}, "domain": [0.0, 0.60], "range": [0.3, 21.7],
              "dtick": 2, "anchor": "y"},
    "yaxis": {"title": {"text": "doubling time τ (min)"}, "range": [36, 84], "anchor": "x"},
    "xaxis2": {"domain": [0.68, 0.82], "range": [-0.6, 1.6], "tickvals": [0, 1],
               "ticktext": ["vEcoli", "v2ecoli"], "anchor": "y2"},
    "yaxis2": {"title": {"text": "mean τ per lineage (min)"}, "range": [47, 65],
               "anchor": "x2"},
    "xaxis3": {"domain": [0.90, 1.0], "range": [-0.6, 1.6], "tickvals": [0, 1],
               "ticktext": ["vEcoli", "v2ecoli"], "anchor": "y3"},
    "yaxis3": {"title": {"text": "clean 2→4 oriC (%)"}, "range": [0, 108], "anchor": "x3"},
    "shapes": shapes,
    "annotations": [
        {"xref": "x", "yref": "y", "x": 21.5, "y": LO, "text": "44.0 declared by all three",
         "showarrow": False, "font": {"size": 10, "color": "#16a34a"}, "xanchor": "right",
         "yanchor": "top"},
        {"xref": "x", "yref": "y", "x": 0.6, "y": HI, "text": "60.1  C + D",
         "showarrow": False, "font": {"size": 10, "color": "#b91c1c"}, "xanchor": "left",
         "yanchor": "bottom"},
        {"xref": "paper", "yref": "paper", "x": 0.26, "y": 1.025, "text":
         "<b>A</b>  all 189 generations — colour = oriC at birth "
         "(<span style='color:#b91c1c'>1</span>, <span style='color:#16a34a'>2</span>, "
         "<span style='color:#1d4ed8'>4</span>)",
         "showarrow": False, "font": {"size": 10.5, "color": "#555"}, "xanchor": "center"},
        {"xref": "x2 domain", "yref": "y2", "x": 0.5, "y": (gt + gt_hi) / 2,
         "text": f"<b>no overlap</b><br>{gt_hi - gt:.1f} min gap<br>p = {p_tau:.4f}",
         "showarrow": False, "font": {"size": 9.5, "color": "#92400e"}},
        {"xref": "x3 domain", "yref": "y3", "x": 0.5, "y": (gc + gc_hi) / 2,
         "text": f"<b>no overlap</b><br>{gc_hi - gc:.1f} pt<br>p = {p_cln:.4f}",
         "showarrow": False, "font": {"size": 9.5, "color": "#92400e"}},
        {"xref": "paper", "yref": "paper", "x": 0.75, "y": 1.025, "text": "<b>B</b>  per lineage",
         "showarrow": False, "font": {"size": 10.5, "color": "#555"}, "xanchor": "center"},
        {"xref": "paper", "yref": "paper", "x": 0.95, "y": 1.025, "text": "<b>C</b>  cycling",
         "showarrow": False, "font": {"size": 10.5, "color": "#555"}, "xanchor": "center"},
    ],
    "legend": {"orientation": "h", "y": -0.17, "x": 0, "font": {"size": 10}},
    "margin": {"l": 62, "r": 14, "t": 100, "b": 120},
    "plot_bgcolor": "#ffffff", "paper_bgcolor": "#ffffff", "hovermode": "closest",
}

u_t = sorted(d["tau"] for _, _, d in ENGINE["vEcoli"])
v_t = sorted(d["tau"] for _, _, d in ENGINE["v2ecoli"])
u_c = sorted(d["clean"] for _, _, d in ENGINE["vEcoli"])
v_c = sorted(d["clean"] for _, _, d in ENGINE["v2ecoli"])
FLOOR = 1 / 84

html = f"""<!doctype html>
<meta charset="utf-8">
<title>vEcoli vs v2ecoli — interactive</title>
<style>
 body {{ margin:0; font:14px -apple-system,BlinkMacSystemFont,"Segoe UI",sans-serif;
         background:#fff; color:#111; }}
 #cap {{ padding:10px 16px 20px; color:#444; font-size:12.5px; line-height:1.55;
         max-width:1150px; }}
 #cap b {{ color:#111; }} #cap code {{ font-size:12px; }}
</style>
<div id="viz" style="height:580px"></div>
<div id="cap">
 <b>The engines separate completely.</b> Doubling time: vEcoli {u_t[0]:.1f}&ndash;{u_t[-1]:.1f} min
 against v2ecoli {v_t[0]:.1f}&ndash;{v_t[-1]:.1f} min &mdash; the slowest vEcoli lineage is still
 faster than the fastest v2ecoli lineage ({gt_hi - gt:.1f} min gap, p = {p_tau:.4f}). Clean
 2&rarr;4 origin doubling: vEcoli {u_c[0]:.1f}&ndash;{u_c[-1]:.1f} % against v2ecoli
 {v_c[0]:.1f}&ndash;{v_c[-1]:.1f} % &mdash; the worst vEcoli lineage still beats the best v2ecoli
 one ({gc_hi - gc:.1f} point gap, p = {p_cln:.4f}).
 <br><br>
 <b>Read the p-values as ordering, not effect size.</b> At 3 versus 6 lineages the smallest
 attainable p is 1/C(9,3) = {FLOOR:.4f}; panel B sits exactly on that floor. These tests say the
 ranking is perfect, not that the magnitude is precisely estimated &mdash; the nominal gap is
 +6.8 min. The separation holds across two independently built v2ecoli configurations that are
 indistinguishable from each other (p = 0.621), so it is a property of v2ecoli rather than of one
 build.
 <br><br>
 <b>What the difference is made of.</b> Panel A shows the mechanism: &tau; is bimodal by origin
 count, not shifted. A cell born with two origins has a replication head start and finishes
 inside C+D; a cell born with one does not and is forced past it. v2ecoli loses roughly a third
 of its clean origin doublings, and those lost cycles are the gap. Note that the generations
 which <i>skip</i> initiation are themselves normal length (50&ndash;59 min) &mdash; it is their
 daughters, born at one origin, that cannot finish. One qualification: the <i>share</i> of
 generations born at a single origin rises from 10 % to about 34 % on the mean but does
 <b>not</b> separate per lineage (vEcoli 0.0&ndash;16.7 %, v2ecoli 16.7&ndash;61.1 %, touching at
 16.7 %), so clean 2&rarr;4 is the robust cycling statistic, not births at one origin.
 <br><br>
 Separately: both engines miss the 44.0 min each declares &mdash; vEcoli by 20 %, v2ecoli by
 35 %. That shortfall is inherited from the shared parameter calibration, since vEcoli contains
 no DnaA code at all. The shortfall is shared; the gap between the engines is v2ecoli's own.
 Hover any point for arm, seed, generation and oriC path; click a legend entry to isolate a
 series.
</div>
<script src="https://cdn.plot.ly/plotly-2.27.0.min.js"></script>
<script>
Plotly.newPlot("viz", {json.dumps(traces)}, {json.dumps(layout)},
               {{responsive:true, displaylogo:false}});
</script>
"""
os.makedirs(os.path.dirname(OUT), exist_ok=True)
tmp = OUT + ".tmp"
with open(tmp, "w") as f:
    f.write(html)
os.replace(tmp, OUT)
print(f"wrote {OUT}  ({os.path.getsize(OUT)} bytes)")
print(f"  tau   : vEcoli {u_t[0]:.1f}-{u_t[-1]:.1f} | v2ecoli {v_t[0]:.1f}-{v_t[-1]:.1f} "
      f"| gap {gt_hi-gt:.1f} min | p {p_tau:.4f}")
print(f"  clean : vEcoli {u_c[0]:.1f}-{u_c[-1]:.1f} | v2ecoli {v_c[0]:.1f}-{v_c[-1]:.1f} "
      f"| gap {gc_hi-gc:.1f} pt | p {p_cln:.4f}")
