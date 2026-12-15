#!/usr/bin/env python3
"""Build the v2ecoli `performance` investigation report (interactive HTML).

All numbers are REAL measurements from the performance investigation (warmed,
same-machine, fresh schema-4 cache; see investigation.yaml). No synthetic data.

Forms follow the data's job (dataviz): a hero stat for the doubling cost, a
magnitude bar for the runtime breakdown, a line chart for the multi-rate
O(P^2)->O(P log P) scaling, and a magnitude bar for speedup-by-lever. Palette is
Okabe-Ito (canonical colorblind-safe). Plotly supplies hover/legend/table.

Run:  python investigations/performance/code/build_report.py
Out:  reports/figures/performance/performance_report.html  (gitignored artifact)
"""
from __future__ import annotations
import json
from pathlib import Path

# ---- Okabe-Ito colorblind-safe categorical palette -----------------------
OI = {
    "blue": "#0072B2", "orange": "#E69F00", "green": "#009E73",
    "vermilion": "#D55E00", "sky": "#56B4E9", "yellow": "#F0E442",
    "purple": "#CC79A7", "black": "#000000", "grey": "#999999",
}

# ========================= MEASURED DATA ==================================
# perf-00: v2ecoli runtime breakdown — one warmed tick (8-step window, mini,
# seed 0, glucose basal). Shares of total wall time.
BREAKDOWN = [  # (component, pct, kind)
    ("Metabolism / FBA LP solve", 37.0, "compute"),
    ("Polypeptide elongation",    26.3, "compute"),
    ("Polypeptide initiation",     6.9, "compute"),
    ("Equilibrium",                5.7, "compute"),
    ("Framework (pbg engine)",     6.2, "framework"),
    ("Mass listener",              4.3, "compute"),
    ("Two-component system",       3.2, "compute"),
    ("TF binding",                 1.9, "compute"),
    ("Other steps",               8.5, "compute"),
]

# perf-00: the doubling headline (one full generation, GLPK default).
DOUBLING = {"wall_s": 190.1, "sim_s": 2527.0, "steps": 2600, "ms_per_step": 73.1}

# perf-01: multi-rate scheduler before/after (process-bigraph #270).
# K processes on distinct intervals, simulate horizon=20. Wall ms.
SCHEDULER = [  # (K, scan_ms, heap_ms)
    (200, 145.0, 16.0),
    (500, 563.0, 26.0),
    (1000, 1700.0, 36.0),
    (2000, 5422.0, 40.0),
]

# perf-02 + perf-03: speedup achieved per lever, with the regime each applies to.
# `v2ecoli` flags whether the lever helps a v2ecoli cell doubling.
LEVERS = [  # (lever, speedup_x, regime, helps_v2ecoli)
    ("Multi-rate scheduler (#270), P=2000", 135.0, "mismatched-interval composites", False),
    ("Multi-rate scheduler (#270), P=500",  21.8, "mismatched-interval composites", False),
    ("Simulator bulk-binding (tellurium, now default)", 2.1, "coupled external-simulator update()", False),
    ("Intra-tick parallelism — realized",    1.0, "v2ecoli (serial step network, as wired)", False),
    ("FBA solver GLPK->HiGHS (steady state)", 1.0, "v2ecoli FBA solve", False),
]
# perf-03 realized intra-tick speedup (v2ecoli PR #861, mini, warmed, bit-identical).
# Ceiling was 2.55x, but the actual scheduler serializes: determine_steps returns a
# ready layer of size 1 every tick (the 45-step network is cyclic — requesters/listeners
# read the `bulk` store evolvers write), so parallel_steps never fans out. ~1.0x realized.
INTRATICK_REALIZED = 1.0
INTRATICK_CEILING = 2.55

# ==========================================================================


def _fig_breakdown():
    rows = sorted(BREAKDOWN, key=lambda r: r[1])
    colors = [OI["grey"] if k == "framework" else
              (OI["blue"] if "FBA" in n else OI["orange"] if "elongation" in n else OI["sky"])
              for n, _, k in rows]
    return {
        "data": [{
            "type": "bar", "orientation": "h",
            "x": [r[1] for r in rows], "y": [r[0] for r in rows],
            "marker": {"color": colors},
            "text": [f"{r[1]:.1f}%" for r in rows], "textposition": "outside",
            "hovertemplate": "%{y}: %{x:.1f}% of runtime<extra></extra>",
        }],
        "layout": _layout("Where a v2ecoli tick spends its time (%)",
                          xaxis="% of wall time", h=420),
    }


def _fig_scheduler():
    k = [r[0] for r in SCHEDULER]
    return {
        "data": [
            {"type": "scatter", "mode": "lines+markers", "name": "scan (before, O(P²))",
             "x": k, "y": [r[1] for r in SCHEDULER], "line": {"color": OI["vermilion"], "width": 2},
             "marker": {"size": 9}, "hovertemplate": "P=%{x}: %{y:.0f} ms<extra>scan</extra>"},
            {"type": "scatter", "mode": "lines+markers", "name": "heap (after, O(P log P))",
             "x": k, "y": [r[2] for r in SCHEDULER], "line": {"color": OI["green"], "width": 2},
             "marker": {"size": 9}, "hovertemplate": "P=%{x}: %{y:.0f} ms<extra>heap</extra>"},
        ],
        "layout": _layout("Multi-rate scheduler: wall time vs process count (#270)",
                          xaxis="processes (distinct intervals)", yaxis="wall ms (horizon=20)",
                          logy=True, h=420),
    }


def _fig_levers():
    rows = sorted(LEVERS, key=lambda r: r[1])
    colors = [OI["green"] if r[3] else OI["grey"] for r in rows]
    return {
        "data": [{
            "type": "bar", "orientation": "h",
            "x": [r[1] for r in rows], "y": [r[0] for r in rows],
            "marker": {"color": colors},
            "text": [f"{r[1]:.2g}×" for r in rows], "textposition": "outside",
            "customdata": [r[2] for r in rows],
            "hovertemplate": "%{y}<br>%{x:.2g}× — applies to %{customdata}<extra></extra>",
        }],
        "layout": _layout("Speedup achieved per lever (green = helps a v2ecoli cell)",
                          xaxis="speedup (×, log)", logx=True, h=420),
    }


def _layout(title, xaxis="", yaxis="", logx=False, logy=False, h=400):
    lay = {
        "title": {"text": title, "font": {"size": 16}},
        "template": "plotly_white", "height": h,
        "margin": {"l": 240, "r": 40, "t": 50, "b": 50},
        "font": {"family": "system-ui, -apple-system, sans-serif", "size": 13},
        "showlegend": True, "legend": {"orientation": "h", "y": 1.08},
    }
    if xaxis:
        lay["xaxis"] = {"title": xaxis, "type": "log" if logx else "linear"}
    if yaxis or logy:
        lay["yaxis"] = {"title": yaxis, "type": "log" if logy else "linear"}
    return lay


def build_html():
    figs = {"breakdown": _fig_breakdown(), "scheduler": _fig_scheduler(), "levers": _fig_levers()}
    d = DOUBLING
    realized = (f"{INTRATICK_REALIZED:.2f}×" if INTRATICK_REALIZED else
                "pending measurement")
    tiles = [
        ("Doubling — wall", f"{d['wall_s']:.0f} s", f"to simulate one cell cycle (seed 0)"),
        ("Doubling — simulated", f"{d['sim_s']/60:.0f} min", f"{d['sim_s']:.0f} s biological, {d['steps']} ticks"),
        ("Per-tick cost", f"{d['ms_per_step']:.0f} ms", "wall per 1 s simulated"),
        ("Framework share", "6.2 %", "pbg engine — Amdahl caps a framework rewrite here"),
        ("Intra-tick parallelism", f"{realized}", "realized as-wired (serial step network); 2.55× ceiling needs a pbg snapshot-read scheduler feature"),
    ]
    tiles_html = "".join(
        f'<div class="tile"><div class="tl">{t}</div><div class="tv">{v}</div>'
        f'<div class="ts">{s}</div></div>' for t, v, s in tiles)
    plots = "".join(
        f'<div class="card"><div id="{k}" class="plot"></div></div>' for k in figs)
    js = "\n".join(
        f'Plotly.newPlot("{k}", {json.dumps(f["data"])}, {json.dumps(f["layout"])}, '
        f'{{displayModeBar:false, responsive:true}});' for k, f in figs.items())
    return f"""<!doctype html><html lang="en"><head><meta charset="utf-8">
<meta name="viewport" content="width=device-width, initial-scale=1">
<title>v2ecoli — Performance</title>
<script src="https://cdn.jsdelivr.net/npm/plotly.js-dist-min@2.35.2/plotly.min.js"></script>
<style>
:root {{ --bg:#fff; --fg:#111; --muted:#555; --card:#f7f7f8; --line:#e5e5e7; }}
@media (prefers-color-scheme: dark) {{ :root {{ --bg:#111317; --fg:#e8e8ea; --muted:#9aa0a6; --card:#1a1d22; --line:#2a2d33; }} }}
* {{ box-sizing:border-box; }}
body {{ margin:0; background:var(--bg); color:var(--fg); font:15px/1.5 system-ui,-apple-system,sans-serif; }}
.wrap {{ max-width:1000px; margin:0 auto; padding:28px 16px 60px; }}
h1 {{ font-size:26px; margin:0 0 4px; }}
.sub {{ color:var(--muted); margin:0 0 24px; }}
.tiles {{ display:grid; grid-template-columns:repeat(auto-fit,minmax(170px,1fr)); gap:12px; margin:0 0 26px; }}
.tile {{ background:var(--card); border:1px solid var(--line); border-radius:12px; padding:14px 16px; }}
.tl {{ font-size:12px; color:var(--muted); text-transform:uppercase; letter-spacing:.04em; }}
.tv {{ font-size:28px; font-weight:650; margin:4px 0 2px; }}
.ts {{ font-size:12px; color:var(--muted); }}
.card {{ background:var(--card); border:1px solid var(--line); border-radius:12px; padding:8px; margin:0 0 18px; }}
.plot {{ width:100%; }}
.note {{ color:var(--muted); font-size:13px; border-left:3px solid var(--line); padding:4px 0 4px 12px; margin:18px 0; }}
</style></head>
<body><div class="wrap">
<h1>v2ecoli — Performance</h1>
<p class="sub">Where the runtime goes, and what actually speeds it up. All figures are warmed, same-machine, fresh-cache measurements.</p>
<div class="tiles">{tiles_html}</div>
{plots}
<p class="note"><b>Read this chart with the regime in mind.</b> The scheduler and bulk-binding levers are large (8–135×) but apply to <i>mismatched-interval</i> and <i>coupled-external-simulator</i> composites — v2ecoli is neither, so they leave its doubling time unchanged. v2ecoli is compute-bound (framework ≈ 6%). Intra-tick parallelism looked like the one no-approximation lever (2.55× ceiling, and HiGHS/elongation do release the GIL — verified), but it <b>does not materialize as-wired (~1.0×)</b>: the whole-cell step network is cyclic (requesters/listeners read the <code>bulk</code> store the evolvers write), so the scheduler runs one step at a time and <code>parallel_steps</code> never fans out. Realizing it needs a process-bigraph scheduler feature (start-of-tick snapshot-read annotations) — a separate, correctness-sensitive project. The <code>nogil</code> kernels (PR #861) are the shipped, bit-identical prerequisite. Net: no easy no-approximation single-cell speedup; the live levers are that scheduler feature, solving FBA less often (science-gated), and Ray across cells (ensembles).</p>
<script>{js}</script>
</div></body></html>"""


def main():
    out = Path("reports/figures/performance/performance_report.html")
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text(build_html())
    print(f"wrote {out}")


if __name__ == "__main__":
    main()
