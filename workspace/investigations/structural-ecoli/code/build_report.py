#!/usr/bin/env python3
"""Build the structural-ecoli investigation report (interactive HTML).

All numbers are REAL measurements over the s01 birth pack (2,122,997 placed,
conservation 1.000) and the MW-based crowding census — see each study.yaml and
code/structural_metrics.json. No synthetic data.

Forms follow the data's job (dataviz): a "does it fit" grouped bar for crowding vs
measured bands, a diverging bar for nucleoid (non-)exclusion, a surface-budget bar,
and a free-volume / diffusion panel. Palette is Okabe-Ito (colorblind-safe).

Run:  python investigations/structural-ecoli/code/build_report.py
Out:  reports/figures/structural-ecoli/structural_report.html  (gitignored artifact)
"""
from __future__ import annotations
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent
M = json.loads((HERE / "structural_metrics.json").read_text())

OI = {"blue":"#0072B2","orange":"#E69F00","green":"#009E73","vermilion":"#D55E00",
      "sky":"#56B4E9","yellow":"#F0E442","purple":"#CC79A7","grey":"#999999"}

def _layout(title, xaxis="", yaxis="", h=400, logx=False, barmode=None):
    lay = {"title":{"text":title,"font":{"size":16}},"template":"plotly_white","height":h,
           "margin":{"l":210,"r":40,"t":50,"b":50},
           "font":{"family":"system-ui,-apple-system,sans-serif","size":13},
           "showlegend":True,"legend":{"orientation":"h","y":1.1}}
    if xaxis: lay["xaxis"]={"title":xaxis,"type":"log" if logx else "linear"}
    if yaxis: lay["yaxis"]={"title":yaxis}
    if barmode: lay["barmode"]=barmode
    return lay

def fig_crowding():
    # model vs measured band, three observables normalized as "fraction of lower measured bound"
    rows = [
        ("Macromol. occupancy (v/v)", 0.18, 0.22, 0.29),
        ("Mass conc. (mg/mL)",        258,  300,  400),
        ("Ribosome conc. (µM)",       23.4, 17,   30),
    ]
    names=[r[0] for r in rows]
    return {"data":[
        {"type":"bar","name":"model","x":[r[1] for r in rows],"y":names,"orientation":"h",
         "marker":{"color":OI["blue"]},"text":[f"{r[1]:g}" for r in rows],"textposition":"outside"},
        {"type":"bar","name":"measured (low)","x":[r[2] for r in rows],"y":names,"orientation":"h",
         "marker":{"color":OI["grey"]},"opacity":0.55},
        {"type":"bar","name":"measured (high)","x":[r[3] for r in rows],"y":names,"orientation":"h",
         "marker":{"color":OI["orange"]},"opacity":0.35},
    ],"layout":_layout("s03 — does the census fit? model vs measured E. coli",
                       xaxis="value (mixed units; see labels)",h=360,barmode="group")}

def fig_exclusion():
    r = M["s04_nucleoid_exclusion_refined"]["grid64"]
    din, dout = r["ribo_density_in_nucleoid_per_um3"], r["ribo_density_outside_nucleoid_per_um3"]
    return {"data":[{"type":"bar","x":["inside nucleoid","outside nucleoid","(real: outside ≫ inside)"],
        "y":[din,dout,None],"marker":{"color":[OI["vermilion"],OI["sky"],OI["grey"]]},
        "text":[f"{din:,.0f}",f"{dout:,.0f}",""],"textposition":"outside"}],
        "layout":_layout(f"s04 — ribosome density in vs outside the nucleoid "
                         f"(ratio {r['exclusion_ratio_out_over_in']}× — no exclusion)",
                         yaxis="ribosomes / µm³",h=380)}

def fig_budget():
    s=M["s05_surface_budget"]
    occ=s["om_occupancy_fraction"]*100
    return {"data":[{"type":"bar","orientation":"h",
        "x":[occ, 40, 60],"y":["model (placed)","measured low","measured high"],
        "marker":{"color":[OI["blue"],OI["grey"],OI["orange"]]},
        "text":[f"{occ:.1f}%","40%","60%"],"textposition":"outside"}],
        "layout":_layout("s05 — outer-membrane protein area occupancy (fits, but under-populated)",
                         xaxis="% of OM surface",h=320)}

def fig_freevol():
    s=M["s06_free_volume_diffusion"]
    return {"data":[{"type":"bar",
        "x":["free volume","occupied","D/D0 (model)","D/D0 metabolite (meas.)","D/D0 protein (meas.)"],
        "y":[s["free_volume_fraction"],s["occupied_fraction"],s["Drel_free_volume_estimate"],0.55,0.15],
        "marker":{"color":[OI["green"],OI["grey"],OI["blue"],OI["sky"],OI["vermilion"]]},
        "text":[f"{s['free_volume_fraction']}",f"{s['occupied_fraction']}",
                f"{s['Drel_free_volume_estimate']}","0.4–0.7","0.05–0.25"],"textposition":"outside"}],
        "layout":_layout(f"s06 — free volume & diffusion (median pore {s['pore_radius_A_median']} Å)",
                         yaxis="fraction / D·D0⁻¹",h=360)}

def build_html():
    figs={"crowd":fig_crowding(),"excl":fig_exclusion(),"budget":fig_budget(),"free":fig_freevol()}
    tiles=[
        ("Census fit","FITS","0.18 v/v / 258 mg/mL — no steric over-fill; model not falsified by geometry"),
        ("Ribosome conc.","23.4 µM","13,022 active 70S — physiological (17–30 µM)"),
        ("Nucleoid exclusion","0.88×","does NOT emerge — count-level packing lacks depletion physics"),
        ("OM protein occupancy","10.5 %","fits with margin; under-populated vs measured ~40–60%"),
        ("Free volume","0.70","supports small-metabolite diffusion; over-predicts protein D/D0"),
    ]
    th="".join(f'<div class="tile"><div class="tl">{t}</div><div class="tv">{v}</div><div class="ts">{s}</div></div>' for t,v,s in tiles)
    plots="".join(f'<div class="card"><div id="{k}" class="plot"></div></div>' for k in figs)
    js="\n".join(f'Plotly.newPlot("{k}",{json.dumps(f["data"])},{json.dumps(f["layout"])},{{displayModeBar:false,responsive:true}});' for k,f in figs.items())
    return f"""<!doctype html><html lang="en"><head><meta charset="utf-8">
<meta name="viewport" content="width=device-width, initial-scale=1">
<title>Structural E. coli — does the cell fit?</title>
<script src="https://cdn.jsdelivr.net/npm/plotly.js-dist-min@2.35.2/plotly.min.js"></script>
<style>
:root {{ --bg:#fff; --fg:#111; --muted:#555; --card:#f7f7f8; --line:#e5e5e7; }}
@media (prefers-color-scheme: dark) {{ :root {{ --bg:#111317; --fg:#e8e8ea; --muted:#9aa0a6; --card:#1a1d22; --line:#2a2d33; }} }}
*{{box-sizing:border-box}} body{{margin:0;background:var(--bg);color:var(--fg);font:15px/1.5 system-ui,-apple-system,sans-serif}}
.wrap{{max-width:1000px;margin:0 auto;padding:28px 16px 60px}}
h1{{font-size:26px;margin:0 0 4px}} .sub{{color:var(--muted);margin:0 0 24px}}
.tiles{{display:grid;grid-template-columns:repeat(auto-fit,minmax(170px,1fr));gap:12px;margin:0 0 26px}}
.tile{{background:var(--card);border:1px solid var(--line);border-radius:12px;padding:14px 16px}}
.tl{{font-size:12px;color:var(--muted);text-transform:uppercase;letter-spacing:.04em}}
.tv{{font-size:26px;font-weight:650;margin:4px 0 2px}} .ts{{font-size:12px;color:var(--muted)}}
.card{{background:var(--card);border:1px solid var(--line);border-radius:12px;padding:8px;margin:0 0 18px}}
.plot{{width:100%}} .note{{color:var(--muted);font-size:13px;border-left:3px solid var(--line);padding:4px 0 4px 12px;margin:18px 0}}
</style></head><body><div class="wrap">
<h1>Structural E. coli — does the simulated cell physically fit?</h1>
<p class="sub">The whole-cell model's molecular census, packed into a real gram-negative envelope. All figures are real measurements over the s01 birth pack (2,122,997 placed, conservation 1.000).</p>
<div class="tiles">{th}</div>
{plots}
<p class="note"><b>Read together:</b> the census <b>physically fits</b> at physiological crowding (s03) — the model is not falsified by geometry. But the spatial <b>organization does not emerge</b> from counts + geometry alone: no nucleoid–ribosome exclusion (s04), landmarks present but not canonically localized and the membrane under-populated (s05), and free volume captures small-metabolite but not protein diffusion (s06). The 3D packs for every study are in the workbench <b>Explore</b> tab (Parsimony Viewer).</p>
<script>{js}</script>
</div></body></html>"""

def main():
    out = Path("reports/figures/structural-ecoli/structural_report.html")
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text(build_html())
    print(f"wrote {out}")

if __name__ == "__main__":
    main()
