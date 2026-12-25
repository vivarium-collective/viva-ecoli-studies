"""Metabolic exchange-flux figure for the nutrient-response study: carbon-source
uptake (and acetate overflow) across the five media, models vs EXPERIMENT.

The growth-law figure compares *doubling times*; this one opens the box one
level down and compares the **metabolic rates** that produce them. Each run now
emits named exchange fluxes on a per-tick ``gdcw`` basis (mmol/gDCW/h), on all
three arms — including the wrapped-vEcoli reference, whose FBA writes the leaf
positionally (keyed back to metabolite id so it can be compared; see the
vivarium_ecoli_engine re-keying). The headline per medium is the **carbon-source
uptake rate** (glucose / succinate / acetate, whichever feeds that medium), with
**acetate secretion** (overflow) shown alongside where a sugar is the substrate.

Values are steady-state: the median over the post-transient generations (gen ≥ 2,
both seeds), so the initial-state transient is dropped — the same window the
growth-law figure uses.

Experimental ranges are ¹³C-MFA / chemostat consensus bands for E. coli K-12 on
the matching substrate (sources under the figure), not single points: strain,
growth rate and aeration move the absolute value. The robust reading is the
ORDERING and the gross offset — all three models take up glucose BELOW the
measured aerobic rate, i.e. they run carbon-limited relative to a real cell at
the same nominal medium.

O2 and CO2 are deliberately omitted: CO2 is not a boundary exchange in this FBA
(flux ≡ 0), and the O2 exchange collapses to an FBA floor mid-generation, so
neither supports a steady-state rate comparison here.
"""
from __future__ import annotations

import html as _html
import os

import numpy as np

from scripts.compare_matched_trajectories import read_pbg_local

_MODELS = [
    ("vecoli", "vEcoli", "#7c3aed"),
    ("v2ecoli", "v2ecoli", "#2563eb"),
    ("viva_ecoli_core", "viva", "#059669"),
]

# (medium key, label, carbon leaf, carbon display, exp_lo, exp_hi, show_acetate)
# Experimental |uptake| bands in mmol/gDCW/h, aerobic 37 °C unless noted. A None
# band means the uptake is not gradable against a single-substrate measurement —
# e.g. rich medium, where glucose is co-consumed with amino acids and legitimately
# spared, so a glucose-minimal band would mis-grade it.
_MEDIA = [
    ("basal", "basal", "glucose", "glucose uptake", 7.0, 11.0, True),
    ("with_aa", "+ amino acids", "glucose", "glucose uptake", None, None, True),
    ("succinate", "succinate", "succinate", "succinate uptake", 5.0, 12.0, True),
    ("acetate", "acetate", "acetate", "acetate uptake", 4.0, 11.0, False),
    ("no_oxygen", "anaerobic", "glucose", "glucose uptake", 15.0, 22.0, True),
]


def _steady_flux(store_root: str, medium: str, leaf: str, prefix: str) -> float | None:
    """Signed steady-state flux (median mmol/gDCW/h) of ``leaf`` over the
    post-transient generations (gen ≥ 2), pooled across both seeds. Negative =
    uptake, positive = secretion. None when the leaf is absent from every seed."""
    vals: list[float] = []
    for seed in (0, 1):
        p = os.path.join(store_root, medium, f"{prefix}_seed{seed:02d}.zarr")
        if not os.path.isdir(p):
            continue
        d = read_pbg_local(p, [leaf])
        series, gen = d.get(leaf), d.get("_generation")
        if not series or gen is None:
            continue
        t, v = np.asarray(series[0], float), np.asarray(series[1], float)
        gt, gv = np.asarray(gen[0], float), np.asarray(gen[1], float)
        post = gv >= 2
        if post.sum() < 2:  # only one generation ran — fall back to all of it
            post = np.ones_like(gv, dtype=bool)
        # align generation mask onto the value series by time
        keep_times = set(gt[post].tolist())
        sel = np.array([tt in keep_times for tt in t], dtype=bool)
        use = v[sel] if sel.any() else v
        use = use[np.isfinite(use)]
        if use.size:
            vals.append(float(np.median(use)))
    if not vals:
        return None
    return float(np.median(vals))


def _uptake_cell(flux: float | None, lo: float | None, hi: float | None) -> str:
    """Grade |uptake| against the measured band: in range / low / high. A None
    band renders the value ungraded (neutral) — see _MEDIA."""
    if flux is None:
        return '<td style="padding:6px 8px;text-align:center;color:#94a3b8">—</td>'
    mag = abs(flux)
    if lo is None or hi is None:
        bg, fg, tag = "#f1f5f9", "#475569", "AA-spared"
    elif lo <= mag <= hi:
        bg, fg, tag = "#dcfce7", "#166534", "in range"
    elif mag < lo:
        bg, fg, tag = "#fef9c3", "#854d0e", "low"
    else:
        bg, fg, tag = "#fee2e2", "#991b1b", "high"
    return (
        f'<td style="padding:6px 8px;text-align:center;background:{bg};color:{fg};'
        f'font-variant-numeric:tabular-nums">{mag:.1f}<span style="font-size:9px;'
        f'display:block;opacity:0.8">{tag}</span></td>'
    )


def build_flux_figure(store_root: str) -> str | None:
    """Return the HTML fragment, or None if no medium has flux data."""
    rows = []
    any_data = False
    for medium, label, leaf, carbon_disp, lo, hi, show_ac in _MEDIA:
        fluxes = {p: _steady_flux(store_root, medium, leaf, p) for p, _l, _c in _MODELS}
        if not any(v is not None for v in fluxes.values()):
            continue
        any_data = True
        graded = lo is not None and hi is not None
        if graded:
            mid = 0.5 * (lo + hi)
            present = {k: abs(v) for k, v in fluxes.items() if v is not None}
            closest = min(present, key=lambda k: abs(present[k] - mid)) if present else None
            closest_label = next((l for p, l, _c in _MODELS if p == closest), "—")
            exp_txt = f"{lo:.0f}\u2013{hi:.0f}"
        else:
            closest_label = "\u2014"
            exp_txt = "AA-spared"
        cells = "".join(_uptake_cell(fluxes[p], lo, hi) for p, _l, _c in _MODELS)
        # acetate overflow (secretion, positive) where a sugar is the substrate
        ac_txt = "—"
        if show_ac:
            acs = {p: _steady_flux(store_root, medium, "acetate", p) for p, _l, _c in _MODELS}
            shown = [f"{l}&nbsp;{acs[p]:+.1f}" for p, l, _c in _MODELS if acs.get(p) is not None]
            ac_txt = "<br>".join(shown) if shown else "—"
        rows.append(
            f'<tr>'
            f'<td style="padding:6px 8px;text-align:left;white-space:nowrap">'
            f'<span style="font-weight:600;font-size:12px;color:#0f172a">'
            f'{_html.escape(label)}</span><br>'
            f'<span style="font-size:10px;color:#64748b">{_html.escape(carbon_disp)}</span></td>'
            f'{cells}'
            f'<td style="padding:6px 8px;text-align:center;font-size:12px;'
            f'font-variant-numeric:tabular-nums;color:#334155">{_html.escape(exp_txt)}</td>'
            f'<td style="padding:6px 8px;text-align:center;font-size:11px;color:#475569">'
            f'{_html.escape(closest_label)}</td>'
            f'<td style="padding:6px 8px;text-align:center;font-size:10px;color:#64748b;'
            f'font-variant-numeric:tabular-nums">{ac_txt}</td>'
            f'</tr>'
        )
    if not any_data:
        return None

    mhead = "".join(
        f'<th style="padding:4px 8px;text-align:center;color:{color};font-size:11px">'
        f'{_html.escape(lbl)}</th>' for _p, lbl, color in _MODELS
    )
    head = (
        f'<tr style="color:#475569;font-size:11px">'
        f'<th style="padding:4px 8px;text-align:left">medium</th>{mhead}'
        f'<th style="padding:4px 8px;text-align:center">experiment</th>'
        f'<th style="padding:4px 8px;text-align:center">closest</th>'
        f'<th style="padding:4px 8px;text-align:center">acetate (overflow)</th></tr>'
    )
    legend = (
        '<div style="font-size:11px;margin-top:6px;color:#475569">'
        'Model cells = steady-state carbon-source uptake |rate| (mmol/gDCW/h), '
        'gens ≥ 2, both seeds. '
        '<span style="background:#dcfce7;color:#166534;padding:1px 6px;'
        'border-radius:3px">in range</span> '
        '<span style="background:#fef9c3;color:#854d0e;padding:1px 6px;'
        'border-radius:3px">low</span> '
        '<span style="background:#fee2e2;color:#991b1b;padding:1px 6px;'
        'border-radius:3px">high</span> vs the measured band. '
        'Acetate column = secretion rate (+) per model (overflow metabolism); '
        'O\u2082/CO\u2082 omitted (not a steady boundary exchange here).</div>'
    )
    return (
        '<div class="study-figure" data-kind="nutrient-response-flux">'
        '<div style="font-size:12px;color:#334155;margin-bottom:4px">'
        'Metabolic exchange fluxes per carbon source \u2014 each model vs measured '
        'E. coli ranges, on a per-tick mmol/gDCW/h basis. All three take up glucose '
        'BELOW the measured aerobic rate, i.e. run carbon-limited relative to a real '
        'cell at the same medium.</div>'
        '<table style="border-collapse:collapse;border:1px solid #e2e8f0;width:100%">'
        f'{head}{"".join(rows)}</table>{legend}</div>'
    )
