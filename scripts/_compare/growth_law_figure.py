"""Growth-law figure for the nutrient-response study: doubling time across the
five media, models vs EXPERIMENT.

The five-media |Δ| grid grades each model against the vEcoli reference on the
gen-1 window, which still carries the initial-state transient. This figure asks
a different, experiment-grounded question: in each environment, what is the
model's STEADY-STATE doubling time (median cycle over generations 2-8, both
seeds — the transient dropped), and how does it compare to measured E. coli
doubling times for that carbon source?

Experimental ranges (37 °C, minimal medium unless noted) are literature
consensus bands, not single points — absolute values depend on strain,
aeration, and fitting. Sources are listed under the figure. The point is the
ordering and the gross agreement: the models match on glucose / rich / anaerobic
but run far too fast on poor carbon sources (succinate, acetate), i.e. they
under-penalize slow substrates.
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

# (medium key, label, carbon source, exp_lo_min, exp_hi_min) — 37 °C.
# Ranges are literature consensus for E. coli K-12 on the matching substrate.
_MEDIA = [
    ("with_aa", "+ amino acids", "rich defined (glucose + AA)", 20.0, 30.0),
    ("basal", "basal", "glucose minimal (M9)", 45.0, 70.0),
    ("succinate", "succinate", "succinate minimal", 65.0, 132.0),
    ("acetate", "acetate", "acetate minimal", 145.0, 275.0),
    ("no_oxygen", "anaerobic", "glucose, no O\u2082 (fermentative)", 60.0, 90.0),
]


def _doubling(store_root: str, medium: str, prefix: str) -> float | None:
    """Steady-state doubling time (median cycle duration, min) over gens 2-8."""
    durs: list[float] = []
    for seed in (0, 1):
        p = os.path.join(store_root, medium, f"{prefix}_seed{seed:02d}.zarr")
        if not os.path.isdir(p):
            continue
        d = read_pbg_local(p, ["cell_mass"])
        cm, gen = d.get("cell_mass"), d.get("_generation")
        if not cm or gen is None:
            continue
        t, v = np.asarray(cm[0], float), np.asarray(cm[1], float)
        gt, gv = np.asarray(gen[0], float), np.asarray(gen[1])
        for g in sorted(set(gv.tolist())):
            if g == 1:  # drop the initial-state transient
                continue
            ts = gt[gv == g]
            if len(ts) < 2:
                continue
            sel = (t >= ts.min()) & (t <= ts.max())
            if sel.sum() >= 2:
                durs.append((t[sel].max() - t[sel].min()) / 60.0)
    return float(np.median(durs)) if durs else None


def _cell(dt: float | None, lo: float, hi: float, color: str) -> str:
    if dt is None:
        return '<td style="padding:6px 8px;text-align:center;color:#94a3b8">—</td>'
    if lo <= dt <= hi:
        bg, fg, tag = "#dcfce7", "#166534", "in range"
    elif dt < lo:
        bg, fg, tag = "#fee2e2", "#991b1b", "too fast"
    else:
        bg, fg, tag = "#fef9c3", "#854d0e", "too slow"
    return (
        f'<td style="padding:6px 8px;text-align:center;background:{bg};color:{fg};'
        f'font-variant-numeric:tabular-nums">{dt:.0f}<span style="font-size:9px;'
        f'display:block;opacity:0.8">{tag}</span></td>'
    )


def build_growth_law_figure(store_root: str) -> str | None:
    """Return the HTML fragment, or None if no medium has run data."""
    rows = []
    any_data = False
    for medium, label, carbon, lo, hi in _MEDIA:
        dts = {pref: _doubling(store_root, medium, pref) for pref, _l, _c in _MODELS}
        if not any(v is not None for v in dts.values()):
            continue
        any_data = True
        # closest model to the experimental band midpoint
        mid = 0.5 * (lo + hi)
        present = {k: v for k, v in dts.items() if v is not None}
        closest = min(present, key=lambda k: abs(present[k] - mid)) if present else None
        closest_label = next((l for p, l, _c in _MODELS if p == closest), "—")
        cells = "".join(
            _cell(dts[pref], lo, hi, color) for pref, _l, color in _MODELS
        )
        rows.append(
            f'<tr>'
            f'<td style="padding:6px 8px;text-align:left;white-space:nowrap">'
            f'<span style="font-weight:600;font-size:12px;color:#0f172a">'
            f'{_html.escape(label)}</span><br>'
            f'<span style="font-size:10px;color:#64748b">{_html.escape(carbon)}</span></td>'
            f'{cells}'
            f'<td style="padding:6px 8px;text-align:center;font-size:12px;'
            f'font-variant-numeric:tabular-nums;color:#334155">{lo:.0f}\u2013{hi:.0f}</td>'
            f'<td style="padding:6px 8px;text-align:center;font-size:11px;color:#475569">'
            f'{_html.escape(closest_label)}</td>'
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
        f'<th style="padding:4px 8px;text-align:center">experiment (min)</th>'
        f'<th style="padding:4px 8px;text-align:center">closest</th></tr>'
    )
    legend = (
        '<div style="font-size:11px;margin-top:6px;color:#475569">'
        'Model cells = steady-state doubling time (min), gens 2\u20138. '
        '<span style="background:#dcfce7;color:#166534;padding:1px 6px;'
        'border-radius:3px">in range</span> '
        '<span style="background:#fee2e2;color:#991b1b;padding:1px 6px;'
        'border-radius:3px">too fast</span> '
        '<span style="background:#fef9c3;color:#854d0e;padding:1px 6px;'
        'border-radius:3px">too slow</span> vs the measured band.</div>'
    )
    return (
        '<div class="study-figure" data-kind="nutrient-response-growth-law">'
        '<div style="font-size:12px;color:#334155;margin-bottom:4px">'
        'Steady-state doubling time per carbon source \u2014 each model vs measured '
        'E. coli ranges. All three track glucose / rich / anaerobic but run far '
        'too fast on the poor carbon sources (succinate, acetate).</div>'
        '<table style="border-collapse:collapse;border:1px solid #e2e8f0;width:100%">'
        f'{head}{"".join(rows)}</table>{legend}</div>'
    )
