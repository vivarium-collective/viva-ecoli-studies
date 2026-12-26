"""Cell-cycle / division figure for the cell-cycle-and-division study.

The phenotype studies share the basal run stores; cell-cycle's DISTINGUISHING
analysis is the GENERATION STRUCTURE those multi-generation runs already carry
— cycle duration and birth/division cell mass, read by segmenting cell_mass on
the ``_generation`` label (no new observable needed). This renders a per-model
summary (median cycle duration vs vEcoli, graded; birth & division mass; the
doubling ratio) plus a per-generation duration strip so the model's cycle
consistency is visible.

Reads the stores directly (``read_pbg_local`` + the generation label), so it is
grounded in the real runs, not a re-derived summary.
"""
from __future__ import annotations

import html as _html
import os

import numpy as np

from scripts._compare.media_figure import _band  # shared grade-band colors
from scripts.compare_matched_trajectories import read_pbg_local

_MODELS = [
    ("vecoli", "vEcoli"),
    ("v2ecoli", "v2ecoli"),
    ("viva_ecoli_core", "viva-ecoli-core"),
]
_SEEDS = (0, 1)


def _per_generation(store_dir: str, prefix: str) -> list[tuple[float, float, float]]:
    """(duration_min, birth_mass, division_mass) per generation, over all seeds."""
    rows: list[tuple[float, float, float]] = []
    for seed in _SEEDS:
        p = os.path.join(store_dir, f"{prefix}_seed{seed:02d}.zarr")
        if not os.path.isdir(p):
            continue
        d = read_pbg_local(p, ["cell_mass"])
        cm, gen = d.get("cell_mass"), d.get("_generation")
        if not cm or gen is None:
            continue
        t, v = np.asarray(cm[0], float), np.asarray(cm[1], float)
        gt, gv = np.asarray(gen[0], float), np.asarray(gen[1])
        for g in sorted(set(gv.tolist())):
            ts = gt[gv == g]
            if len(ts) < 2:
                continue
            sel = (t >= ts.min()) & (t <= ts.max())
            if sel.sum() < 2:
                continue
            dur = (t[sel].max() - t[sel].min()) / 60.0  # minutes
            rows.append((dur, float(v[sel][0]), float(v[sel][-1])))
    return rows


def _summary(rows: list[tuple[float, float, float]]) -> dict | None:
    if not rows:
        return None
    durs = [r[0] for r in rows]
    births = [r[1] for r in rows]
    divs = [r[2] for r in rows]
    return {
        "n_gen": len(rows),
        "cycle_min": float(np.median(durs)),
        "birth": float(np.median(births)),
        "division": float(np.median(divs)),
        "ratio": float(np.median([d / b for d, b in zip(divs, births) if b])),
        "durs": durs,
    }


def _strip(durs: list[float], vmax: float, color: str) -> str:
    """A tiny per-generation duration bar strip (each bar = one generation)."""
    bars = []
    for d in durs:
        h = 0 if vmax <= 0 else max(3, int(100.0 * d / vmax))
        bars.append(
            f'<div title="{d:.0f} min" style="width:9px;height:{h}%;'
            f'background:{color};opacity:0.8;border-radius:1px"></div>'
        )
    return (
        '<div style="display:flex;align-items:flex-end;gap:2px;height:28px">'
        f'{"".join(bars)}</div>'
    )


def build_cycle_figure(store_dir: str) -> str | None:
    """Return the HTML fragment, or None if no model has multi-generation data."""
    summ = {}
    for prefix, _label in _MODELS:
        s = _summary(_per_generation(store_dir, prefix))
        if s:
            summ[prefix] = s
    if "vecoli" not in summ or len(summ) < 2:
        return None
    ref = summ["vecoli"]["cycle_min"]
    vmax = max((max(s["durs"]) for s in summ.values()), default=1.0)

    rows = []
    for prefix, label in _MODELS:
        s = summ.get(prefix)
        if not s:
            continue
        is_ref = prefix == "vecoli"
        delta = 0.0 if is_ref or ref <= 0 else 100.0 * abs(s["cycle_min"] - ref) / ref
        if is_ref:
            chip = ('<span style="background:#e2e8f0;color:#475569;padding:1px 6px;'
                    'border-radius:3px;font-size:11px">reference</span>')
        else:
            bg, fg = _band(delta)
            chip = (f'<span style="background:{bg};color:{fg};padding:1px 6px;'
                    f'border-radius:3px;font-size:11px;'
                    f'font-variant-numeric:tabular-nums">Δ {delta:.1f}%</span>')
        color = {"vecoli": "#7c3aed", "v2ecoli": "#2563eb",
                 "viva_ecoli_core": "#059669"}.get(prefix, "#64748b")
        rows.append(
            f'<tr>'
            f'<td style="padding:6px 8px;font-weight:600;font-size:12px;'
            f'color:{color};white-space:nowrap">{_html.escape(label)}</td>'
            f'<td style="padding:6px 8px;text-align:right;font-size:12px;'
            f'font-variant-numeric:tabular-nums">{s["cycle_min"]:.1f} min</td>'
            f'<td style="padding:6px 8px;text-align:center">{chip}</td>'
            f'<td style="padding:6px 8px;text-align:right;font-size:12px;'
            f'font-variant-numeric:tabular-nums">{s["birth"]:.0f}</td>'
            f'<td style="padding:6px 8px;text-align:right;font-size:12px;'
            f'font-variant-numeric:tabular-nums">{s["division"]:.0f}</td>'
            f'<td style="padding:6px 8px;text-align:center;font-size:12px;'
            f'font-variant-numeric:tabular-nums">{s["ratio"]:.2f}×</td>'
            f'<td style="padding:6px 8px">{_strip(s["durs"], vmax, color)}</td>'
            f'</tr>'
        )

    head = (
        '<tr style="color:#475569;font-size:11px;text-align:right">'
        '<th style="padding:4px 8px;text-align:left">model</th>'
        '<th style="padding:4px 8px">cycle (median)</th>'
        '<th style="padding:4px 8px;text-align:center">vs vEcoli</th>'
        '<th style="padding:4px 8px">birth mass</th>'
        '<th style="padding:4px 8px">division mass</th>'
        '<th style="padding:4px 8px;text-align:center">doubling</th>'
        '<th style="padding:4px 8px;text-align:left">per-generation duration</th></tr>'
    )
    legend = (
        '<div style="font-size:11px;margin-top:6px;color:#475569">'
        'Cycle duration vs vEcoli: '
        '<span style="background:#dcfce7;color:#166534;padding:1px 6px;'
        'border-radius:3px">≤5%</span> '
        '<span style="background:#fef9c3;color:#854d0e;padding:1px 6px;'
        'border-radius:3px">5–10%</span> '
        '<span style="background:#fee2e2;color:#991b1b;padding:1px 6px;'
        'border-radius:3px">&gt;10%</span>'
        ' · masses in fg; doubling = division ÷ birth (≈2× = clean division)</div>'
    )
    return (
        '<div class="study-figure" data-kind="cell-cycle-and-division">'
        '<div style="font-size:12px;color:#334155;margin-bottom:4px">'
        'Division read from the multi-generation runs by segmenting cell mass on '
        'the generation label — median over all generations and seeds.</div>'
        '<table style="border-collapse:collapse;border:1px solid #e2e8f0;width:100%">'
        f'{head}{"".join(rows)}</table>{legend}</div>'
    )
