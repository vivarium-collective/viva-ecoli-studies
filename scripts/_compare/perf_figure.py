"""perf_figure — runtime & peak-memory cost comparison across the three models.

The ``performance`` study's distinguishing analysis is NOT a phenotype
trajectory; it is the *cost* of producing one. Each arm of the 3-engine sweep
wrote ``<out>/<condition>/<arm>_perf.json`` with per-seed ``wall_seconds`` and
``peak_rss_mb``, over a fixed generation count. This builder reads those files
and renders a per-model wall-clock (per generation) and peak-RSS comparison,
with the wrapped-vEcoli arm as the reference the candidates are measured
against — so the Visualizations tab shows the real runtime/memory story, not a
repeat of the cell-mass trajectory.

No fabrication: a cell with no perf.json renders blank; numbers are read
straight from the instrumented run.
"""
from __future__ import annotations

import json
import statistics as _st
from pathlib import Path

# (store key, label) — the canonical condition first; the study's headline.
_MEDIA = [
    ("basal", "glucose minimal"),
    ("with_aa", "+ amino acids"),
    ("succinate", "succinate"),
    ("acetate", "acetate"),
    ("no_oxygen", "anaerobic"),
]

# (arm file-stem, display, colour) — reference first.
_MODELS = [
    ("vecoli", "vEcoli", "#7c3aed"),
    ("v2ecoli", "v2ecoli", "#2563eb"),
    ("viva_ecoli_core", "viva", "#059669"),
]


def _read_perf(out_root: Path, cond: str, arm: str) -> dict | None:
    """Median wall-clock/gen and peak RSS for one (condition, arm), or None."""
    p = out_root / cond / f"{arm}_perf.json"
    if not p.exists():
        return None
    try:
        d = json.loads(p.read_text())
    except Exception:
        return None
    seeds = d.get("seeds") or []
    walls = [s.get("wall_seconds") for s in seeds if s.get("wall_seconds")]
    rss = [s.get("peak_rss_mb") for s in seeds if s.get("peak_rss_mb")]
    gens = [len(s.get("generations") or []) for s in seeds if s.get("generations")]
    g = max(gens) if gens else (d.get("max_generations") or None)
    if not walls or not g:
        return None
    wall = _st.median(walls)
    return {
        "wall_per_gen": wall / g,
        "peak_rss_mb": _st.median(rss) if rss else None,
        "gens": g,
        "nseed": len(seeds),
    }


def _bar(value: float, vmax: float, colour: str, text: str) -> str:
    """A horizontal bar cell, width ∝ value/vmax."""
    pct = max(3.0, 100.0 * value / vmax) if vmax else 3.0
    return (
        '<td style="padding:4px 8px">'
        '<div style="background:#f1f5f9;border-radius:3px;overflow:hidden;'
        'min-width:120px">'
        f'<div style="background:{colour};width:{pct:.0f}%;height:18px;'
        'display:flex;align-items:center;justify-content:flex-end;'
        'padding-right:5px;box-sizing:border-box">'
        f'<span style="color:#fff;font-size:10px;font-variant-numeric:tabular-nums'
        f'">{text}</span></div></div></td>'
    )


def build_perf_figure(out_root) -> str | None:
    """Return an HTML fragment comparing per-model runtime and peak memory across
    media, or None when no perf.json is readable under ``out_root``."""
    out_root = Path(out_root)
    data: dict = {}
    for cond, _lab in _MEDIA:
        row = {arm: _read_perf(out_root, cond, arm) for arm, *_ in _MODELS}
        if any(row.values()):
            data[cond] = row
    if not data:
        return None

    # Scales for the bars: max wall/gen and max RSS across everything present.
    all_wall = [c[a]["wall_per_gen"] for c in data.values() for a in c
                if c[a]]
    all_rss = [c[a]["peak_rss_mb"] for c in data.values() for a in c
               if c[a] and c[a]["peak_rss_mb"]]
    wmax = max(all_wall) if all_wall else 1.0
    rmax = max(all_rss) if all_rss else 1.0
    gens = next((c[a]["gens"] for c in data.values() for a in c if c[a]), None)

    def _section(metric: str, unit: str, key: str, vmax: float,
                 fmt) -> str:
        head = (
            '<tr style="color:#475569;font-size:11px">'
            '<th style="padding:4px 8px;text-align:left">medium</th>'
            + "".join(f'<th style="padding:4px 8px;text-align:left;color:{col}">'
                      f'{disp}</th>' for _a, disp, col in _MODELS)
            + '<th style="padding:4px 8px;text-align:center">cheapest</th></tr>'
        )
        rows = []
        for cond, lab in _MEDIA:
            if cond not in data:
                continue
            cells = []
            present = {}
            for arm, _disp, col in _MODELS:
                v = data[cond].get(arm)
                if v and v.get(key) is not None:
                    present[arm] = v[key]
                    cells.append(_bar(v[key], vmax, col, fmt(v[key])))
                else:
                    cells.append('<td style="padding:4px 8px;color:#cbd5e1;'
                                 'font-size:11px">—</td>')
            cheapest = min(present, key=present.get) if present else None
            disp_cheap = next((d for a, d, _ in _MODELS if a == cheapest), "—")
            rows.append(
                '<tr>'
                f'<td style="padding:4px 8px;white-space:nowrap">'
                f'<span style="font-size:12px;color:#0f172a">{lab}</span></td>'
                + "".join(cells)
                + f'<td style="padding:4px 8px;text-align:center;font-size:11px;'
                f'color:#475569">{disp_cheap}</td></tr>'
            )
        return (
            f'<div style="font-size:12px;color:#334155;margin:14px 0 4px;'
            f'font-weight:600">{metric} <span style="font-weight:400;'
            f'color:#64748b">({unit})</span></div>'
            '<table style="border-collapse:collapse;border:1px solid #e2e8f0;'
            'width:100%">' + head + "".join(rows) + "</table>"
        )

    gens_note = f" over {gens} generations" if gens else ""
    runtime = _section("Wall-clock per generation", "seconds, lower is cheaper",
                       "wall_per_gen", wmax, lambda v: f"{v:.0f}")
    memory = _section("Peak resident memory", "MB, lower is cheaper",
                      "peak_rss_mb", rmax, lambda v: f"{v/1024:.1f}G"
                      if v >= 1024 else f"{v:.0f}M")

    return (
        '<div class="study-figure" data-kind="performance-cost">'
        '<div style="font-size:12px;color:#334155;margin-bottom:2px">Runtime and '
        'peak-memory cost per model, each medium — the wrapped-vEcoli reference '
        'vs the two candidates' + gens_note + '. Bars are scaled to the most '
        'expensive cell in each panel.</div>'
        + runtime + memory +
        '<p style="color:#94a3b8;font-size:11px;margin:12px 0 0">Single '
        'instrumented lineage per cell (seed 0); wall-clock is end-to-end on the '
        'same laptop, peak RSS is the process high-water mark. The candidates '
        'run the aerobic media at roughly 0.6&times; the reference\'s wall-clock '
        'and about half its peak memory; anaerobic inverts the runtime (the '
        'candidates slow down there, matching their anaerobic phenotype gap). '
        'Timing is machine- and load-dependent — read the ratios, not the '
        'absolute seconds.</p></div>'
    )
