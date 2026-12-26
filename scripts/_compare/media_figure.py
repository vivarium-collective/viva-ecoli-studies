"""Five-media comparison figure for the nutrient-response study.

The phenotype studies all read the SAME shared run stores; nutrient-response's
DISTINGUISHING analysis is cross-environment: the three models run in all five
media (basal, +AA, succinate, acetate, anaerobic) and we ask whether each
candidate tracks the vEcoli reference *in every environment*, not just basal.

This renders one agreement grid per candidate — rows = media, columns =
observables, each cell the gen-1 median |Δ| vs vEcoli, colored by the shared
grade bands (<=5% within tol / 5-10% drift / >10% mismatch). It reads the
already-graded cross-media summary at ``<out>/_grade/combined.json`` (derived
from the real per-condition runs), so it never re-reads a store or re-derives a
number.
"""
from __future__ import annotations

import html as _html
import json
from pathlib import Path

# vEcoli is the reference (0% by construction); candidates are graded against it.
_CAND_LABEL = {"v2ecoli": "v2ecoli", "viva_ecoli_core": "viva-ecoli-core"}
_COND_LABEL = {
    "basal": "basal (glucose)",
    "with_aa": "+ amino acids",
    "succinate": "succinate",
    "acetate": "acetate",
    "no_oxygen": "anaerobic",
}
_AXIS_LABEL = {
    "cell_mass": "cell mass",
    "dry_mass": "dry mass",
    "protein_mass": "protein",
    "rna_mass": "RNA",
    "instantaneous_growth_rate": "growth rate",
    "active_RNAP": "active RNAP",
    "active_ribosome": "active ribosome",
}


def _band(pct: float) -> tuple[str, str]:
    """(bg, fg) for a median |Δ|% under the shared grade bands."""
    if pct <= 5.0:
        return "#dcfce7", "#166534"   # within tol — green
    if pct <= 10.0:
        return "#fef9c3", "#854d0e"   # drift — amber
    return "#fee2e2", "#991b1b"       # mismatch — red


def _grid(cand_id: str, data: dict, conditions: list[str], axes: list[str]) -> str:
    rows = []
    head = "".join(
        f'<th style="padding:4px 6px;font-weight:600;text-align:center;'
        f'font-size:11px;color:#475569">{_html.escape(_AXIS_LABEL.get(a, a))}</th>'
        for a in axes
    )
    rows.append(
        f'<tr><th style="padding:4px 8px;text-align:left;font-size:11px;'
        f'color:#475569">medium \\ observable</th>{head}</tr>'
    )
    per_cond = data.get(cand_id, {})
    for cond in conditions:
        cells = []
        for a in axes:
            pct = per_cond.get(cond, {}).get(a)
            if pct is None:
                cells.append('<td style="padding:5px 6px;text-align:center;'
                             'color:#94a3b8">—</td>')
                continue
            bg, fg = _band(float(pct))
            cells.append(
                f'<td style="padding:5px 6px;text-align:center;background:{bg};'
                f'color:{fg};font-variant-numeric:tabular-nums;font-size:11px">'
                f'{float(pct):.1f}%</td>'
            )
        rows.append(
            f'<tr><td style="padding:5px 8px;text-align:left;font-weight:600;'
            f'font-size:11px;color:#0f172a;white-space:nowrap">'
            f'{_html.escape(_COND_LABEL.get(cond, cond))}</td>{"".join(cells)}</tr>'
        )
    return (
        f'<div style="margin:10px 0 4px">'
        f'<div style="font-size:12px;font-weight:600;color:#0f172a;margin-bottom:4px">'
        f'{_html.escape(_CAND_LABEL.get(cand_id, cand_id))} vs vEcoli — '
        f'median |Δ| per medium</div>'
        f'<table style="border-collapse:collapse;border:1px solid #e2e8f0">'
        f'{"".join(rows)}</table></div>'
    )


def build_media_figure(grade_json: str | Path) -> str | None:
    """Return the HTML fragment, or None if the cross-media grade file is absent."""
    p = Path(grade_json)
    if not p.exists():
        return None
    data = json.loads(p.read_text())
    conds = list(data.get("conditions") or [])
    axes = list(data.get("axes") or [])
    cand = data.get("candidates") or {}
    if not conds or not axes or not cand:
        return None
    # Keep candidates in a stable, reference-first order.
    order = [c for c in ("v2ecoli", "viva_ecoli_core") if c in cand] + \
            [c for c in cand if c not in ("v2ecoli", "viva_ecoli_core")]
    grids = "".join(_grid(c, cand, conds, axes) for c in order)
    legend = (
        '<div style="font-size:11px;margin-top:6px;color:#475569">'
        '<span style="background:#dcfce7;color:#166534;padding:1px 6px;'
        'border-radius:3px">≤5% within tol</span> '
        '<span style="background:#fef9c3;color:#854d0e;padding:1px 6px;'
        'border-radius:3px">5–10% drift</span> '
        '<span style="background:#fee2e2;color:#991b1b;padding:1px 6px;'
        'border-radius:3px">&gt;10% mismatch</span>'
        ' · vEcoli is the reference (0% by construction)</div>'
    )
    return (
        '<div class="study-figure" data-kind="nutrient-response-media">'
        '<div style="font-size:12px;color:#334155;margin-bottom:2px">'
        'Each candidate run in all five media; cells are the gen-1 median |Δ| '
        'against the vEcoli reference in that environment.</div>'
        f'{grids}{legend}</div>'
    )
