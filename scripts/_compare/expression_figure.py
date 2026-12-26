"""Expression-machinery figure for the gene-expression-proteome study.

The phenotype studies share the same basal run stores; gene-expression's
DISTINGUISHING analysis is the TRANSCRIPTION/TRANSLATION machinery — the active
RNAP and active ribosome counts — plus the aggregate protein/RNA mass as a
coarse proteome/transcriptome proxy. The per-axis trajectory figure can only
draw the five "mass" observables (its reader's OBSERVABLES subset excludes
active_RNAP / active_ribosome), so a trajectory view here would silently fall
back to protein/RNA and REPEAT biomass-composition.

This renders a compact grouped-bar instead, reading the already-graded basal
column from ``<out>/_grade/combined.json``: for each expression observable, one
bar per candidate = gen-1 median |Δ| vs vEcoli, colored by the shared grade
bands. active_RNAP / active_ribosome appear NOWHERE else in the investigation,
so the figure is genuinely this study's own.
"""
from __future__ import annotations

import html as _html
import json
from pathlib import Path

from scripts._compare.media_figure import _band  # shared grade-band colors

# Order matters: machinery first (the distinguishing axes), then the proteome
# proxies, so the figure reads as "expression machinery, with bulk context".
_EXPR_AXES = [
    ("active_RNAP", "active RNAP (transcription)"),
    ("active_ribosome", "active ribosome (translation)"),
    ("protein_mass", "protein mass (proteome)"),
    ("rna_mass", "RNA mass (transcriptome)"),
]
_CAND_LABEL = {"v2ecoli": "v2ecoli", "viva_ecoli_core": "viva-ecoli-core"}
_CAND_COLOR = {"v2ecoli": "#2563eb", "viva_ecoli_core": "#7c3aed"}


def _bar(pct: float, max_pct: float, color: str) -> str:
    width = 0 if max_pct <= 0 else min(100.0, 100.0 * float(pct) / max_pct)
    bg, fg = _band(float(pct))
    return (
        f'<div style="display:flex;align-items:center;gap:6px;margin:2px 0">'
        f'<div style="flex:1;background:#f1f5f9;border-radius:3px;height:16px;'
        f'position:relative;overflow:hidden">'
        f'<div style="width:{width:.1f}%;height:100%;background:{color};'
        f'opacity:0.85"></div></div>'
        f'<span style="min-width:72px;font-size:11px;background:{bg};color:{fg};'
        f'padding:1px 6px;border-radius:3px;text-align:center;'
        f'font-variant-numeric:tabular-nums">{float(pct):.1f}%</span></div>'
    )


def build_expression_figure(grade_json: str | Path, condition: str = "basal") -> str | None:
    """Return the HTML fragment, or None if the grade file / basal column is absent."""
    p = Path(grade_json)
    if not p.exists():
        return None
    data = json.loads(p.read_text())
    cand = data.get("candidates") or {}
    if not cand:
        return None
    order = [c for c in ("v2ecoli", "viva_ecoli_core") if c in cand] + \
            [c for c in cand if c not in ("v2ecoli", "viva_ecoli_core")]
    # Scale all bars to one shared max so lengths are comparable across axes.
    vals = [cand[c].get(condition, {}).get(a)
            for c in order for a, _ in _EXPR_AXES]
    vals = [float(v) for v in vals if v is not None]
    if not vals:
        return None
    max_pct = max(max(vals), 10.0)  # keep the 10% mismatch line meaningful

    rows = []
    for axis_id, axis_label in _EXPR_AXES:
        bars = []
        for c in order:
            pct = cand[c].get(condition, {}).get(axis_id)
            if pct is None:
                continue
            bars.append(
                f'<div style="font-size:10px;color:{_CAND_COLOR.get(c, "#475569")};'
                f'margin-bottom:1px">{_html.escape(_CAND_LABEL.get(c, c))}</div>'
                + _bar(pct, max_pct, _CAND_COLOR.get(c, "#64748b"))
            )
        if not bars:
            continue
        rows.append(
            f'<div style="margin:8px 0">'
            f'<div style="font-size:12px;font-weight:600;color:#0f172a;'
            f'margin-bottom:2px">{_html.escape(axis_label)}</div>'
            f'{"".join(bars)}</div>'
        )

    legend = (
        '<div style="font-size:11px;margin-top:6px;color:#475569">'
        '<span style="background:#dcfce7;color:#166534;padding:1px 6px;'
        'border-radius:3px">≤5% within tol</span> '
        '<span style="background:#fef9c3;color:#854d0e;padding:1px 6px;'
        'border-radius:3px">5–10% drift</span> '
        '<span style="background:#fee2e2;color:#991b1b;padding:1px 6px;'
        'border-radius:3px">&gt;10% mismatch</span>'
        ' · bar = median |Δ| vs vEcoli (reference, 0% by construction)</div>'
    )
    return (
        '<div class="study-figure" data-kind="gene-expression-machinery">'
        '<div style="font-size:12px;color:#334155;margin-bottom:2px">'
        'Bulk expression machinery on basal — active RNAP &amp; ribosome counts '
        '(unique to this study) plus aggregate protein/RNA mass, each model vs '
        'the vEcoli reference.</div>'
        f'{"".join(rows)}{legend}</div>'
    )
