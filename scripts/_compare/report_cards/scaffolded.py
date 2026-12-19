"""Honest placeholder render for a scaffolded phenotype study.

A scaffolded study has no readable observable yet (no engine emits it, or the
run protocol does not exist). Its card states the question, lists all three
models as "awaiting observable", and shows the single thing that would unblock
it. It carries NO numbers and NO verdict glyphs — a plausible-looking fake third
column (or a fabricated grade) would be worse than an empty one.
"""
from __future__ import annotations

import html as _html


def build_scaffolded_section(spec) -> dict:
    """Return a section dict (html form) for a `status: scaffolded` study."""
    from scripts._compare.theme import MODEL_ORDER, MODEL_COLORS

    muted = "#6b7280"
    label = {"vecoli": "vEcoli", "v2ecoli": "v2ecoli",
             "viva_ecoli_core": "viva_ecoli_core"}

    def _swatch(m):
        return (f'<span style="display:inline-block;width:8px;height:8px;'
                f'border-radius:2px;background:{MODEL_COLORS.get(m, muted)};'
                f'margin-right:5px"></span>')

    rows = "".join(
        f'<tr><td style="padding:2px 10px">{_swatch(m)}'
        f'{_html.escape(label.get(m, m))}</td>'
        f'<td style="padding:2px 10px;color:{muted}">awaiting observable</td></tr>'
        for m in MODEL_ORDER)
    table = ('<table style="border-collapse:collapse;font-size:13px">'
             '<thead><tr style="text-align:left">'
             '<th style="padding:2px 10px">model</th>'
             '<th style="padding:2px 10px">state</th></tr></thead>'
             f'<tbody>{rows}</tbody></table>')
    unblock = _html.escape(str(getattr(spec, "unblocked_by", "") or ""))
    note = (f'<p style="color:{muted};font-size:12px;margin-top:8px">'
            f'<strong>Scaffolded</strong> — not yet populatable. '
            f'Unblocked by: {unblock}</p>')
    return {
        "title": f"{getattr(spec, 'title', '') or spec.name} — scaffolded",
        "desc": _html.escape(str(getattr(spec, "question", "") or "")),
        "html": table + note,
    }
