"""Performance card — per-arm computational cost across the three models.

Unlike the biology phenotype cards (which read observables from the run stores),
this card reads per-arm perf records — wall-clock and peak RSS captured by
run_comparison_ensemble and written as {id}_perf.json sidecars. It renders the
same symmetric 3-column layout: each model's median per-seed wall-clock and its
peak RSS, with an honest 'awaiting run' for any arm that has no perf sidecar yet.

Honesty rule (same as scaffolded.py): a model with no perf record carries the
literal 'awaiting run', never a fabricated number — a plausible-looking fake
third column is worse than an empty one.
"""
from __future__ import annotations

import html as _html
from statistics import median


def _seed_values(rec, key):
    """The per-seed values for `key` in a perf record, skipping None/absent."""
    seeds = (rec or {}).get("seeds") or []
    return [s[key] for s in seeds if isinstance(s, dict) and s.get(key) is not None]


def build_performance_section(perf_by_model: dict) -> dict:
    """Return a section dict (html form) for the performance study.

    `perf_by_model` maps model id -> perf record (the run_comparison_ensemble
    ensemble dict) or None when that arm has not been run. Present arms show
    median per-seed wall-clock (s) and peak RSS (MB); missing arms show
    'awaiting run'.
    """
    from scripts._compare.theme import MODEL_ORDER, MODEL_COLORS

    muted = "#6b7280"
    label = {"vecoli": "vEcoli", "v2ecoli": "v2ecoli",
             "viva_ecoli_core": "viva_ecoli_core"}

    def _swatch(m):
        return (f'<span style="display:inline-block;width:8px;height:8px;'
                f'border-radius:2px;background:{MODEL_COLORS.get(m, muted)};'
                f'margin-right:5px"></span>')

    rows = []
    any_run = False
    for m in MODEL_ORDER:
        rec = perf_by_model.get(m)
        walls = _seed_values(rec, "wall_seconds")
        rsses = _seed_values(rec, "peak_rss_mb")
        if walls:
            any_run = True
            wall_cell = f"{median(walls):.1f} s"
            rss_cell = f"{max(rsses):.0f} MB" if rsses else "n/a"
        else:
            wall_cell = rss_cell = f'<span style="color:{muted}">awaiting run</span>'
        rows.append(
            f'<tr><td style="padding:2px 10px">{_swatch(m)}'
            f'{_html.escape(label.get(m, m))}</td>'
            f'<td style="padding:2px 10px">{wall_cell}</td>'
            f'<td style="padding:2px 10px">{rss_cell}</td></tr>')

    table = ('<table style="border-collapse:collapse;font-size:13px">'
             '<thead><tr style="text-align:left">'
             '<th style="padding:2px 10px">model</th>'
             '<th style="padding:2px 10px">wall-clock (median / seed)</th>'
             '<th style="padding:2px 10px">peak RSS</th></tr></thead>'
             f'<tbody>{"".join(rows)}</tbody></table>')

    note = (f'<p style="color:{muted};font-size:12px;margin-top:8px">'
            'Computational cost on basal — median per-seed wall-clock and peak '
            'resident memory per arm. Each arm runs in its own interpreter; peak '
            'RSS is that process\u2019s high-water mark via '
            '<code>resource.getrusage</code>. Runtime and memory measure compute '
            'cost, not biology, so this column does not wait on the clean viva '
            'ParCa rebuild the phenotype studies need.</p>')
    if not any_run:
        note = (f'<p style="color:{muted};font-size:12px;margin-top:8px">'
                '<strong>Awaiting run</strong> — no arm has an instrumented perf '
                'record yet. Unblocked by a 3-engine basal run of '
                'run_comparison_ensemble (it now writes per-arm '
                '<code>{id}_perf.json</code> sidecars).</p>')

    return {
        "title": "Runtime & memory cost",
        "desc": "Do the three models cost the same to run — wall-clock and peak "
                "memory per generation?",
        "html": table + note,
    }
