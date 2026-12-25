"""nutrient-response rollup: one card + one figure across several media.

Unlike the per-condition cards, this phenotype aggregates MANY conditions (the
five growth media) into a single view: rows are `medium — axis`, columns are the
models (vEcoli reference + each candidate, graded pairwise vs vEcoli), and the
figure overlays each model's value across media. A model with no data for a
medium shows "awaiting run" — the column/series is never dropped.

Pure over already-read stats: `by_cond[cond][candidate_id]` is a matched `per_obs`
(the same shape eval_section consumes), carrying `init_ve`/`init_v2`/`median_rel`
per observable. Reading those stats off the existing run stores is the caller's
job (the render in Task 9); this module does not touch disk and does not re-run.
"""
from __future__ import annotations


def build_nutrient_response(spans, by_cond, *, axes, candidate_ids,
                            title="Nutrient response — growth & biomass across media"):
    """Return (section_dict, figure_html).

    - ``spans``        : ordered condition names (media).
    - ``by_cond``      : {cond: {candidate_id: per_obs_matched}}.
    - ``axes``         : observable keys to show (rows = span x axis).
    - ``candidate_ids``: the non-reference models, in display order.
    """
    from scripts.comparison_report_card import _candidate_cell, _med, OBS_LABEL
    from scripts._compare.charts import build_study_figure

    rows = []
    # one figure series per model (vEcoli + candidates); x = medium index.
    series_by_model = {"vecoli": []}
    for c in candidate_ids:
        series_by_model[c] = []

    fig_axis = axes[0] if axes else None
    for i, cond in enumerate(spans):
        series = by_cond.get(cond) or {}
        awaiting = {c: not any((series.get(c) or {}).get(o) for o in axes)
                    for c in candidate_ids}
        for obs in axes:
            # shared vEcoli reference value: from the first candidate that ran.
            ve_val = None
            for c in candidate_ids:
                sts = (series.get(c) or {}).get(obs) or []
                if sts:
                    ve_val = _med(sts, "init_ve")
                    break
            rows.append({
                "label": f"{cond} — {OBS_LABEL.get(obs, obs)}",
                "ve": (f"{ve_val:.4g}" if ve_val is not None else "—"),
                "cells": [_candidate_cell((series.get(c) or {}).get(obs, []),
                                          awaiting=awaiting[c])
                          for c in candidate_ids],
            })
        # figure points for the primary axis.
        if fig_axis is not None:
            ref_added = False
            for c in candidate_ids:
                sts = (series.get(c) or {}).get(fig_axis) or []
                if sts:
                    series_by_model[c].append((float(i), _med(sts, "init_v2")))
                    if not ref_added:
                        series_by_model["vecoli"].append((float(i), _med(sts, "init_ve")))
                        ref_added = True

    section = {"title": title,
               "desc": "Each medium graded pairwise vs the vEcoli reference "
                       "(5% within / 10% drift). A model with no run for a medium "
                       "shows 'awaiting run'.",
               "rows": rows, "candidate_ids": list(candidate_ids)}
    fig = build_study_figure(series_by_model, kind="nutrient-response",
                             x_label="medium (index)")
    return section, fig
