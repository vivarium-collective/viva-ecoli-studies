"""One overlaid figure per study, with a series for EVERY investigation model.

A model with no data still appears in the legend labeled 'awaiting run' (no
plotted line) — the figure is never a silent 2-model view. Series are colored and
ordered from the single MODEL_ORDER/MODEL_COLORS source.
"""
from __future__ import annotations

from scripts._compare.charts import build_study_figure
from scripts._compare.theme import MODEL_ORDER, MODEL_COLORS


def test_build_study_figure_series_per_model_with_awaiting_run():
    series = {
        "vecoli": [(0.0, 1.0), (1.0, 2.0)],
        "v2ecoli": [(0.0, 1.0), (1.0, 2.1)],
        "viva_ecoli_core": [],          # no data → awaiting run, not omitted
    }
    html = build_study_figure(series, kind="trajectory")
    for m in MODEL_ORDER:               # every model present in the legend
        assert m in html
    assert "awaiting run" in html.lower()
    # models with data carry their fixed color
    assert MODEL_COLORS["vecoli"] in html
    assert MODEL_COLORS["v2ecoli"] in html
    # fixed order: reference first, then candidates
    assert html.index("vecoli") < html.index("v2ecoli") < html.index("viva_ecoli_core")


def test_build_study_figure_all_models_present_even_with_no_data():
    series = {"vecoli": [], "v2ecoli": [], "viva_ecoli_core": []}
    html = build_study_figure(series, kind="trajectory")
    assert html.lower().count("awaiting run") == 3
    for m in MODEL_ORDER:
        assert m in html


def test_series_by_model_pulls_every_declared_model():
    """Figure materialization: _series_by_model turns a trajectory per_obs[obs]
    dict into {model_id: [(t,v)]} for vEcoli + primary + every extra model."""
    import numpy as np
    from scripts.comparison_report_card import _series_by_model

    t = np.array([0.0, 1.0, 2.0])
    obs_dict = {
        "ve": [(t, np.array([1.0, 1.1, 1.2]))],
        "v2": [(t, np.array([1.0, 1.05, 1.1]))],
        "extra": [{"name": "viva_ecoli_core",
                   "traces": [(t, np.array([0.9, 0.95, 1.0]))], "color": "#2563eb"}],
    }
    s = _series_by_model(obs_dict, "v2ecoli")
    assert set(s) == {"vecoli", "v2ecoli", "viva_ecoli_core"}
    assert s["viva_ecoli_core"][0] == (0.0, 0.9)
    assert len(s["vecoli"]) == 3
