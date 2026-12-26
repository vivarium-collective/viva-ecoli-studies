"""nutrient-response: a cross-media rollup study. It spans the five media and
renders one card (media x axis rows, a column per model, graded vs vEcoli) + one
overlaid figure (a model series across media). A model missing a medium shows
'awaiting run', never a dropped column/series.
"""
from __future__ import annotations

from scripts._compare.study_spec import load_study
from scripts._compare.report_cards import _sections_to_html
from scripts._compare.report_cards.nutrient_response import build_nutrient_response

MEDIA = ["basal", "with_aa", "acetate", "succinate", "no_oxygen"]


def _stat(ve, v2, rel):
    return {"init_t": 0.0, "init_ve": ve, "init_v2": v2, "init_rel": (v2 - ve) / ve,
            "v2_mean": v2, "ve_mean": ve, "median_rel": rel, "max_rel": rel,
            "n": 10, "seed": 0}


def _growth(ve, v2, rel):
    return {"instantaneous_growth_rate": [_stat(ve, v2, rel)]}


def test_spans_parse():
    s = load_study("nutrient-response")
    assert s.phenotype == "nutrient-response"
    assert s.spans == MEDIA
    assert s.candidate_ids == ["v2ecoli", "viva_ecoli_core"]


def test_rollup_media_by_models_with_awaiting_run():
    by_cond = {}
    for cond in MEDIA:
        by_cond[cond] = {
            "v2ecoli": _growth(1.0, 1.02, 0.02),                       # all media
            "viva_ecoli_core": _growth(1.0, 1.05, 0.05) if cond == "basal" else {},
        }
    section, fig = build_nutrient_response(
        MEDIA, by_cond, axes=["instantaneous_growth_rate"],
        candidate_ids=["v2ecoli", "viva_ecoli_core"])
    html = _sections_to_html([section]) + fig
    for cond in MEDIA:                                 # every medium present
        assert cond in html
    # three model columns in the card (vEcoli ref + two candidates)
    assert section["candidate_ids"] == ["v2ecoli", "viva_ecoli_core"]
    assert "vEcoli (ref)" in html
    assert ">v2ecoli<" in html and ">viva_ecoli_core<" in html
    # viva has only basal → awaiting run elsewhere (card) and in the figure legend
    assert "awaiting run" in html.lower()
    # v2ecoli graded within_tol on basal growth (2% vs vEcoli)
    assert "✓" in html  # within-tolerance glyph present somewhere
