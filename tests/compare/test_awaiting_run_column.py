"""Every investigation model is always a column; a model with no data for a
condition renders an explicit 'awaiting run' marker (never omitted), grades
ungraded, and the other candidate is still graded against the vEcoli reference.
Plus: a single source of fixed model order + colors.
"""
from __future__ import annotations

from scripts._compare.report_cards import _sections_to_html
from scripts._compare.report_cards.standard import _standard_sections_and_axes


def _stat(init_ve, init_v2, median_rel, seed=0):
    return {"init_t": 0.0, "init_ve": init_ve, "init_v2": init_v2,
            "init_rel": (init_v2 - init_ve) / init_ve,
            "v2_mean": init_v2, "ve_mean": init_ve,
            "median_rel": median_rel, "max_rel": median_rel, "n": 10, "seed": seed}


def _per_obs(rel, init_ve=1000.0):
    init_v2 = init_ve * (1 + rel)
    obs = ["cell_mass", "dry_mass", "protein_mass", "rna_mass",
           "instantaneous_growth_rate"]
    return {o: [_stat(init_ve, init_v2, rel, s) for s in range(4)] for o in obs}


def test_model_order_and_colors_are_a_single_source():
    from scripts._compare.theme import MODEL_ORDER, MODEL_COLORS
    assert MODEL_ORDER == ["vecoli", "v2ecoli", "viva_ecoli_core"]
    for m in MODEL_ORDER:
        assert m in MODEL_COLORS and MODEL_COLORS[m].startswith("#")
    # distinct colors per model
    assert len(set(MODEL_COLORS[m] for m in MODEL_ORDER)) == len(MODEL_ORDER)


def test_dataless_model_renders_awaiting_run_not_omitted():
    primary = _per_obs(0.02)                 # v2ecoli: 2% → within_tol vs vEcoli
    extra = {"viva_ecoli_core": {}}          # no data at all → awaiting run
    sections, axes = _standard_sections_and_axes(
        "basal", primary, {}, [], extra=extra, primary_label="v2ecoli")
    html = _sections_to_html(sections)
    assert "viva_ecoli_core" in html                    # column present, not dropped
    assert "awaiting run" in html.lower()               # explicit marker
    by_id = {a["id"]: a["verdict"] for a in axes}
    assert by_id["standard.viva_ecoli_core.cell mass (fg)"] == "ungraded"
    # the model with data is still graded against the vEcoli reference
    assert by_id["standard.v2ecoli.cell mass (fg)"] == "within_tol"


def test_model_colors_applied_to_multi_column_header():
    from scripts._compare.theme import MODEL_COLORS
    sections, _ = _standard_sections_and_axes(
        "basal", _per_obs(0.02), {}, [],
        extra={"viva_ecoli_core": _per_obs(0.08)}, primary_label="v2ecoli")
    html = _sections_to_html(sections)
    assert MODEL_COLORS["v2ecoli"] in html
    assert MODEL_COLORS["viva_ecoli_core"] in html
    assert MODEL_COLORS["vecoli"] in html
