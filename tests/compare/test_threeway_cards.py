"""Unified 3-column report cards (part D), fed SYNTHETIC per-series data.

Asserts: (1) a single-candidate card renders 2 columns and keeps the legacy axis
ids; (2) a multi-candidate card renders N candidate columns + vEcoli, with each
candidate graded PAIRWISE vs vEcoli (per-candidate verdicts, namespaced axis ids).
No zarr / no sims.
"""
from __future__ import annotations

from scripts._compare.report_cards import _sections_to_html
from scripts._compare.report_cards.parca import _parca_section_and_axes
from scripts._compare.report_cards.standard import _standard_sections_and_axes


def _stat(init_ve, init_v2, median_rel, seed=0):
    """A synthetic `_matched`-shaped per-seed stat record."""
    return {"init_t": 0.0, "init_ve": init_ve, "init_v2": init_v2,
            "init_rel": (init_v2 - init_ve) / init_ve,
            "v2_mean": init_v2, "ve_mean": init_ve,
            "median_rel": median_rel, "max_rel": median_rel, "n": 10, "seed": seed}


def _per_obs(rel, init_ve=1000.0):
    """One stat per mass+growth observable, all at the same rel-Δ. init_v2 is set
    so BOTH the standard card (median_rel) and the parca card (init-Δ) see `rel`."""
    init_v2 = init_ve * (1 + rel)
    obs = ["cell_mass", "dry_mass", "protein_mass", "rna_mass",
           "instantaneous_growth_rate"]
    return {o: [_stat(init_ve, init_v2, rel, s) for s in range(4)] for o in obs}


# ---- single candidate: 2 columns, legacy axis ids -------------------------- #
def test_standard_single_candidate_two_column():
    per_obs = _per_obs(0.02)      # 2% → within_tol
    sections, axes = _standard_sections_and_axes("basal", per_obs, {}, [])
    ev = sections[1]
    assert "candidate_ids" not in ev          # classic 2-column section
    html = _sections_to_html(sections)
    assert "viva_ecoli_core" not in html
    assert "v2ecoli" in html
    # legacy axis ids: `standard.<label>`, no candidate namespace.
    by_id = {a["id"]: a["verdict"] for a in axes}
    assert "standard.cell mass (fg)" in by_id
    # the graded (provided) observables are within_tol; absent ones are ungraded.
    assert by_id["standard.cell mass (fg)"] == "within_tol"
    assert by_id["standard.growth rate (1/s)"] == "within_tol"


def test_parca_single_candidate_two_column():
    per_obs = _per_obs(0.01)
    sec, axes = _parca_section_and_axes("basal", per_obs, {}, [])
    assert "candidate_ids" not in sec
    ids = [a["id"] for a in axes]
    assert any(i.startswith("parca.") and i.count(".") == 1 for i in ids)


# ---- multi candidate: 3 columns, pairwise per-candidate grading ------------ #
def _multi():
    primary = _per_obs(0.02)                      # v2ecoli: 2% → within_tol
    extra = {"viva_ecoli_core": _per_obs(0.08)}   # viva: 8% → drift
    return primary, extra


def test_standard_three_column_and_pairwise_grades():
    primary, extra = _multi()
    sections, axes = _standard_sections_and_axes(
        "basal", primary, {}, [], extra=extra, primary_label="v2ecoli")
    ev = sections[1]
    assert ev["candidate_ids"] == ["v2ecoli", "viva_ecoli_core"]
    html = _sections_to_html(sections)
    # three columns present: vEcoli reference + both candidates.
    assert "vEcoli (ref)" in html
    assert ">v2ecoli<" in html and ">viva_ecoli_core<" in html
    # per-candidate pairwise verdicts, namespaced axis ids.
    by_id = {a["id"]: a["verdict"] for a in axes}
    assert by_id["standard.v2ecoli.cell mass (fg)"] == "within_tol"
    assert by_id["standard.viva_ecoli_core.cell mass (fg)"] == "drift"
    # no 3-way axis invented.
    assert not any(i.count(".") >= 3 and "v2ecoli" in i and "viva" in i for i in by_id)


def test_parca_three_column_and_pairwise_grades():
    primary, extra = _multi()
    sec, axes = _parca_section_and_axes(
        "basal", primary, {}, [], extra=extra, primary_label="v2ecoli")
    assert sec["candidate_ids"] == ["v2ecoli", "viva_ecoli_core"]
    html = _sections_to_html([sec])
    assert ">v2ecoli<" in html and ">viva_ecoli_core<" in html
    by_id = {a["id"]: a["verdict"] for a in axes}
    # mass axes only (parca grades the 4 masses).
    assert by_id["parca.v2ecoli.cell mass (fg)"] == "within_tol"
    assert by_id["parca.viva_ecoli_core.cell mass (fg)"] == "drift"


def test_mismatch_candidate_flips_only_its_own_grade():
    primary = _per_obs(0.02)                        # within_tol
    extra = {"viva_ecoli_core": _per_obs(0.20)}     # 20% → mismatch
    _, axes = _standard_sections_and_axes(
        "basal", primary, {}, [], extra=extra, primary_label="v2ecoli")
    by_id = {a["id"]: a["verdict"] for a in axes}
    assert by_id["standard.v2ecoli.cell mass (fg)"] == "within_tol"
    assert by_id["standard.viva_ecoli_core.cell mass (fg)"] == "mismatch"
