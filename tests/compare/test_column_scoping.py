"""Per-study candidate-column scoping (review fix #1).

In a mixed investigation (viva only on basal; v2ecoli+vecoli everywhere) a 2-arm
study must NOT inherit basal's viva column — neither by membership nor via the
present-but-empty per_obs that build() emits for an absent candidate.
"""
from __future__ import annotations

from scripts._compare.study_spec import CandidateSpec, StudySpec
from scripts.comparison_report_card import _scoped_extra_and_primary


def _spec(name, candidates):
    return StudySpec(name=name, condition=name, seeds=4, gens=1, cards=[],
                     invest_name="inv", v2_cache="out/cache_full",
                     ve_cache="out/ve", study_path="x", candidates=candidates)


_V2 = CandidateSpec("v2ecoli", "v2ecoli", "out/cache_full", None)
_VIVA = CandidateSpec("viva_ecoli_core", "viva_ecoli_core", "out/cache_vivacore", None)


def _nonempty_per_obs():
    return {"cell_mass": [{"median_rel": 0.02, "init_ve": 1.0, "init_v2": 1.0}]}


def _empty_per_obs():
    return {"cell_mass": [], "dry_mass": []}   # present-but-empty (truthy dict)


def test_three_arm_study_keeps_its_extra():
    spec = _spec("basal", [_V2, _VIVA])
    extra_series = {"basal": {"viva_ecoli_core": _nonempty_per_obs()}}
    primary, extra = _scoped_extra_and_primary(spec, extra_series, "basal",
                                               ["v2ecoli", "viva_ecoli_core"])
    assert primary == "v2ecoli"
    assert set(extra) == {"viva_ecoli_core"}


def test_two_arm_study_drops_foreign_candidate_by_membership():
    # with_aa is single-candidate; even if the global extra_series carries a viva
    # entry for it, membership filtering removes it → legacy 2-column.
    spec = _spec("with_aa", [_V2])
    extra_series = {"with_aa": {"viva_ecoli_core": _nonempty_per_obs()}}
    primary, extra = _scoped_extra_and_primary(spec, extra_series, "with_aa",
                                               ["v2ecoli", "viva_ecoli_core"])
    assert primary == "v2ecoli"
    assert extra == {}


def test_empty_per_obs_declared_candidate_kept_as_awaiting():
    # A study that DOES list viva but whose viva zarr is absent (empty per_obs)
    # must KEEP viva so the card renders it as an "awaiting run" column — never
    # silently drop the third model. (The old behavior dropped it to a 2-column
    # card; the behavioral-comparison design requires all declared models shown.)
    spec = _spec("basal", [_V2, _VIVA])
    extra_series = {"basal": {"viva_ecoli_core": _empty_per_obs()}}
    _, extra = _scoped_extra_and_primary(spec, extra_series, "basal",
                                         ["v2ecoli", "viva_ecoli_core"])
    assert set(extra) == {"viva_ecoli_core"}
