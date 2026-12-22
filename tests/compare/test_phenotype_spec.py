"""Phenotype study schema: each behavioral study declares a phenotype, the
observable axes it grades, and a readiness status; and carries all investigation
models (graded against the shared vEcoli reference).
"""
from __future__ import annotations

import pytest

from scripts._compare.study_spec import load_study

READY = ["initial-state-fidelity", "statistical-robustness"]
# Evaluated: a full 3-way run across the five media (2 seeds x 8 gens) has been
# graded into findings + conclusions on these studies (status set by the
# materialize pipeline, materialize.py).
EVALUATED = ["growth-and-doubling", "biomass-composition", "metabolism-and-energy"]


@pytest.mark.parametrize("slug", READY + EVALUATED)
def test_phenotype_study_parses_with_all_models(slug):
    s = load_study(slug)
    assert s.candidate_ids == ["v2ecoli", "viva_ecoli_core"], s.candidate_ids
    assert s.phenotype == slug
    assert s.axes, f"{slug} declares no axes"
    assert s.condition, f"{slug} has no condition"


@pytest.mark.parametrize("slug", READY)
def test_ready_studies_marked_ready(slug):
    assert load_study(slug).status == "ready"


@pytest.mark.parametrize("slug", EVALUATED)
def test_evaluated_studies_marked_evaluated(slug):
    assert load_study(slug).status == "evaluated"
