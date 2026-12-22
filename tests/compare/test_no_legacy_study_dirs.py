"""The 12 legacy per-condition/metabolism study dirs are removed after their
content is absorbed into the phenotype studies; the investigation still loads its
ten phenotype members.
"""
from __future__ import annotations

from pathlib import Path

from scripts._compare.study_spec import load_investigation, STUDIES_ROOT

LEGACY = [
    "basal", "with_aa", "acetate", "succinate", "no_oxygen",
    "metabolism_redux_basal", "metabolism_redux_with_aa", "metabolism_redux_acetate",
    "metabolism_redux_succinate", "metabolism_redux_no_oxygen",
    "parca", "statistical",
]


def test_legacy_study_dirs_removed():
    for d in LEGACY:
        assert not (Path(STUDIES_ROOT) / d).exists(), f"legacy study dir still present: {d}"


def test_investigation_still_loads_ten_phenotypes():
    _ctx, specs = load_investigation("whole-cell-model-comparison", skip_invalid=True)
    assert len(specs) == 11  # ten behavioral phenotypes + performance
