"""Investigation-level model list: every config carries all models.

The three-model comparison must apply to every config, not just `basal`. With
the `candidates:` list lifted to `comparison:` level, `load_investigation` yields
a spec per config, each carrying both candidates (v2ecoli + viva_ecoli_core),
graded side-by-side against the shared vEcoli reference.
"""
from __future__ import annotations

from scripts._compare.study_spec import load_investigation


def test_every_config_carries_all_models():
    _ctx, specs = load_investigation("whole-cell-model-comparison")
    assert specs, "no specs loaded"
    for s in specs:
        assert s.candidate_ids == ["v2ecoli", "viva_ecoli_core"], \
            f"{s.name} has {s.candidate_ids}"
