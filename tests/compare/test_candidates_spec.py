"""StudySpec / load_investigation candidate-list parsing (part A).

Covers: the legacy single-`candidate` shorthand parses to exactly one v2ecoli
candidate (byte-for-byte), a `candidates:` list parses to the right CandidateSpecs,
and a legacy investigation.yaml (no candidates key) is unchanged.
"""
from __future__ import annotations

import textwrap
from pathlib import Path

import pytest

from scripts._compare.study_spec import (CandidateSpec, StudySpec, _context,
                                         _parse_candidates, load_investigation)


def test_default_single_candidate_from_v2_cache():
    # No candidates declared → __post_init__ synthesises the single v2ecoli arm
    # off v2_cache, so the store prefix/column stay "v2ecoli".
    spec = StudySpec(name="basal", condition="basal", seeds=4, gens=1, cards=[],
                     invest_name="x", v2_cache="out/cache_full",
                     ve_cache="out/ve", study_path="x")
    assert spec.candidate_ids == ["v2ecoli"]
    c = spec.primary_candidate
    assert (c.id, c.composite, c.cache, c.python) == (
        "v2ecoli", "v2ecoli", "out/cache_full", None)


def test_parse_candidates_legacy_shorthand():
    cands = _parse_candidates({"candidate": "v2ecoli", "v2_cache": "out/cache_full"})
    assert len(cands) == 1
    assert cands[0] == CandidateSpec("v2ecoli", "v2ecoli", "out/cache_full", None)


def test_parse_candidates_absent_is_none():
    assert _parse_candidates({}) is None  # → __post_init__ default kicks in


def test_parse_candidates_list_form():
    cands = _parse_candidates({"candidates": [
        {"id": "v2ecoli", "composite": "v2ecoli", "cache": "out/cache_full"},
        {"id": "viva_ecoli_core", "composite": "viva_ecoli_core",
         "cache": "out/cache_vivacore", "python": "/venv/viva/bin/python"},
    ]})
    assert [c.id for c in cands] == ["v2ecoli", "viva_ecoli_core"]
    assert cands[1].composite == "viva_ecoli_core"
    assert cands[1].cache == "out/cache_vivacore"
    assert cands[1].python == "/venv/viva/bin/python"


def test_parse_candidates_requires_id():
    with pytest.raises(ValueError):
        _parse_candidates({"candidates": [{"composite": "v2ecoli"}]})


def test_real_investigation_candidate_scoping():
    # The real whole-cell-model-comparison investigation now declares the model
    # list at investigation level (both candidates graded vs the shared vEcoli
    # reference), so EVERY config carries both — not just `basal`. Adding a model
    # is a one-line edit at `comparison.candidates`.
    ctx, specs = load_investigation("whole-cell-model-comparison", skip_invalid=True)
    assert [c.id for c in ctx["candidates"]] == ["v2ecoli", "viva_ecoli_core"]
    assert ctx["candidates"][0].cache == "out/cache_full"
    assert ctx["candidates"][1].cache == "out/cache_vivacore"
    basal = next(s for s in specs if s.name == "basal")
    assert basal.candidate_ids == ["v2ecoli", "viva_ecoli_core"]
    assert basal.candidates[1].cache == "out/cache_vivacore"
    with_aa = next(s for s in specs if s.name == "with_aa")
    assert with_aa.candidate_ids == ["v2ecoli", "viva_ecoli_core"]  # now all configs
    assert with_aa.candidates[1].cache == "out/cache_vivacore"


def test_investigation_candidates_list(tmp_path: Path):
    inv = tmp_path / "investigations" / "demo"
    inv.mkdir(parents=True)
    (tmp_path / "studies").mkdir()
    (inv / "investigation.yaml").write_text(textwrap.dedent("""\
        schema_version: 2
        name: demo
        comparison:
          reference: {repo: /x, kind: vecoli}
          v2_cache: out/cache_full
          ve_cache: out/ve
          candidates:
          - {id: v2ecoli, composite: v2ecoli, cache: out/cache_full}
          - {id: viva_ecoli_core, composite: viva_ecoli_core, cache: out/cache_vivacore}
          defaults: {seeds: 4, gens: 1}
          configs:
          - {name: basal, config: basal}
    """), encoding="utf-8")
    ctx, specs = load_investigation(str(inv))
    assert [c.id for c in ctx["candidates"]] == ["v2ecoli", "viva_ecoli_core"]
    basal = next(s for s in specs if s.name == "basal")
    assert basal.candidate_ids == ["v2ecoli", "viva_ecoli_core"]
    viva = basal.candidates[1]
    assert (viva.composite, viva.cache) == ("viva_ecoli_core", "out/cache_vivacore")
