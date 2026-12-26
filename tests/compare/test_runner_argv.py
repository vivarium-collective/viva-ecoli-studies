"""runner._run_engines constructs the right per-candidate commands + ordering
(parts B/C plumbing) — captured via a monkeypatched subprocess.run, no sims run.
"""
from __future__ import annotations

import pytest

from scripts._compare import runner
from scripts._compare.study_spec import CandidateSpec, StudySpec


def _spec(candidates=None):
    return StudySpec(name="basal", condition="basal", seeds=4, gens=1,
                     cards=[], invest_name="inv", v2_cache="out/cache_full",
                     ve_cache="out/ve", study_path="x", candidates=candidates)


def _capture(monkeypatch):
    calls = []

    def fake_run(argv, **kw):
        calls.append(argv)
        class R:  # noqa: D401
            returncode = 0
        return R()
    monkeypatch.setattr(runner.subprocess, "run", fake_run)
    return calls


def _flag(argv, name):
    """Value following a flag, or None."""
    return argv[argv.index(name) + 1] if name in argv else None


def test_single_candidate_is_two_arms_unchanged(monkeypatch):
    calls = _capture(monkeypatch)
    runner._run_engines(_spec(), out="out/report", mode="serial")
    assert len(calls) == 2                       # one candidate + the vecoli ref
    v2, ve = calls
    assert _flag(v2, "--composite") == "v2ecoli"
    assert _flag(v2, "--store-prefix") == "v2ecoli"
    assert _flag(v2, "--cache-dir") == "out/cache_full"
    assert _flag(v2, "--match-state-dir") == "out/report/basal/match_state"
    assert _flag(v2, "--match-vecoli-simdata") == "out/ve/simData.cPickle"
    assert "--require-match-state-file" not in v2      # v2 is the writer
    assert _flag(ve, "--composite") == "vecoli"
    assert "--store-prefix" not in ve                  # ref keeps vecoli_seed*.zarr
    # Candidate uses the harness python (no per-candidate override).
    assert v2[0] == runner.PY


def test_three_way_writer_before_reader(monkeypatch):
    calls = _capture(monkeypatch)
    cands = [CandidateSpec("v2ecoli", "v2ecoli", "out/cache_full", None),
             CandidateSpec("viva_ecoli_core", "viva_ecoli_core",
                           "out/cache_vivacore", "/venv/viva/bin/python")]
    runner._run_engines(_spec(cands), out="out/report", mode="serial")
    assert len(calls) == 3
    composites = [_flag(c, "--composite") for c in calls]
    # v2ecoli (writer) BEFORE viva_ecoli_core (reader); vecoli reference last.
    assert composites == ["v2ecoli", "viva_ecoli_core", "vecoli"]
    v2, viva, ve = calls
    assert _flag(viva, "--store-prefix") == "viva_ecoli_core"
    assert _flag(viva, "--cache-dir") == "out/cache_vivacore"
    assert "--require-match-state-file" in viva        # viva only READS the anchor
    assert "--match-vecoli-simdata" not in viva
    # Both candidate arms share ONE match-state dir → the same vEcoli anchor.
    msd = "out/report/basal/match_state"
    assert _flag(v2, "--match-state-dir") == msd
    assert _flag(viva, "--match-state-dir") == msd
    # viva arm runs in ITS OWN interpreter.
    assert viva[0] == "/venv/viva/bin/python"
    assert v2[0] == runner.PY


def test_viva_python_env_fallback(monkeypatch):
    calls = _capture(monkeypatch)
    monkeypatch.setenv("VIVA_CORE_PYTHON", "/env/viva/python")
    cands = [CandidateSpec("v2ecoli", "v2ecoli", "out/cache_full", None),
             CandidateSpec("viva_ecoli_core", "viva_ecoli_core",
                           "out/cache_vivacore", None)]   # no explicit python
    runner._run_engines(_spec(cands), out="out/report", mode="serial")
    viva = next(c for c in calls if _flag(c, "--composite") == "viva_ecoli_core")
    assert viva[0] == "/env/viva/python"
