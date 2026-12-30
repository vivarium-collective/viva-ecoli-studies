"""Tests for the centralized run-provenance recorder (scripts/_run_recorder.py).

The recorder is what makes a study run a durable, reproducible, version-controlled
fact: it captures the studies-repo commit, the engine-repo commit, the GitHub
user, the run config, an environment fingerprint, and a cache fingerprint, and
appends them to the study's git-tracked history.jsonl. These tests pin the pure
logic (fingerprints, record schema, idempotent append, batch-level clean-tree
capture) without running a simulation.
"""
from __future__ import annotations

import importlib.util
import json
import sys
from pathlib import Path

_MOD = Path(__file__).resolve().parent.parent / "scripts" / "_run_recorder.py"
_spec = importlib.util.spec_from_file_location("_run_recorder", _MOD)
rr = importlib.util.module_from_spec(_spec)
sys.modules["_run_recorder"] = rr
_spec.loader.exec_module(rr)


def test_env_fingerprint_is_deterministic_and_identifies_numpy():
    a = rr.env_fingerprint()
    b = rr.env_fingerprint()
    assert a == b, "fingerprint must be stable within one interpreter"
    assert "env_id" in a and len(a["env_id"]) >= 12
    assert "numpy" in a["packages"], "key packages must include numpy"
    assert a["python"].count(".") >= 2


def test_cache_fingerprint_detects_content_change(tmp_path):
    c = tmp_path / "cond_basal_seed00"
    c.mkdir()
    (c / "sim_data.dill").write_bytes(b"x" * 100)
    fp1 = rr.cache_fingerprint(str(c))
    fp1b = rr.cache_fingerprint(str(c))
    assert fp1["fingerprint"] == fp1b["fingerprint"], "same bytes -> same fingerprint"
    (c / "sim_data.dill").write_bytes(b"x" * 101)  # size change
    fp2 = rr.cache_fingerprint(str(c))
    assert fp2["fingerprint"] != fp1["fingerprint"], "content change -> new fingerprint"
    assert fp1["n_files"] == 1


def test_cache_fingerprint_missing_dir_returns_none():
    assert rr.cache_fingerprint("/no/such/cache/dir") is None


def test_build_record_has_full_provenance(tmp_path):
    prov = rr.Provenance(
        studies_sha="abc1234", studies_dirty=False, studies_untracked=True,
        github_user="eagmon", engine={"package": "viva_ecoli_core", "git_sha": "10b0542"},
        env={"env_id": "deadbeefcafe", "python": "3.12.1", "packages": {"numpy": "2.4.6"}},
        captured_at="2026-12-23T00:00:00Z",
    )
    rec = rr.build_record(
        prov, study="showcase-6", run_id="r1",
        composite="viva_ecoli_core.composites.ecoli_baseline.baseline",
        params={"condition": "basal", "seed": 0, "arm": "907_on"},
        cache_fp={"fingerprint": "ff00", "n_files": 12},
        started_at="2026-12-23T00:00:00Z", completed_at="2026-12-23T00:01:00Z",
        wall_seconds=60.0, status="completed", steps=800, error=None,
        store="out/x.zarr",
    )
    for k in ("run_id", "study", "composite", "params", "git_sha", "git_dirty",
              "github_user", "engine", "env", "cache", "status", "started_at"):
        assert k in rec, f"record missing provenance field {k!r}"
    assert rec["git_sha"] == "abc1234"
    assert rec["github_user"] == "eagmon"
    assert rec["env"]["env_id"] == "deadbeefcafe"
    assert rec["cache"]["fingerprint"] == "ff00"
    assert rec["params"]["arm"] == "907_on"


def test_append_run_history_is_idempotent_per_run_id(tmp_path):
    study_dir = tmp_path / "studies" / "showcase-6"
    rec = {"run_id": "dup-1", "status": "completed"}
    rr.append_run_history(study_dir, rec)
    rr.append_run_history(study_dir, dict(rec))  # same run_id again
    rr.append_run_history(study_dir, {"run_id": "dup-2", "status": "completed"})
    lines = (study_dir / "runs" / "history.jsonl").read_text().strip().splitlines()
    ids = [json.loads(ln)["run_id"] for ln in lines]
    assert ids == ["dup-1", "dup-2"], "duplicate run_id must not be appended twice"


def test_git_identity_reads_this_repo():
    sha, dirty, untracked = rr.git_identity(Path(__file__).resolve().parent.parent)
    assert sha and isinstance(sha, str)
    assert isinstance(dirty, bool) and isinstance(untracked, bool)


def test_git_identity_off_git_tree_is_none(tmp_path):
    sha, dirty, untracked = rr.git_identity(tmp_path)
    assert sha is None and dirty is False and untracked is False


def test_append_run_history_never_raises(tmp_path):
    # A study path under a regular file can't mkdir; must be swallowed, never block a run.
    blocker = tmp_path / "blocker"
    blocker.write_text("x")
    rr.append_run_history(blocker / "study", {"run_id": "y"})  # no exception


def test_engine_from_direct_url_prefers_vcs_commit():
    # A package installed from git records its commit in direct_url.json; the engine
    # identity must report THAT commit, not a .git found by walking up from an
    # unrelated venv location (e.g. a venv nested inside the studies worktree).
    raw = ('{"url":"https://github.com/vivarium-collective/viva-ecoli-core.git",'
           '"vcs_info":{"vcs":"git","commit_id":"71d05e02e24378a82c4402fb5934014496461722"}}')
    got = rr._engine_from_direct_url(raw)
    assert got is not None
    assert got["git_sha"] == "71d05e0"
    assert got["repo"] == "viva-ecoli-core"
    assert got["source"] == "git-install"


def test_engine_from_direct_url_none_for_plain_wheel():
    assert rr._engine_from_direct_url('{"url":"file:///tmp/x.whl","archive_info":{}}') is None


def test_engine_identity_reports_installed_engine_not_studies_repo():
    # Integration: viva_ecoli_core is installed from git in this venv, so its
    # identity must be the engine commit, never this studies repo's sha/name.
    import importlib.util
    if importlib.util.find_spec("viva_ecoli_core") is None:
        return  # engine not installed in this interpreter; nothing to assert
    info = rr.engine_identity("viva_ecoli_core")
    assert info.get("repo") != "viva-ecoli-studies--wild-type-baseline"
    assert info.get("git_sha") == "71d05e0"


def test_require_clean_raises_on_tracked_dirty():
    prov = rr.Provenance(
        studies_sha="abc", studies_dirty=True, studies_untracked=False,
        github_user=None, engine={}, env={}, captured_at="t",
    )
    try:
        rr.require_clean(prov)
    except rr.DirtyTreeError:
        return
    raise AssertionError("require_clean must raise when tracked files are dirty")
