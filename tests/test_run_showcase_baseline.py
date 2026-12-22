"""Unit tests for the showcase baseline runner's provenance stamping.

The runner's top-level imports are stdlib-only (the engine is imported lazily in
run_study), so this module imports without viva_ecoli_core installed.
"""
from __future__ import annotations

import json
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
import scripts.run_showcase_baseline as r  # noqa: E402


def test_append_run_history_is_idempotent_per_run_id(tmp_path: Path):
    study = tmp_path / "study"
    rec = {"run_id": "s-basal-seed00-X", "status": "completed", "git_sha": "abc123"}
    r._append_run_history(study, rec)
    r._append_run_history(study, dict(rec, status="completed"))  # same run_id again
    r._append_run_history(study, dict(rec, run_id="s-basal-seed01-X"))  # a new run
    lines = (study / "runs" / "history.jsonl").read_text().splitlines()
    ids = [json.loads(l)["run_id"] for l in lines]
    assert ids == ["s-basal-seed00-X", "s-basal-seed01-X"]  # no duplicate


def test_append_run_history_never_raises(tmp_path: Path):
    # A path under a file (can't mkdir) must be swallowed, never block a run.
    blocker = tmp_path / "blocker"
    blocker.write_text("x")
    r._append_run_history(blocker / "study", {"run_id": "y"})  # no exception


def test_git_identity_reads_this_repo():
    sha, dirty = r._git_identity(r.REPO_ROOT)
    assert sha and isinstance(sha, str)
    assert isinstance(dirty, bool)


def test_git_identity_off_git_is_none(tmp_path: Path):
    sha, dirty = r._git_identity(tmp_path)
    assert sha is None and dirty is None
