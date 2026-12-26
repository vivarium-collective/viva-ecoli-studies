"""Run-provenance stamping in the comparison runner (Phase-0 parity).

The comparison/pilot runner is the studies workspace's real run path; it must
stamp each seed run with git-sha/dirty + github_user + timestamp into a
git-tracked per-study runs/history.jsonl (and a sidecar next to the zarr), the
same provenance a workbench run gets — otherwise the migration campaign's runs
vanish provenance-wise. These tests pin that behaviour.
"""
from __future__ import annotations

import json

import scripts.run_comparison_ensemble as ens


def _fake_ensemble():
    return {
        "composite": "viva_ecoli_core",
        "condition": "basal",
        "n_seeds": 1,
        "max_generations": 1,
        "seeds": [
            {"seed": 0, "wall_seconds": 8.4, "peak_rss_mb": 1168.5,
             "store": "/tmp/x/viva_ecoli_core_seed00.zarr", "steps": 21,
             "generations": [1]},
        ],
    }


def test_append_run_history_is_idempotent_per_run_id(tmp_path):
    study = tmp_path / "studies" / "some-study"
    rec = {"run_id": "r-1", "status": "completed", "git_sha": "abc123"}
    ens._append_run_history(study, rec)
    ens._append_run_history(study, rec)  # same run_id → no second line
    hist = study / "runs" / "history.jsonl"
    assert hist.exists()
    lines = [ln for ln in hist.read_text().splitlines() if ln.strip()]
    assert len(lines) == 1
    assert json.loads(lines[0])["run_id"] == "r-1"
    # A different run_id appends.
    ens._append_run_history(study, {"run_id": "r-2", "status": "completed"})
    lines = [ln for ln in hist.read_text().splitlines() if ln.strip()]
    assert len(lines) == 2


def test_git_identity_reads_this_repo():
    sha, dirty = ens._git_identity(ens.REPO_ROOT)
    assert isinstance(sha, str) and len(sha) >= 7
    assert isinstance(dirty, bool)
    # An off-git path yields (None, None), never raises.
    assert ens._git_identity("/nonexistent/not/a/repo") == (None, None)


def test_stamp_writes_sidecar_with_provenance_fields(tmp_path):
    out_root = tmp_path / "out"
    out_root.mkdir()
    records = ens._stamp_run_provenance(
        _fake_ensemble(), str(out_root), "viva_ecoli_core",
        study_slugs=[], engine_pkg="viva_ecoli_core",
        extra_params={"max_steps": 400, "variant": 0})
    assert len(records) == 1
    rec = records[0]
    # Phase-0 provenance fields present (values may be None for engine sha /
    # github_user depending on env, but the keys and shape are the contract).
    for key in ("run_id", "spec_id", "params", "started_at", "completed_at",
                "status", "git_sha", "git_dirty", "engine", "github_user",
                "store"):
        assert key in rec, f"missing provenance field {key!r}"
    assert rec["spec_id"] == "viva_ecoli_core"
    assert rec["status"] == "completed"
    assert rec["git_sha"] and len(rec["git_sha"]) >= 7  # this repo's sha
    assert rec["params"]["condition"] == "basal"
    assert rec["params"]["max_steps"] == 400
    assert rec["engine"]["package"] == "viva_ecoli_core"
    assert rec["store"].endswith("viva_ecoli_core_seed00.zarr")
    # The jsonl sidecar was written next to the (would-be) zarr.
    side = out_root / "viva_ecoli_core_provenance.jsonl"
    assert side.exists()
    assert json.loads(side.read_text().splitlines()[0])["run_id"] == rec["run_id"]


def test_stamp_appends_to_each_study_history(tmp_path, monkeypatch):
    # Redirect REPO_ROOT so the per-study ledger lands in a temp workspace.
    monkeypatch.setattr(ens, "REPO_ROOT", tmp_path)
    out_root = tmp_path / "out"
    out_root.mkdir()
    ens._stamp_run_provenance(
        _fake_ensemble(), str(out_root), "viva_ecoli_core",
        study_slugs=["growth-and-doubling", "cell-cycle-and-division"],
        engine_pkg="viva_ecoli_core", extra_params={})
    for slug in ("growth-and-doubling", "cell-cycle-and-division"):
        hist = tmp_path / "workspace" / "studies" / slug / "runs" / "history.jsonl"
        assert hist.exists(), f"no history.jsonl for {slug}"
        rec = json.loads(hist.read_text().splitlines()[0])
        assert rec["spec_id"] == "viva_ecoli_core"
        # (git_sha comes from REPO_ROOT, monkeypatched to a non-git tmp here; its
        # real-repo value is covered by test_stamp_writes_sidecar_with_provenance_fields.)
        assert "git_sha" in rec and "github_user" in rec
