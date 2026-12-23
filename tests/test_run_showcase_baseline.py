"""Unit tests for the showcase baseline runner's contract after it was refactored
to route provenance through the centralized recorder (scripts/_run_recorder.py).

The runner's top-level imports are stdlib-only (the engine is imported lazily in
run_study), so this module imports without viva_ecoli_core installed. The
provenance helpers themselves are tested in test_run_recorder.py.
"""
from __future__ import annotations

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
import scripts.run_showcase_baseline as r  # noqa: E402


def test_runner_exposes_showcase_paths():
    assert len(r.SHOWCASE_PATHS) == 8
    assert "listeners.mass.dry_mass" in r.SHOWCASE_PATHS


def test_runner_routes_through_centralized_recorder():
    # The refactor's contract: the runner uses the shared recorder, not its own
    # copy of the provenance helpers.
    assert r.rec.__name__ == "_run_recorder"
    for fn in ("capture_provenance", "build_record", "append_run_history",
               "require_clean", "cache_fingerprint"):
        assert hasattr(r.rec, fn), f"recorder missing {fn}"
