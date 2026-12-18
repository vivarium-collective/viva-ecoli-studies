"""run_comparison_ensemble arg handling (parts B/C): the viva_ecoli_core composite
choice and the store-prefix / match-state flags reach make_run_one. The seed loop
itself is stubbed out — no sims.
"""
from __future__ import annotations

import pytest

import scripts.run_comparison_ensemble as ens


@pytest.fixture
def captured(monkeypatch):
    seen = {}

    def fake_make_run_one(**kw):
        seen.update(kw)
        return lambda seed: {"seed": seed}
    # Avoid Ray / real execution.
    monkeypatch.setattr(ens, "make_run_one", fake_make_run_one)
    monkeypatch.setattr(ens, "run_seeds_parallel", None, raising=False)

    # run_seeds_parallel is imported lazily inside main(); patch the source module.
    import v2ecoli.library.parallel_seeds as ps

    class _Res:
        results = []
        wall_s = 0.0
    monkeypatch.setattr(ps, "run_seeds_parallel",
                        lambda seeds, run_one, **kw: _Res())
    return seen


def _argv(extra):
    return ["--composite", "viva_ecoli_core", "--condition", "basal",
            "--cache-dir", "out/cache_vivacore", "--n-seeds", "2",
            "--max-generations", "1", "--max-steps", "100", "--mode", "serial",
            "--out-root", "out/report/basal", *extra]


def test_viva_composite_and_store_prefix(captured):
    ens.main(_argv(["--store-prefix", "viva_ecoli_core",
                    "--match-initial-state",
                    "--match-state-dir", "out/report/basal/match_state",
                    "--require-match-state-file"]))
    assert captured["composite_kind"] == "viva_ecoli_core"
    assert captured["store_prefix"] == "viva_ecoli_core"
    assert captured["match_state_dir"] == "out/report/basal/match_state"
    assert captured["require_match_state_file"] is True
    assert captured["match_initial_state"] is True


def test_store_prefix_defaults_none(captured):
    ens.main(["--composite", "v2ecoli", "--condition", "basal",
              "--cache-dir", "out/cache_full", "--n-seeds", "1",
              "--max-generations", "1", "--max-steps", "100", "--mode", "serial",
              "--out-root", "out/report/basal"])
    assert captured["store_prefix"] is None           # → store prefix = composite
    assert captured["require_match_state_file"] is False
    assert captured["match_state_dir"] is None
