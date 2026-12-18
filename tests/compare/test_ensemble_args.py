"""run_comparison_ensemble arg handling (parts B/C): the viva_ecoli_core composite
choice and the store-prefix / match-state flags reach make_run_one. The seed loop
itself is stubbed out — no sims.
"""
from __future__ import annotations

import pytest

import scripts.run_comparison_ensemble as ens


@pytest.fixture
def captured(monkeypatch):
    import types
    seen = {}

    def fake_make_run_one(**kw):
        seen.update(kw)
        return lambda seed: {"seed": seed}
    # Avoid Ray / real execution.
    monkeypatch.setattr(ens, "make_run_one", fake_make_run_one)

    class _Res:
        results = []
        wall_s = 0.0

    # run_seeds_parallel is resolved via importlib from the ARM's engine package
    # inside main() (viva_ecoli_core for the viva arm — absent from this venv), so
    # stub the import rather than a concrete module.
    real = ens.importlib.import_module

    def spy(modname, *a, **k):
        if modname.endswith(".library.parallel_seeds"):
            return types.SimpleNamespace(
                run_seeds_parallel=lambda seeds, run_one, **kw: _Res())
        return real(modname, *a, **k)
    monkeypatch.setattr(ens.importlib, "import_module", spy)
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


def test_engine_pkg_selects_viva_only_for_viva():
    assert ens._engine_pkg("viva_ecoli_core") == "viva_ecoli_core"
    assert ens._engine_pkg("v2ecoli") == "v2ecoli"
    assert ens._engine_pkg("vecoli") == "v2ecoli"   # vEcoli ref keeps v2ecoli harness


def test_make_run_one_viva_resolves_own_harness(monkeypatch):
    # make_run_one must import xarray_run from viva_ecoli_core (NOT v2ecoli) for
    # the viva arm — v2ecoli is absent from that venv.
    import types
    requested = []
    real = ens.importlib.import_module

    def spy(modname, *a, **k):
        requested.append(modname)
        if modname.endswith(".library.xarray_run"):
            return types.SimpleNamespace(run_multigen_xarray=lambda *a, **k: None,
                                         view_from_emit_paths=lambda *a, **k: None)
        return real(modname, *a, **k)
    monkeypatch.setattr(ens.importlib, "import_module", spy)
    ens.make_run_one(composite_kind="viva_ecoli_core", condition="basal",
                     cache_dir="out/cache_vivacore", max_generations=1,
                     max_steps=100, chunk=60, out_root="out/report/basal")
    xr_mods = [m for m in requested if m.endswith(".library.xarray_run")]
    assert xr_mods == ["viva_ecoli_core.library.xarray_run"]
    assert "v2ecoli.library.xarray_run" not in requested


def test_make_run_one_v2_resolves_v2_harness(monkeypatch):
    import types
    requested = []
    real = ens.importlib.import_module

    def spy(modname, *a, **k):
        requested.append(modname)
        if modname.endswith(".library.xarray_run"):
            return types.SimpleNamespace(run_multigen_xarray=lambda *a, **k: None,
                                         view_from_emit_paths=lambda *a, **k: None)
        return real(modname, *a, **k)
    monkeypatch.setattr(ens.importlib, "import_module", spy)
    ens.make_run_one(composite_kind="v2ecoli", condition="basal",
                     cache_dir="out/cache_full", max_generations=1,
                     max_steps=100, chunk=60, out_root="out/report/basal")
    assert "v2ecoli.library.xarray_run" in requested
    assert "viva_ecoli_core.library.xarray_run" not in requested


def test_store_prefix_defaults_none(captured):
    ens.main(["--composite", "v2ecoli", "--condition", "basal",
              "--cache-dir", "out/cache_full", "--n-seeds", "1",
              "--max-generations", "1", "--max-steps", "100", "--mode", "serial",
              "--out-root", "out/report/basal"])
    assert captured["store_prefix"] is None           # → store prefix = composite
    assert captured["require_match_state_file"] is False
    assert captured["match_state_dir"] is None
