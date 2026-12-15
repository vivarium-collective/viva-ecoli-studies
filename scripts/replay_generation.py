"""Replay one generation of a recorded lineage with the v2ecoli Explorer's
ledger recorder, so the Explorer can show everything for it -- including
which process changed each molecule and the order within a tick.

    python scripts/replay_generation.py --run out/main_prednaa_21gen_s1 --generation 14

The generation is rebuilt exactly as ``scripts/run_condition_multigen_parquet.py``
built it:

* generation 1 -- ``build_composite("ecoli_baseline", cache_dir=...)``
  (or the perturbed bundle, if the run had perturbations);
* generation N > 1 -- daughter 1 of ``divide_cell(gen{N-1}.dill)``, built with
  ``baseline_doc(seed=seed + N)`` and the cache's configs.

Then it is checked against the original: every scalar listener column the
original kept (its full history, or ``distilled.pq`` for a distilled run) is
compared tick by tick with the replay, and the result -- identical or not, and
where it first differs -- is stored in the replay's ``meta.json`` under
``replay``. The Explorer shows it next to the run.

Saved states are dill files, so loading them lives here in ``scripts/`` and not
in ``v2ecoli/`` (AGENTS.md bans pickle/dill in save-state paths of the
package); the recorder itself only receives the built composite.
"""
from __future__ import annotations

import argparse
import importlib.util
import json
import os
import sys
from pathlib import Path

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

import dill  # noqa: E402
import numpy as np  # noqa: E402

RUNNER = Path(__file__).with_name("run_condition_multigen_parquet.py")


def _runner():
    """The multigen runner module, for its perturbation helpers."""
    spec = importlib.util.spec_from_file_location("_multigen_runner", RUNNER)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def run_config(run_dir: Path) -> dict:
    run_dir = Path(run_dir)
    summ = next(run_dir.glob("*_summary.json"), None)
    if summ is None:
        raise SystemExit(f"{run_dir}: no *_summary.json -- not a multigen runner output")
    cfg = json.loads(summ.read_text()).get("run_config") or {}
    for k in ("cache_dir", "seed", "experiment_id"):
        if k not in cfg:
            raise SystemExit(f"{summ}: run_config has no {k!r}")
    return cfg


from v2ecoli.browser.replays import resolve_run_path  # noqa: E402 -- shared with the Explorer


def make_builder(run_dir: Path, generation: int, cfg: dict):
    """A function that builds generation ``generation`` the way the runner did."""
    from process_bigraph import Composite

    from v2ecoli import build_composite
    from v2ecoli.composites.ecoli_baseline import baseline as baseline_doc
    from v2ecoli.core import build_core
    from v2ecoli.library.division import divide_cell

    cache_dir = cfg["cache_dir"]
    seed = int(cfg["seed"])
    start_gen = int(cfg.get("start_gen", 1))
    if cfg.get("resume_dill") and generation == start_gen:
        prev_path = resolve_run_path(cfg["resume_dill"], run_dir)
    else:
        prev_path = Path(run_dir) / "gen_dills" / f"gen{generation - 1}.dill"

    with open(os.path.join(cache_dir, "sim_data_cache.dill"), "rb") as f:
        cache = dill.load(f)
    try:
        from v2ecoli.library.unit_bridge import rebind_cache_quantities
        rebind_cache_quantities(cache)
    except ImportError:
        pass
    perturbations = cfg.get("perturbations") or {}
    if perturbations:
        import copy
        cache["configs"] = copy.deepcopy(cache.get("configs", {}))
        _runner().apply_perturbations(cache["configs"], perturbations)
    configs = cache.get("configs", {})
    unique_names = cache.get("unique_names", [])
    dry_mass_inc = cache.get("dry_mass_inc_dict", {})

    first = generation == start_gen and not cfg.get("resume_dill")
    if not first and not prev_path.exists():
        raise SystemExit(f"no saved state {prev_path} to start generation {generation} from")

    def build():
        core = build_core()
        if first:
            if perturbations:
                from v2ecoli.core import load_cache_bundle
                bundle = dict(load_cache_bundle(cache_dir))
                bundle["configs"] = configs
                return Composite(baseline_doc(core=core, seed=seed, cache_dir=cache_dir, bundle=bundle),
                                 core=core)
            return build_composite("ecoli_baseline", cache_dir=cache_dir)
        with open(prev_path, "rb") as f:
            prev = dill.load(f)
        d1, _ = divide_cell(prev)
        bundle = {"initial_state": d1, "configs": configs, "unique_names": unique_names,
                  "dry_mass_inc_dict": dry_mass_inc}
        return Composite(baseline_doc(core=core, seed=seed + generation, cache_dir=cache_dir,
                                      bundle=bundle), core=core)

    return build, ("cache" if first else str(prev_path))


# --------------------------------------------------------------------------- #
# compare with the original
# --------------------------------------------------------------------------- #

def _scalar_columns(schema):
    import pyarrow as pa
    return {f.name for f in schema if f.name.startswith("listeners__")
            and (pa.types.is_floating(f.type) or pa.types.is_integer(f.type))}


def _read(files, cols):
    """Read just ``cols`` from parquet files whose batch schemas may differ."""
    import pyarrow as pa
    import pyarrow.parquet as pq
    parts = []
    for f in files:
        have = set(pq.read_schema(f).names)
        parts.append(pq.read_table(f, columns=[c for c in cols if c in have]))
    return pa.concat_tables(parts, promote_options="permissive")


def _original_table(run_dir: Path, cfg: dict, generation: int, agent: str, cols=None):
    import pyarrow as pa
    import pyarrow.parquet as pq
    hist = sorted(Path(run_dir).glob(f"**/history/**/generation={generation}/agent_id={agent}/*.pq"))
    if hist:
        cols = cols or ["global_time"] + sorted(_scalar_columns(pq.read_schema(hist[0])))
        return _read(hist, cols), "full history"
    dist = Path(run_dir) / "distilled.pq"
    if dist.exists():
        t = pq.read_table(dist)
        g = np.asarray(t["generation"].to_numpy())
        a = np.asarray(t["agent_id"].to_pylist(), dtype=object)
        keep = np.flatnonzero((g == generation) & (a == agent))
        return t.take(pa.array(keep)), "distilled.pq"
    return None, None


def compare(run_dir: Path, cfg: dict, generation: int, replay_parquet: Path) -> dict:
    import pyarrow.parquet as pq
    agent = "0" * generation
    orig, kind = _original_table(run_dir, cfg, generation, agent)
    if orig is None or orig.num_rows == 0:
        return {"compared": False, "reason": "the original run kept no history for this generation"}
    files = sorted(Path(replay_parquet).glob(f"**/history/**/generation={generation}/agent_id={agent}/*.pq"))
    if not files:
        return {"compared": False, "reason": "replay wrote no history"}
    cols = sorted(_scalar_columns(orig.schema) & _scalar_columns(pq.read_schema(files[0])))
    rep = _read(files, ["global_time"] + cols)
    ot = orig["global_time"].to_numpy().astype(float)
    rt = rep["global_time"].to_numpy().astype(float)
    common = np.intersect1d(ot, rt)
    oi = {t: k for k, t in enumerate(ot)}
    ri = {t: k for k, t in enumerate(rt)}
    o_rows = np.array([oi[t] for t in common])
    r_rows = np.array([ri[t] for t in common])
    worst = []
    first_diff = None
    for c in cols:
        a = orig[c].to_numpy(zero_copy_only=False).astype(float)[o_rows]
        b = rep[c].to_numpy(zero_copy_only=False).astype(float)[r_rows]
        ok = np.isfinite(a) & np.isfinite(b)
        d = np.abs(a - b)
        rel = np.where(ok, d / np.maximum(np.abs(a), 1e-300), 0.0)
        bad = np.flatnonzero(ok & (d > 0))
        if bad.size:
            t0 = float(common[bad[0]])
            worst.append({"column": c, "first_time": t0, "max_rel": float(rel.max()),
                          "n_ticks_differ": int(bad.size)})
            if first_diff is None or t0 < first_diff:
                first_diff = t0
    worst.sort(key=lambda x: x["first_time"])
    return {
        "compared": True, "against": kind, "columns": len(cols), "ticks": int(len(common)),
        "original_end": float(ot.max()), "replay_end": float(rt.max()),
        "identical": not worst and float(ot.max()) == float(rt.max()),
        "first_difference_time": first_diff, "differences": worst[:10],
    }


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--run", required=True, help="a multigen runner output dir (has gen_dills/ and *_summary.json)")
    ap.add_argument("--generation", type=int, required=True)
    ap.add_argument("--out", default=None, help="default out/browser/runs/<run>_g<N>")
    ap.add_argument("--chunk", type=float, default=60.0, help="seconds between closure checks")
    ap.add_argument("--cache-dir", default=None,
                    help="the lineage's cache, if its recorded (relative) cache_dir is not under the cwd -- "
                         "e.g. a lineage run from another worktree")
    ap.add_argument("--check-only", action="store_true",
                    help="re-run only the comparison against the original for an existing replay")
    a = ap.parse_args(argv)

    from v2ecoli.browser.ledger import _atomic_write_json, record_run

    run_dir = Path(a.run)
    cfg = run_config(run_dir)
    if a.cache_dir:
        cfg["cache_dir"] = a.cache_dir
    else:                                   # relative to the run's workspace, as the runner wrote it
        cfg["cache_dir"] = str(resolve_run_path(cfg["cache_dir"], run_dir))
    out = Path(a.out or f"out/browser/runs/{run_dir.name}_g{a.generation}")
    if a.check_only:
        meta = json.loads((out / "meta.json").read_text())
        meta.setdefault("replay", {})["check"] = check = compare(run_dir, cfg, a.generation, out / "parquet")
        _atomic_write_json(out / "meta.json", meta)
        print(json.dumps(check, indent=2))
        return
    build, start = make_builder(run_dir, a.generation, cfg)
    print(f"replaying {run_dir.name} generation {a.generation} (from {start}) -> {out}")
    meta = record_run(
        cfg["cache_dir"], out, duration=float(cfg.get("max_min", 200)) * 60, seed=int(cfg["seed"]),
        chunk=a.chunk, parquet=True, build=build, generation=a.generation, agent_id="0" * a.generation,
        extra_meta={"replay": {"source_run": str(run_dir.resolve()), "experiment_id": cfg["experiment_id"],
                               "generation": a.generation, "started_from": start,
                               "lineage_seed": int(cfg["seed"]),
                               "perturbations": cfg.get("perturbations") or {}}})
    check = compare(run_dir, cfg, a.generation, out / "parquet")
    meta["replay"]["check"] = check
    _atomic_write_json(out / "meta.json", meta)
    print(json.dumps(check, indent=2))


if __name__ == "__main__":
    main()
