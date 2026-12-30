#!/usr/bin/env python
"""Native runner for the baseline-showcase studies on viva-ecoli-core.

Runs a study's ``ecoli_baseline`` composite live on viva-ecoli-core and records
each run in the study's git-tracked provenance ledger
(``workspace/studies/<slug>/runs/history.jsonl``) via the centralized recorder
(``scripts/_run_recorder.py``) — studies commit, engine commit, GitHub user,
config, environment fingerprint and cache fingerprint — so a re-run is a
diffable, durable fact rather than a vanishing side effect.

Must run under an interpreter that imports ``viva_ecoli_core`` (e.g. the engine
venv). Engine execution mirrors the proven comparison path:
``build_composite("ecoli_baseline", ...)`` -> ``run_multigen_xarray(...)``.

Top-level imports are stdlib-only; the engine is imported lazily inside main() so
the module imports anywhere for unit testing.
"""
from __future__ import annotations

import argparse
import importlib
import os
import sys
import time
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(Path(__file__).resolve().parent))  # for _run_recorder
import _run_recorder as rec  # noqa: E402

# The 8 shared whole-cell observables the showcase cards read (mass fractions,
# growth rate, active machinery, rna init).
SHOWCASE_PATHS = [
    "listeners.mass.cell_mass",
    "listeners.mass.dry_mass",
    "listeners.mass.protein_mass",
    "listeners.mass.rna_mass",
    "listeners.mass.instantaneous_growth_rate",
    "listeners.unique_molecule_counts.active_RNAP",
    "listeners.unique_molecule_counts.active_ribosome",
    "listeners.rna_synth_prob.total_rna_init",
]


def run_study(slug: str, *, condition: str, seeds: list[int], generations: int,
              cache_dir: str, max_steps: int, store_root: str,
              engine_pkg: str = "viva_ecoli_core", require_clean: bool = False) -> list[dict]:
    import json
    build_composite = importlib.import_module(engine_pkg).build_composite
    xr = importlib.import_module(f"{engine_pkg}.library.xarray_run")

    study_dir = REPO_ROOT / "workspace" / "studies" / slug
    prov = rec.capture_provenance(REPO_ROOT, engine_pkg)
    if require_clean:
        rec.require_clean(prov)
    view = xr.view_from_emit_paths(SHOWCASE_PATHS, include_vectors=True)

    records: list[dict] = []
    for seed in seeds:
        started = rec.now_iso()
        t0 = time.time()
        cond_cache = os.path.join(cache_dir, f"cond_{condition}_seed{seed:02d}")
        store = f"{store_root.rstrip('/')}/{slug}_{condition}_seed{seed:02d}.zarr"
        run_id = f"{slug}-{condition}-seed{seed:02d}-{started.replace(':', '').replace('-', '')}"
        status, steps, err = "completed", None, None
        try:
            comp = build_composite("ecoli_baseline", cache_dir=cond_cache, seed=seed,
                                   emitter="null")
            md = {"experiment_id": run_id, "engine": engine_pkg, "condition": condition,
                  "variant": 0, "lineage_seed": seed, "time_step": 1.0,
                  "max_duration": float(max_steps), "agent_id": "0"}
            res = xr.run_multigen_xarray(
                comp, store_path=store, view=view, metadata_base=md,
                max_steps=max_steps, max_generations=generations, chunk=60,
                single_daughters=True)
            steps = res.get("steps") if isinstance(res, dict) else None
        except Exception as e:  # noqa: BLE001 — record the failure, keep going
            status, err = "failed", f"{type(e).__name__}: {e}"
        record = rec.build_record(
            prov, study=slug, run_id=run_id,
            composite=f"{engine_pkg}.composites.ecoli_baseline.baseline",
            params={"condition": condition, "seed": seed, "generations": generations,
                    "max_steps": max_steps, "cache_dir": cond_cache},
            cache_fp=rec.cache_fingerprint(cond_cache),
            started_at=started, completed_at=rec.now_iso(),
            wall_seconds=time.time() - t0, status=status, steps=steps, error=err,
            store=store)
        rec.append_run_history(study_dir, record)
        records.append(record)
        print(json.dumps({k: record[k] for k in ("run_id", "status", "steps",
              "wall_seconds", "git_sha", "git_dirty", "github_user")}, default=str),
              flush=True)
    return records


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--slug", required=True, help="study slug under workspace/studies/")
    ap.add_argument("--condition", default="basal")
    ap.add_argument("--seeds", default="0", help="comma-separated, e.g. 0,1")
    ap.add_argument("--generations", type=int, default=1)
    ap.add_argument("--cache-dir", required=True, help="ParCa cache root (holds cond_<c>_seed<nn>/)")
    ap.add_argument("--max-steps", type=int, default=400)
    ap.add_argument("--store-root", default="out/showcase_runs")
    ap.add_argument("--require-clean", action="store_true",
                    help="refuse to run if tracked studies files are dirty (pins a real commit)")
    args = ap.parse_args(argv)
    seeds = [int(s) for s in str(args.seeds).split(",") if s.strip() != ""]
    recs = run_study(args.slug, condition=args.condition, seeds=seeds,
                     generations=args.generations, cache_dir=args.cache_dir,
                     max_steps=args.max_steps, store_root=args.store_root,
                     require_clean=args.require_clean)
    return 0 if all(r["status"] == "completed" for r in recs) else 1


if __name__ == "__main__":
    sys.exit(main())
