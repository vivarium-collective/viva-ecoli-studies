#!/usr/bin/env python
"""Native runner for the baseline-showcase studies on viva-ecoli-core.

Runs a study's ``ecoli_baseline`` composite live on viva-ecoli-core and records
each run in the study's git-tracked provenance ledger
(``workspace/studies/<slug>/runs/history.jsonl``) with the studies-repo git sha,
the engine-repo git sha, the GitHub user and timestamps — so a re-run is a
diffable, durable fact rather than a vanishing side effect.

Must run under an interpreter that imports ``viva_ecoli_core`` (e.g. the engine
venv). Engine execution mirrors the proven comparison path:
``build_composite("ecoli_baseline", ...)`` -> ``run_multigen_xarray(...)``.

Top-level imports are stdlib-only; the engine is imported lazily inside main() so
the module imports anywhere for unit testing.
"""
from __future__ import annotations

import argparse
import functools
import importlib
import json
import os
import subprocess
import sys
import time
from datetime import datetime, timezone
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parent.parent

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


def _now_iso() -> str:
    return datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")


def _git_identity(repo: Path) -> tuple[str | None, bool | None]:
    """(short_sha, dirty) for ``repo``; (None, None) off a git tree. Best-effort."""
    try:
        sha = subprocess.run(["git", "-C", str(repo), "rev-parse", "--short", "HEAD"],
                             capture_output=True, text=True, timeout=5)
        if sha.returncode != 0:
            return None, None
        dirty = subprocess.run(["git", "-C", str(repo), "status", "--porcelain"],
                               capture_output=True, text=True, timeout=5)
        return sha.stdout.strip() or None, bool(dirty.stdout.strip())
    except (OSError, subprocess.SubprocessError):
        return None, None


@functools.lru_cache(maxsize=1)
def _gh_login() -> str | None:
    try:
        r = subprocess.run(["gh", "api", "user", "--jq", ".login"],
                           capture_output=True, text=True, timeout=10)
        return r.stdout.strip() or None if r.returncode == 0 else None
    except (OSError, subprocess.SubprocessError):
        return None


@functools.lru_cache(maxsize=4)
def _engine_identity(engine_pkg: str) -> dict:
    """Engine package name + its repo git sha (walks from the installed module to
    a .git), best-effort — records exactly which engine build produced the run."""
    info: dict = {"package": engine_pkg}
    try:
        mod = importlib.import_module(engine_pkg)
        root = Path(mod.__file__).resolve().parent
        for cand in [root, *root.parents]:
            if (cand / ".git").exists():
                sha, dirty = _git_identity(cand)
                info.update({"git_sha": sha, "git_dirty": dirty, "repo": cand.name})
                break
        else:
            # Installed from a git source (no .git next to it): read the wheel's
            # recorded commit if present.
            try:
                import importlib.metadata as im
                raw = im.distribution(engine_pkg.replace("_", "-")).read_text("direct_url.json")
                if raw:
                    info["git_sha"] = (json.loads(raw).get("vcs_info", {}) or {}).get("commit_id")
            except Exception:  # noqa: BLE001
                pass
    except Exception:  # noqa: BLE001
        pass
    return info


def _append_run_history(study_dir: Path, record: dict) -> None:
    """Append ``record`` to ``study_dir/runs/history.jsonl``, idempotent per
    ``run_id``; best-effort (never raises, never blocks a run)."""
    try:
        hist = study_dir / "runs" / "history.jsonl"
        run_id = record.get("run_id")
        hist.parent.mkdir(parents=True, exist_ok=True)
        if run_id and hist.exists():
            for line in hist.read_text(encoding="utf-8").splitlines():
                try:
                    if json.loads(line).get("run_id") == run_id:
                        return
                except ValueError:
                    continue
        with hist.open("a", encoding="utf-8") as f:
            f.write(json.dumps(record, default=str) + "\n")
    except OSError:
        pass


def run_study(slug: str, *, condition: str, seeds: list[int], generations: int,
              cache_dir: str, max_steps: int, store_root: str,
              engine_pkg: str = "viva_ecoli_core") -> list[dict]:
    build_composite = importlib.import_module(engine_pkg).build_composite
    xr = importlib.import_module(f"{engine_pkg}.library.xarray_run")

    study_dir = REPO_ROOT / "workspace" / "studies" / slug
    studies_sha, studies_dirty = _git_identity(REPO_ROOT)
    engine = _engine_identity(engine_pkg)
    gh = _gh_login()
    view = xr.view_from_emit_paths(SHOWCASE_PATHS, include_vectors=True)

    records: list[dict] = []
    for seed in seeds:
        started = _now_iso()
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
        rec = {
            "run_id": run_id, "study": slug, "composite": f"{engine_pkg}.composites.ecoli_baseline.baseline",
            "params": {"condition": condition, "seed": seed, "generations": generations,
                       "max_steps": max_steps, "cache_dir": cond_cache},
            "started_at": started, "completed_at": _now_iso(),
            "wall_seconds": round(time.time() - t0, 1), "status": status,
            "steps": steps, "error": err,
            "git_sha": studies_sha, "git_dirty": studies_dirty, "github_user": gh,
            "engine": engine, "store": store,
        }
        _append_run_history(study_dir, rec)
        records.append(rec)
        print(json.dumps({k: rec[k] for k in ("run_id", "status", "steps",
              "wall_seconds", "git_sha", "github_user", "engine")}, default=str),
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
    args = ap.parse_args(argv)
    seeds = [int(s) for s in str(args.seeds).split(",") if s.strip() != ""]
    recs = run_study(args.slug, condition=args.condition, seeds=seeds,
                     generations=args.generations, cache_dir=args.cache_dir,
                     max_steps=args.max_steps, store_root=args.store_root)
    return 0 if all(r["status"] == "completed" for r in recs) else 1


if __name__ == "__main__":
    sys.exit(main())
