#!/usr/bin/env python
"""Full-scale re-grade ensemble for showcase-2 (viva-ecoli-core @ 10b0542).

Builds per-seed basal caches (seeds 1-7) from the full ParCa state,
runs all 8 seeds to real division (max_steps 4000), then computes:
  - mean doubling time (min) across seeds
  - mass fractions at division (protein, rRNA, tRNA, DNA)

Run with the engine venv:
  ~/code/viva-ecoli-core--regrade/.venv/bin/python \\
      scripts/regrade_ensemble_full.py

Outputs results.json to STORE_ROOT for the update script.
"""
from __future__ import annotations

import json
import os
import sys
import time
from pathlib import Path

import numpy as np

PARCA_STATE = Path(os.path.expanduser(
    "~/code/viva-ecoli-core--regrade/out/full_sim_data/parca_state.pkl"))
CACHE_ROOT = Path(os.path.expanduser(
    "~/code/viva-ecoli-core--regrade/out/full_cache"))
STORE_ROOT = Path(os.path.expanduser(
    "~/code/viva-ecoli-studies--regrade/out/regrade_runs"))
SLUG = "showcase-2-baseline-figures"
N_SEEDS = 8
MAX_STEPS = 4000

# Extended view paths — includes rRNA/tRNA/DNA mass subspecies.
EXTENDED_PATHS = [
    "listeners.mass.cell_mass",
    "listeners.mass.dry_mass",
    "listeners.mass.protein_mass",
    "listeners.mass.rna_mass",
    "listeners.mass.rRna_mass",
    "listeners.mass.tRna_mass",
    "listeners.mass.dna_mass",
    "listeners.mass.instantaneous_growth_rate",
    "listeners.unique_molecule_counts.active_RNAP",
    "listeners.unique_molecule_counts.active_ribosome",
    "listeners.rna_synth_prob.total_rna_init",
]


# ---------------------------------------------------------------------------
# Cache building
# ---------------------------------------------------------------------------

def _load_parca_state():
    print(f"Loading ParCa state from {PARCA_STATE} ...")
    t0 = time.time()
    import pickle
    with open(PARCA_STATE, "rb") as f:
        state = pickle.load(f)
    print(f"  loaded in {time.time()-t0:.1f}s")
    return state


def _hydrate_sim_data(state):
    from viva_ecoli_core.processes.parca.data_loader import hydrate_sim_data_from_state
    print("Hydrating sim_data ...")
    t0 = time.time()
    sim_data = hydrate_sim_data_from_state(state)
    print(f"  hydrated in {time.time()-t0:.1f}s")
    return sim_data


def build_seed_caches(sim_data, seeds):
    """Build missing per-seed basal caches for the given seed list."""
    from viva_ecoli_core.core import save_sim_input
    for seed in seeds:
        bundle_dir = str(CACHE_ROOT / f"cond_basal_seed{seed:02d}")
        if os.path.isdir(bundle_dir):
            print(f"  seed {seed:02d}: cache exists at {bundle_dir}")
            continue
        print(f"  seed {seed:02d}: building cache ...")
        t0 = time.time()
        save_sim_input(sim_data, bundle_dir, seed=seed)
        print(f"  seed {seed:02d}: built in {time.time()-t0:.1f}s")


# ---------------------------------------------------------------------------
# Simulation run
# ---------------------------------------------------------------------------

def run_seed(seed, max_steps=MAX_STEPS):
    from viva_ecoli_core import build_composite
    from viva_ecoli_core.library.xarray_run import view_from_emit_paths, run_multigen_xarray

    cache_dir = str(CACHE_ROOT / f"cond_basal_seed{seed:02d}")
    store_path = str(STORE_ROOT / f"{SLUG}_basal_seed{seed:02d}.zarr")

    view = view_from_emit_paths(EXTENDED_PATHS, include_vectors=True)
    comp = build_composite("ecoli_baseline", cache_dir=cache_dir, seed=seed, emitter="null")
    md = {
        "experiment_id": f"regrade-s2-basal-seed{seed:02d}",
        "engine": "viva_ecoli_core",
        "condition": "basal",
        "variant": 0,
        "lineage_seed": seed,
        "time_step": 1.0,
        "max_duration": float(max_steps),
        "agent_id": "0",
    }
    t0 = time.time()
    try:
        res = run_multigen_xarray(
            comp, store_path=store_path, view=view, metadata_base=md,
            max_steps=max_steps, max_generations=1, chunk=60, single_daughters=True,
        )
        steps = res.get("steps") if isinstance(res, dict) else None
        status = "completed"
        err = None
    except Exception as e:
        steps = None
        status = "failed"
        err = f"{type(e).__name__}: {e}"
    wall = time.time() - t0
    print(f"  seed {seed:02d}: status={status} steps={steps} wall={wall:.0f}s")
    return {"seed": seed, "status": status, "steps": steps, "wall_s": round(wall, 1),
            "store": store_path, "error": err}


# ---------------------------------------------------------------------------
# Metric extraction
# ---------------------------------------------------------------------------

def _iter_zarr(grp, path=""):
    for name, child in grp.members():
        child_path = f"{path}/{name}" if path else name
        if hasattr(child, "members"):
            yield from _iter_zarr(child, child_path)
        else:
            yield child_path, child


def _read_field(zarr_root, field_name):
    """Read a listener field from the zarr hierarchy, concat all generations in order."""
    gen_arrays = []
    for arr_path, arr in _iter_zarr(zarr_root):
        parts = arr_path.split("/")
        if len(parts) >= 2 and parts[-2] == field_name and parts[-1].startswith("generation="):
            try:
                gen_idx = int(parts[-1].split("=", 1)[1])
            except ValueError:
                continue
            gen_arrays.append((gen_idx, np.asarray(arr[:], dtype=float).ravel()))
    if not gen_arrays:
        return None
    gen_arrays.sort(key=lambda x: x[0])
    return np.concatenate([a for _, a in gen_arrays])


def compute_metrics_from_store(store_path, run_info):
    """Read zarr and compute doubling time + mass fractions."""
    import zarr

    if run_info["status"] != "completed":
        return None

    try:
        root = zarr.open(store_path, mode="r")
    except Exception as e:
        print(f"  WARNING: cannot open zarr at {store_path}: {e}")
        return None

    fields = {}
    for field in ["cell_mass", "dry_mass", "protein_mass", "rRna_mass",
                  "tRna_mass", "dna_mass", "instantaneous_growth_rate"]:
        arr = _read_field(root, field)
        if arr is not None and len(arr) > 0:
            fields[field] = arr

    if "dry_mass" not in fields:
        print(f"  WARNING: no dry_mass found in {store_path}")
        return None

    n = len(fields["dry_mass"])
    # Use mid-to-late portion of run for steady-state fractions (skip first 20%,
    # and avoid any division artifact in final 5%).
    lo = max(1, int(n * 0.20))
    hi = max(lo + 1, int(n * 0.95))
    idx = slice(lo, hi)

    dm = fields["dry_mass"][idx]
    dm_pos = dm[dm > 0]

    def _fraction(field_key):
        if field_key not in fields:
            return None
        x = fields[field_key][idx]
        good = dm > 0
        good_idx = np.where(good)[lo:hi]
        d = dm[good[lo:hi]]
        x2 = x[good[lo:hi]]
        if len(d) == 0:
            return None
        return float(np.mean(x2 / d))

    # Simpler fraction computation
    good = dm > 0
    dm_good = dm[good]

    def _frac(key):
        if key not in fields:
            return None
        arr = fields[key][idx]
        arr_good = arr[good]
        if len(dm_good) == 0:
            return None
        return float(np.mean(arr_good / dm_good))

    # Doubling time from steps (more reliable than growth-rate estimate):
    # steps * 1 s/step / 60 = minutes. This is the actual elapsed time to division.
    steps = run_info.get("steps")
    if steps and steps < MAX_STEPS:
        doubling_time_min = steps / 60.0
    else:
        doubling_time_min = None

    # Fallback: from instantaneous growth rate
    if doubling_time_min is None and "instantaneous_growth_rate" in fields:
        gr = fields["instantaneous_growth_rate"][lo:hi]
        gr_pos = gr[gr > 1e-12]
        if len(gr_pos) > 0:
            doubling_time_min = float(np.log(2) / np.mean(gr_pos) / 60.0)

    return {
        "doubling_time_min": doubling_time_min,
        "protein_fraction": _frac("protein_mass"),
        "rRNA_fraction": _frac("rRna_mass"),
        "tRNA_fraction": _frac("tRna_mass"),
        "dna_fraction": _frac("dna_mass"),
        "n_steps": n,
    }


# ---------------------------------------------------------------------------
# Main
# ---------------------------------------------------------------------------

def main():
    STORE_ROOT.mkdir(parents=True, exist_ok=True)

    seeds = list(range(N_SEEDS))

    # --- Step 1: build caches ---
    print("\n=== Step 1: Build per-seed caches ===")
    state = _load_parca_state()
    sim_data = _hydrate_sim_data(state)
    build_seed_caches(sim_data, seeds)
    del state, sim_data  # free memory before runs

    # --- Step 2: run seeds sequentially ---
    print("\n=== Step 2: Run 8-seed basal ensemble to division ===")
    run_records = []
    for seed in seeds:
        print(f"\n--- seed {seed:02d} ---")
        rec = run_seed(seed)
        run_records.append(rec)

    # --- Step 3: compute metrics ---
    print("\n=== Step 3: Compute metrics from zarr stores ===")
    import zarr
    all_metrics = []
    for rec in run_records:
        m = compute_metrics_from_store(rec["store"], rec)
        if m is not None:
            m["seed"] = rec["seed"]
            m["steps"] = rec["steps"]
            m["wall_s"] = rec["wall_s"]
            all_metrics.append(m)
            print(f"  seed {rec['seed']:02d}: t2={m['doubling_time_min']:.1f} min  "
                  f"prot={m['protein_fraction']:.3f}  rRNA={m['rRNA_fraction']:.3f}  "
                  f"tRNA={m['tRNA_fraction']:.3f}  dna={m['dna_fraction']:.3f}")
        else:
            print(f"  seed {rec['seed']:02d}: metric extraction failed")

    # --- Aggregate ---
    print("\n=== Aggregate Results ===")
    if all_metrics:
        def _mean(key):
            vals = [m[key] for m in all_metrics if m.get(key) is not None]
            if not vals:
                return None
            return float(np.mean(vals))

        def _std(key):
            vals = [m[key] for m in all_metrics if m.get(key) is not None]
            if not vals or len(vals) < 2:
                return None
            return float(np.std(vals, ddof=1))

        agg = {
            "n_seeds_completed": len(all_metrics),
            "doubling_time_min_mean": _mean("doubling_time_min"),
            "doubling_time_min_std": _std("doubling_time_min"),
            "protein_fraction_mean": _mean("protein_fraction"),
            "protein_fraction_std": _std("protein_fraction"),
            "rRNA_fraction_mean": _mean("rRNA_fraction"),
            "rRNA_fraction_std": _std("rRNA_fraction"),
            "tRNA_fraction_mean": _mean("tRNA_fraction"),
            "tRNA_fraction_std": _std("tRNA_fraction"),
            "dna_fraction_mean": _mean("dna_fraction"),
            "dna_fraction_std": _std("dna_fraction"),
            "per_seed": all_metrics,
            "run_records": run_records,
        }
        print(json.dumps({k: v for k, v in agg.items() if k != "per_seed"}, indent=2))

        results_path = STORE_ROOT / "regrade_metrics.json"
        with open(results_path, "w") as f:
            json.dump(agg, f, indent=2, default=str)
        print(f"\nResults written to {results_path}")
    else:
        print("No metrics computed — all seeds failed or zarr stores unreadable.")
        sys.exit(1)


if __name__ == "__main__":
    main()
