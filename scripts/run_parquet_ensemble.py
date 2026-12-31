#!/usr/bin/env python3
"""Run a viva-ecoli-core multiseed ensemble via run_multigen_parquet.

Produces a vEcoli-shaped, hive-partitioned parquet sweep (whole declared
``listeners`` captured via empty emit_paths, so ``fba_results.base_reaction_fluxes``
and ``monomer_counts`` are present) under ``--out-dir``, which
``scripts/regrade_fba_proteome.py`` grades.

One lineage per seed: build_composite(..., seed, emitter="null") to silence the
internal (non-lineage-aware) default emitter, then run_multigen_parquet does the
lineage-following capture.  (The batch_baseline_runner path is unavailable at
engine 10b0542 — it imports a missing viva_ecoli_core.workflow.run.)

Reusable for showcase-4 arms via --media / --ppgpp-off / --config-override.
Requires the engine venv.
"""
from __future__ import annotations

import argparse
import glob
import json
import os
import sys
import time


def _parse_override(items):
    out = {}
    for it in items or []:
        if "=" not in it:
            raise SystemExit(f"bad --config-override (need key=value): {it}")
        k, v = it.split("=", 1)
        try:
            val = json.loads(v)
        except json.JSONDecodeError:
            val = v
        out[k.strip()] = val
    return out


def main(argv=None) -> int:
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--cache-dir", required=True)
    p.add_argument("--condition", default="basal",
                   help="cache condition name (used to find cond_<condition>_seed<NN> sub-dirs)")
    p.add_argument("--seeds", type=int, default=4, help="number of seeds")
    p.add_argument("--seed-start", type=int, default=0, help="first seed (for parallel shards)")
    p.add_argument("--generations", type=int, default=6)
    p.add_argument("--out-dir", required=True)
    p.add_argument("--experiment-id", default="regrade_parquet")
    p.add_argument("--media", default=None)
    p.add_argument("--ppgpp-off", action="store_true")
    p.add_argument("--config-override", action="append", default=[])
    p.add_argument("--steps-per-gen", type=int, default=4000, help="max_steps = generations*this")
    args = p.parse_args(argv)

    try:
        from viva_ecoli_core import build_composite
        from viva_ecoli_core.library.parquet_run import run_multigen_parquet
    except Exception as exc:  # pragma: no cover
        print(f"ERROR: viva_ecoli_core not importable — run with the engine venv.\n  {exc}",
              file=sys.stderr)
        return 2

    overrides = _parse_override(args.config_override)
    base_build_kw = dict(emitter="null")
    if args.media:
        base_build_kw["media"] = args.media
    if args.ppgpp_off:
        base_build_kw["ppgpp_regulation"] = False
    if overrides:
        base_build_kw["config_overrides"] = overrides

    max_steps = args.generations * args.steps_per_gen
    print(f"ensemble: seeds={args.seed_start}..{args.seed_start+args.seeds-1}  generations={args.generations}  "
          f"max_steps={max_steps}  out_dir={args.out_dir}")
    print(f"  build kwargs (ex seed/cache_dir): {base_build_kw}")

    t0 = time.time()
    for seed in range(args.seed_start, args.seed_start + args.seeds):
        ts = time.time()
        # Fleet cache: look for cond_<condition>_seed<NN> subdirectory first.
        fleet_subdir = os.path.join(args.cache_dir, f"cond_{args.condition}_seed{seed:02d}")
        seed_cache = fleet_subdir if os.path.isdir(fleet_subdir) else args.cache_dir
        build_kw = {**base_build_kw, "cache_dir": seed_cache}
        print(f"  seed {seed}: cache_dir={seed_cache}")
        comp = build_composite("ecoli_baseline", seed=seed, **build_kw)
        run_multigen_parquet(
            comp,
            experiment_id=args.experiment_id,
            out_dir=args.out_dir,
            emit_paths=[],                       # empty -> whole declared listeners
            max_steps=max_steps,
            max_generations=args.generations,
            single_daughters=True,
            initial_lineage_seed=seed,
            core=comp.core,
        )
        print(f"  seed {seed}: done in {time.time()-ts:.0f}s")

    dt = time.time() - t0
    pq = sorted(glob.glob(os.path.join(args.out_dir, "**", "history", "**", "*.pq"), recursive=True))
    print(f"\nDONE in {dt:.0f}s ({dt/60:.1f} min); {len(pq)} parquet file(s) under {args.out_dir}")
    if pq:
        print("sample parquet:", pq[0])
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
