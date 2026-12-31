#!/usr/bin/env python3
"""Profile ecoli-core warmed tick: framework vs compute vs emitter share.

Replicates the perf-00 measurement: warms for N_WARM ticks, then profiles
N_PROFILE ticks using cProfile, and attributes self-time to:
  - framework (scheduler, apply, reconcile, schema)
  - compute (biological processes: FBA, elongation, other)
  - emitter (I/O)

The key test: framework share < 10%, kernels (FBA + elongation) each > framework.

Usage:
  python scripts/perf00_profile.py \\
    --cache-dir ~/code/viva-ecoli-core--regrade/out/full_cache \\
    --warm 60 --profile 120 \\
    [--out-json /tmp/perf00_results.json]
"""
from __future__ import annotations

import argparse
import cProfile
import io
import json
import pstats
import sys
import time

FRAMEWORK_MODULES = {
    "process_bigraph", "bigraph_schema",
}
EMITTER_KEYWORDS = {"emitter", "emit", "parquet"}
COMPUTE_MODULES = {
    "viva_ecoli_core",
}


def _classify(func_name: str, file_name: str) -> str:
    """Classify a cProfile stat row as framework / compute / emitter / other."""
    fn = file_name.lower()
    fc = func_name.lower()
    if any(e in fc or e in fn for e in EMITTER_KEYWORDS):
        return "emitter"
    if any(m in fn for m in FRAMEWORK_MODULES):
        return "framework"
    if any(m in fn for m in COMPUTE_MODULES):
        return "compute"
    # numpy, scipy, etc. go to compute
    if any(m in fn for m in ("numpy", "scipy", "glpk", "highs", "cvxpy")):
        return "compute"
    return "other_compute"


def main(argv=None) -> int:
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--cache-dir", required=True)
    p.add_argument("--condition", default="basal")
    p.add_argument("--seed", type=int, default=0)
    p.add_argument("--warm", type=int, default=60)
    p.add_argument("--profile", type=int, default=120)
    p.add_argument("--out-json", default=None)
    args = p.parse_args(argv)

    import os
    cache_dir = args.cache_dir
    seed_dir = os.path.join(cache_dir, f"cond_{args.condition}_seed{args.seed:02d}")
    if os.path.isdir(seed_dir):
        cache_dir = seed_dir
    print(f"cache_dir: {cache_dir}")

    try:
        from viva_ecoli_core import build_composite
    except ImportError as e:
        print(f"ERROR: {e}", file=sys.stderr)
        return 2

    print(f"Building composite (seed={args.seed})...")
    comp = build_composite("ecoli_baseline", seed=args.seed, cache_dir=cache_dir, emitter="null")
    print(f"Built. Warming for {args.warm} ticks...")

    t0 = time.time()
    comp.run(float(args.warm))
    warm_s = time.time() - t0
    print(f"Warm-up done in {warm_s:.1f}s ({warm_s/args.warm*1000:.1f} ms/tick)")

    print(f"Profiling {args.profile} ticks...")
    pr = cProfile.Profile()
    pr.enable()
    t1 = time.time()
    comp.run(float(args.profile))
    profile_s = time.time() - t1
    pr.disable()

    ms_per_tick = profile_s / args.profile * 1000
    print(f"Profile done in {profile_s:.1f}s ({ms_per_tick:.1f} ms/tick)")

    # Parse pstats
    s = io.StringIO()
    ps = pstats.Stats(pr, stream=s)
    ps.sort_stats("tottime")

    # Collect per-category self-time via pstats which parses code objects correctly
    totals = {"framework": 0.0, "compute": 0.0, "emitter": 0.0, "other_compute": 0.0}
    ps2 = pstats.Stats(pr, stream=io.StringIO())
    for (file_name, lineno, func_name), (prim, calls, tt, ct, callers) in ps2.stats.items():
        cat = _classify(func_name, file_name)
        totals[cat] += tt

    grand_total = sum(totals.values())
    if grand_total == 0:
        print("ERROR: No profiling data", file=sys.stderr)
        return 1

    # Compute shares
    shares = {k: v / grand_total * 100 for k, v in totals.items()}

    print(f"\nSelf-time attribution ({profile_s:.1f}s total):")
    for cat in ["compute", "framework", "emitter", "other_compute"]:
        print(f"  {cat:<20} {shares[cat]:6.1f}%")
    print(f"  {'ms/tick':<20} {ms_per_tick:.1f} ms")

    # Compute subcategory: FBA + elongation
    fba_time = sum(tt for (fn, _, fc), (_, _, tt, _, _) in ps2.stats.items()
                   if "fba" in fn.lower() or "metabolism" in fn.lower() or "glpk" in fn.lower())
    elong_time = sum(tt for (fn, _, fc), (_, _, tt, _, _) in ps2.stats.items()
                     if "elongation" in fn.lower() or "polypeptide" in fn.lower())
    fba_share = fba_time / grand_total * 100
    elong_share = elong_time / grand_total * 100

    print(f"\nKernel breakdown (approximate):")
    print(f"  FBA (metabolism):         {fba_share:.1f}%")
    print(f"  Elongation (polypeptide): {elong_share:.1f}%")

    # Tests
    t1_fw = shares["framework"] < 10.0
    t2_kern = fba_share > shares["framework"] and elong_share > shares["framework"]
    t3_ms = 60 <= ms_per_tick <= 160  # loosened band for ecoli-core vs v2ecoli

    print(f"\nTests:")
    print(f"  T1 framework-share < 10%: {shares['framework']:.1f}% → {'PASS' if t1_fw else 'FAIL'}")
    print(f"  T2 kernels-dominate: FBA {fba_share:.1f}% + elong {elong_share:.1f}% each > framework {shares['framework']:.1f}% → {'PASS' if t2_kern else 'FAIL'}")
    print(f"  T3 per-tick in 60-160ms: {ms_per_tick:.1f}ms → {'PASS' if t3_ms else 'FAIL'}")

    result = dict(
        ms_per_tick=ms_per_tick,
        profile_ticks=args.profile,
        warm_ticks=args.warm,
        shares=shares,
        fba_share=fba_share,
        elong_share=elong_share,
        pass_framework_minority=t1_fw,
        pass_kernels_dominate=t2_kern,
        pass_ms_per_tick=t3_ms,
    )

    if args.out_json:
        from pathlib import Path
        Path(args.out_json).write_text(json.dumps(result, indent=2))
        print(f"\nResults written to {args.out_json}")

    return 0 if (t1_fw and t2_kern) else 1


if __name__ == "__main__":
    raise SystemExit(main())
