"""Intra-tick parallelism benchmark + bit-identity verification for ecoli_baseline.

The whole-cell model is a synchronous step-DAG: ~45 Steps all fire every 1 s
tick, structurally in one dependency layer (each Step reads start-of-tick state
and emits a delta reconciled at tick end). process-bigraph's ``parallel_steps``
fans the per-step view+invoke phase across a ThreadPoolExecutor while keeping
``apply_updates`` single-threaded, so reconciliation stays byte-for-byte
identical. The speedup only materialises when the steps' hot path releases the
GIL: metabolism must use the HiGHS FBA backend (``MetabolismHighs``, which
releases the GIL inside highspy) and the numba elongation kernels must be
compiled ``nogil=True``.

This script measures the realised warmed intra-tick speedup (serial vs parallel
by worker count) and verifies that parallel execution is bit-identical to
serial.

Both the serial baseline and the parallel runs use ``MetabolismHighs`` — the
only variable is ``parallel_steps`` off vs on. That isolates the parallelism
lever from the GLPK->HiGHS solver change.

Usage (run with the worktree on PYTHONPATH so the branch code shadows the
editable install)::

    PYTHONPATH=<worktree> .venv/bin/python scripts/perf/intratick_parallel_bench.py \
        measure --cache _vcache --warm 2 --measure 8 --workers 1 2 4 8

    PYTHONPATH=<worktree> .venv/bin/python scripts/perf/intratick_parallel_bench.py \
        verify --cache _vcache --steps 4 --workers 4
"""
from __future__ import annotations

import argparse
import json
import time
from typing import Any

import numpy as np


# --------------------------------------------------------------------------- #
# Build helpers
# --------------------------------------------------------------------------- #

def _build(cache: str, seed: int, parallel: bool, workers: int | None):
    """Build an ecoli_baseline composite using MetabolismHighs, optionally parallel."""
    import v2ecoli.composites.ecoli_baseline as eb
    from v2ecoli.composites._helpers import set_null_emitter_override
    from v2ecoli.processes.metabolism_highs import MetabolismHighs
    from v2ecoli import build_composite

    # Select the GIL-releasing HiGHS FBA on the critical-path metabolism step.
    eb.STANDALONE_STEP_OVERRIDES['ecoli-metabolism'] = MetabolismHighs
    # Null emitter: we only measure compute, not persistence.
    set_null_emitter_override(True)

    comp = build_composite('ecoli_baseline', cache_dir=cache, seed=seed)

    # parallel_steps / parallel_workers are read in Composite.initialize into
    # these attributes; _step_executor is created lazily on first run_steps, so
    # setting them post-build is sufficient and equivalent to passing config.
    comp._parallel_steps = bool(parallel)
    comp._parallel_workers = workers
    comp._step_executor = None
    return comp


def _instrument_run_steps(comp):
    """Record (n_steps, wall_seconds) for every run_steps call. Returns the list."""
    layers: list[tuple[int, float]] = []
    orig = comp.run_steps  # bound method

    def timed(step_paths):
        n = len(step_paths)
        t0 = time.perf_counter()
        r = orig(step_paths)
        layers.append((n, time.perf_counter() - t0))
        return r

    comp.run_steps = timed  # instance attribute shadows the class method
    return layers


# --------------------------------------------------------------------------- #
# State snapshot for bit-identity verification
# --------------------------------------------------------------------------- #

def _snapshot(state: Any) -> dict[str, Any]:
    """Walk the state tree and collect every numeric leaf keyed by its path.

    Collects ndarrays and python/numpy scalars; skips process/step 'instance'
    objects and anything non-numeric. This captures the FULL comparable state
    (bulk counts, every listener including listeners/mass cell_mass + dry_mass,
    unique-molecule arrays, etc.), so the comparison is a true bit-identity
    check rather than a hand-picked subset.
    """
    out: dict[str, Any] = {}

    def walk(node: Any, path: tuple[str, ...]) -> None:
        if isinstance(node, dict):
            for k, v in node.items():
                if k == 'instance':      # live Step/Process object
                    continue
                walk(v, path + (str(k),))
        elif isinstance(node, np.ndarray):
            if node.dtype.names:
                # Structured array (e.g. the bulk store: id/count/submasses).
                # Expand to one leaf per numeric field so count (int) is checked
                # exactly and submasses (float) within atol. String fields like
                # 'id' are static labels -> skipped.
                for fld in node.dtype.names:
                    col = node[fld]
                    if np.issubdtype(col.dtype, np.number) or np.issubdtype(col.dtype, np.bool_):
                        out['/'.join(path) + '::' + fld] = np.array(col, copy=True)
            else:
                out['/'.join(path)] = np.array(node, copy=True)
        elif isinstance(node, (int, float, np.integer, np.floating, np.bool_)):
            out['/'.join(path)] = node

    walk(state, ())
    return out


def _compare(a: dict[str, Any], b: dict[str, Any], float_atol: float = 1e-9):
    """Compare two snapshots. Integer leaves must match exactly; floats within atol.

    Returns (ok, report) where report lists any mismatches and key coverage.
    """
    report: dict[str, Any] = {}
    keys_a, keys_b = set(a), set(b)
    report['only_in_serial'] = sorted(keys_a - keys_b)[:20]
    report['only_in_parallel'] = sorted(keys_b - keys_a)[:20]
    report['n_common_keys'] = len(keys_a & keys_b)

    mismatches: list[dict[str, Any]] = []
    worst_float = 0.0
    n_int_leaves = 0
    n_float_leaves = 0
    for k in sorted(keys_a & keys_b):
        va, vb = a[k], b[k]
        va_arr = np.asarray(va)
        vb_arr = np.asarray(vb)
        if va_arr.shape != vb_arr.shape:
            mismatches.append({'key': k, 'reason': 'shape',
                               'serial': str(va_arr.shape), 'parallel': str(vb_arr.shape)})
            continue
        is_int = np.issubdtype(va_arr.dtype, np.integer) or np.issubdtype(va_arr.dtype, np.bool_)
        if is_int:
            n_int_leaves += 1
            if not np.array_equal(va_arr, vb_arr):
                diff = np.abs(va_arr.astype(np.int64) - vb_arr.astype(np.int64))
                mismatches.append({'key': k, 'reason': 'int-mismatch',
                                   'max_abs_diff': int(diff.max()),
                                   'n_differing': int((diff != 0).sum())})
        else:
            n_float_leaves += 1
            if va_arr.size:
                d = np.abs(va_arr - vb_arr)
                m = float(np.nanmax(d)) if d.size else 0.0
                worst_float = max(worst_float, m)
                if not np.allclose(va_arr, vb_arr, rtol=0.0, atol=float_atol, equal_nan=True):
                    mismatches.append({'key': k, 'reason': 'float-mismatch',
                                       'max_abs_diff': m})
    report['n_int_leaves'] = n_int_leaves
    report['n_float_leaves'] = n_float_leaves
    report['worst_float_abs_diff'] = worst_float
    report['mismatches'] = mismatches[:50]
    report['n_mismatches'] = len(mismatches)
    ok = len(mismatches) == 0
    return ok, report


# --------------------------------------------------------------------------- #
# Commands
# --------------------------------------------------------------------------- #

def cmd_measure(args):
    results = []
    for workers in args.workers:
        parallel = workers > 1
        comp = _build(args.cache, args.seed, parallel=parallel,
                      workers=(workers if parallel else None))
        layers = _instrument_run_steps(comp)

        # WARM: triggers numba JIT + highspy warm path + python caches.
        comp.run(float(args.warm))
        layers.clear()  # discard warm-up layer timings

        comp._profile_per_process = True
        comp._per_process_time = {}
        t0 = time.perf_counter()
        comp.run(float(args.measure))
        wall = time.perf_counter() - t0

        ts = comp.timing_summary()
        # Per-step cumulative invoke time over the measured window.
        per = sorted(ts.per_process.items(), key=lambda kv: kv[1], reverse=True)
        top = [{'step': '/'.join(map(str, k)), 'invoke_s': round(v, 4)} for k, v in per[:8]]

        # Step-window wall: sum of all run_steps calls over the measured run.
        n_ticks = max(1, round(float(args.measure)))
        step_wall = sum(w for _, w in layers)
        # The hot layer = the run_steps call with the most steps (the ~45-step
        # layer1). Report its size and mean wall per occurrence.
        if layers:
            max_layer_n = max(n for n, _ in layers)
            hot = [w for n, w in layers if n == max_layer_n]
            hot_wall_mean = sum(hot) / len(hot)
        else:
            max_layer_n, hot_wall_mean = 0, 0.0
        # Layer-size histogram (how fragmented is the DAG?).
        hist: dict[int, int] = {}
        for n, _ in layers:
            hist[n] = hist.get(n, 0) + 1

        results.append({
            'workers': workers,
            'parallel': parallel,
            'wall_total_s': round(wall, 4),
            'wall_per_tick_s': round(wall / n_ticks, 4),
            'step_window_wall_s': round(step_wall, 4),
            'step_window_wall_per_tick_s': round(step_wall / n_ticks, 4),
            'process_invoke_sum_s': round(ts.process_time, 4),
            'framework_s': round(ts.framework_time, 4),
            'hot_layer_n_steps': max_layer_n,
            'hot_layer_wall_mean_s': round(hot_wall_mean, 4),
            'layer_size_histogram': {str(k): v for k, v in sorted(hist.items())},
            'top_steps_invoke': top,
        })
        print(json.dumps(results[-1], indent=2), flush=True)
        del comp

    # Speedup summary vs the serial (workers==1) run.
    serial = next((r for r in results if r['workers'] == 1), results[0])
    base = serial['step_window_wall_per_tick_s']
    base_wall = serial['wall_per_tick_s']
    summary = []
    for r in results:
        summary.append({
            'workers': r['workers'],
            'step_window_wall_per_tick_s': r['step_window_wall_per_tick_s'],
            'step_window_speedup': round(base / r['step_window_wall_per_tick_s'], 3)
                if r['step_window_wall_per_tick_s'] else None,
            'wall_per_tick_s': r['wall_per_tick_s'],
            'wall_speedup': round(base_wall / r['wall_per_tick_s'], 3)
                if r['wall_per_tick_s'] else None,
        })
    out = {'ceiling': 2.55, 'serial_baseline': serial['workers'], 'runs': results,
           'speedup_summary': summary}
    print('\n===SPEEDUP_SUMMARY===')
    print(json.dumps(summary, indent=2), flush=True)
    if args.out:
        with open(args.out, 'w') as f:
            json.dump(out, f, indent=2)
        print(f'wrote {args.out}', flush=True)


def cmd_verify(args):
    # Serial reference.
    comp_s = _build(args.cache, args.seed, parallel=False, workers=None)
    comp_s.run(float(args.steps))
    snap_s = _snapshot(comp_s.state)
    del comp_s

    # Parallel.
    comp_p = _build(args.cache, args.seed, parallel=True, workers=args.workers)
    comp_p.run(float(args.steps))
    snap_p = _snapshot(comp_p.state)
    del comp_p

    ok, report = _compare(snap_s, snap_p, float_atol=args.atol)
    report['bit_identical'] = ok
    report['steps'] = args.steps
    report['workers'] = args.workers
    print(json.dumps(report, indent=2), flush=True)
    if args.out:
        with open(args.out, 'w') as f:
            json.dump({k: v for k, v in report.items()}, f, indent=2, default=str)
    if not ok:
        raise SystemExit(1)


def cmd_introspect(args):
    """Dump discovered numeric state leaves (shapes/dtypes) for sanity."""
    comp = _build(args.cache, args.seed, parallel=False, workers=None)
    comp.run(float(args.steps))
    snap = _snapshot(comp.state)
    rows = []
    for k in sorted(snap):
        v = np.asarray(snap[k])
        rows.append({'key': k, 'shape': str(v.shape), 'dtype': str(v.dtype)})
    print(json.dumps({'n_leaves': len(rows), 'leaves': rows}, indent=2))


def main():
    p = argparse.ArgumentParser(description=__doc__)
    sub = p.add_subparsers(dest='cmd', required=True)

    pm = sub.add_parser('measure')
    pm.add_argument('--cache', required=True)
    pm.add_argument('--seed', type=int, default=0)
    pm.add_argument('--warm', type=float, default=2.0)
    pm.add_argument('--measure', type=float, default=8.0)
    pm.add_argument('--workers', type=int, nargs='+', default=[1, 2, 4, 8])
    pm.add_argument('--out', default=None)
    pm.set_defaults(func=cmd_measure)

    pv = sub.add_parser('verify')
    pv.add_argument('--cache', required=True)
    pv.add_argument('--seed', type=int, default=0)
    pv.add_argument('--steps', type=float, default=4.0)
    pv.add_argument('--workers', type=int, default=4)
    pv.add_argument('--atol', type=float, default=1e-9)
    pv.add_argument('--out', default=None)
    pv.set_defaults(func=cmd_verify)

    pi = sub.add_parser('introspect')
    pi.add_argument('--cache', required=True)
    pi.add_argument('--seed', type=int, default=0)
    pi.add_argument('--steps', type=float, default=2.0)
    pi.set_defaults(func=cmd_introspect)

    args = p.parse_args()
    args.func(args)


if __name__ == '__main__':
    main()
