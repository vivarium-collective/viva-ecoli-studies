#!/usr/bin/env python3
"""Grade mcs-06 stochastic D-period: noise-OFF vs noise-ON interdivision-time CV.

Reads two basal parquet dirs (noise OFF and ON with VIVA_ECOLI_CORE_D_PERIOD_CV=0.15)
and computes interdivision-time CV, mean generation time, and pass/fail.

Tests (from study.yaml):
  cv-restored-to-band: CV_on in [0.10, 0.30]  (from under ~0.07)
  mean-generation-time-preserved: |mean_on - mean_off| / mean_off < 0.10

Usage:
  python scripts/grade_mcs06_dperiod.py \\
    --noise-off-dir /tmp/mcs01_full_basal \\
    --noise-on-dir /tmp/mcs06_dperiod_on \\
    [--gen-min 2]
"""
from __future__ import annotations

import argparse
import numpy as np
import duckdb


def _div_times(con, parquet_dir: str, gen_min: int) -> np.ndarray:
    import glob as glob_mod
    files = glob_mod.glob(f"{parquet_dir}/**/history/**/*.pq", recursive=True)
    if not files:
        raise RuntimeError(f"No history parquet files found in {parquet_dir}")
    pq = "[" + ", ".join(f"'{f}'" for f in sorted(files)) + "]"
    rows = con.execute(
        f"SELECT lineage_seed, generation, agent_id, max(global_time)-min(global_time) as tau "
        f"FROM read_parquet({pq}, hive_partitioning=true) WHERE generation >= {gen_min} "
        f"GROUP BY lineage_seed, generation, agent_id ORDER BY lineage_seed, generation"
    ).fetchall()
    taus = np.array([r[3]/60.0 for r in rows if r[3] is not None and r[3] > 60])
    return taus


def main(argv=None) -> int:
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--noise-off-dir", required=True)
    p.add_argument("--noise-on-dir", required=True)
    p.add_argument("--gen-min", type=int, default=2)
    args = p.parse_args(argv)

    con = duckdb.connect()

    taus_off = _div_times(con, args.noise_off_dir, args.gen_min)
    taus_on = _div_times(con, args.noise_on_dir, args.gen_min)

    if len(taus_off) == 0 or len(taus_on) == 0:
        print("ERROR: Empty division time data")
        return 1

    mean_off = float(np.mean(taus_off))
    cv_off = float(np.std(taus_off) / mean_off)
    mean_on = float(np.mean(taus_on))
    cv_on = float(np.std(taus_on) / mean_on)
    mean_shift_pct = (mean_on - mean_off) / mean_off * 100

    print("=== MCS-06: Stochastic D-period heterogeneity ===")
    print(f"  noise OFF: n={len(taus_off)}  mean_tau={mean_off:.1f} min  CV={cv_off:.4f}")
    print(f"  noise ON:  n={len(taus_on)}   mean_tau={mean_on:.1f} min  CV={cv_on:.4f}")
    print(f"  mean generation shift: {mean_shift_pct:+.1f}%")

    t1 = 0.10 <= cv_on <= 0.30
    t2 = abs(mean_shift_pct) < 10.0

    print(f"\n  T1 cv-restored-to-band [0.10,0.30]: {cv_on:.4f} → {'PASS' if t1 else 'FAIL'}")
    print(f"  T2 mean-generation-time-preserved (<10% shift): {mean_shift_pct:+.1f}% → {'PASS' if t2 else 'FAIL'}")

    print("\n--- YAML snippet ---")
    verdict = "fully_regraded_ecoli_core" if (t1 and t2) else "partially_regraded"
    print(f"  verdicts_status: {verdict}")
    print(f"  noise_off_cv: {cv_off:.4f}")
    print(f"  noise_off_mean_tau_min: {mean_off:.1f}")
    print(f"  noise_off_n_cells: {len(taus_off)}")
    print(f"  noise_on_cv: {cv_on:.4f}")
    print(f"  noise_on_mean_tau_min: {mean_on:.1f}")
    print(f"  noise_on_n_cells: {len(taus_on)}")
    print(f"  mean_shift_pct: {mean_shift_pct:.1f}")

    return 0 if (t1 and t2) else 1


if __name__ == "__main__":
    raise SystemExit(main())
