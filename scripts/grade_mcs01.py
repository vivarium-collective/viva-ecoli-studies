#!/usr/bin/env python3
"""Grade mcs-01 ppGpp–replication coupling study on ecoli-core parquet runs.

Reads two hive-partitioned parquet dirs (basal and with_aa) and computes:
  - origins_per_cell  (listeners__replication_data__number_of_oric)
  - ppgpp_conc        (listeners__growth_limits__ppgpp_conc)
  - rela_conc         (listeners__growth_limits__rela_conc)
  - ribosome_conc     (listeners__growth_limits__ribosome_conc)
  - cell_mass         (listeners__mass__cell_mass)
  - growth_rate       (listeners__mass__instantaneous_growth_rate, /s -> /h)
  - initiation_mass   = cell_mass / origins_per_cell

Pass/fail tests (from study.yaml behavior_tests):
  1. origins-scale-with-growth-rate: slope > 0 (origins rise from basal -> with_aa)
  2. ppgpp-anticorrelates-growth: ppgpp_conc(basal) > ppgpp_conc(with_aa)
  3. initiation-mass-constant: CV of initiation_mass across conditions < 0.15

Usage:
  python scripts/grade_mcs01.py \\
    --basal-dir /tmp/mcs01_full_basal \\
    --with-aa-dir /tmp/mcs01_full_with_aa \\
    [--gen-min 2]
"""
from __future__ import annotations

import argparse
import sys
import math

import duckdb
import numpy as np


HISTORY_GLOB = "**/*.pq"


def _mean_metrics(con, parquet_glob: str, gen_min: int) -> dict:
    """Compute per-condition means over settled generations."""
    sql = f"""
    SELECT
        mean(listeners__replication_data__number_of_oric) AS origins_per_cell,
        mean(listeners__growth_limits__ppgpp_conc)        AS ppgpp_conc,
        mean(listeners__growth_limits__rela_conc)         AS rela_conc,
        mean(listeners__growth_limits__ribosome_conc)     AS ribosome_conc,
        mean(listeners__mass__cell_mass)                  AS cell_mass,
        mean(listeners__mass__instantaneous_growth_rate)  AS growth_rate_per_s,
        stddev(listeners__replication_data__number_of_oric) AS origins_std,
        count(*)                                           AS n_ticks
    FROM read_parquet('{parquet_glob}/mcs*/**/*.pq', hive_partitioning=true)
    WHERE generation >= {gen_min}
      AND listeners__replication_data__number_of_oric > 0
    """
    row = con.execute(sql).fetchone()
    if row is None or row[7] == 0:
        raise RuntimeError(f"No data returned from {parquet_glob} (gen>={gen_min})")
    origins, ppgpp, rela, rib, cmass, gr_s, origins_std, n = row
    gr_h = gr_s * 3600.0 if gr_s is not None else None
    return {
        "origins_per_cell": origins,
        "origins_cv": origins_std / origins if origins else None,
        "ppgpp_conc": ppgpp,
        "rela_conc": rela,
        "ribosome_conc": rib,
        "cell_mass": cmass,
        "initiation_mass": cmass / origins if origins else None,
        "growth_rate_per_h": gr_h,
        "n_ticks": n,
    }


def _cv(vals: list[float]) -> float:
    a = np.array(vals)
    return float(np.std(a) / np.mean(a))


def main(argv=None) -> int:
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--basal-dir", required=True)
    p.add_argument("--with-aa-dir", required=True)
    p.add_argument("--gen-min", type=int, default=2,
                   help="Min generation to include (burn-in filter)")
    args = p.parse_args(argv)

    con = duckdb.connect()

    print(f"Reading basal parquet from: {args.basal_dir} (gen>={args.gen_min})")
    basal = _mean_metrics(con, args.basal_dir, args.gen_min)
    print(f"Reading with_aa parquet from: {args.with_aa_dir} (gen>={args.gen_min})")
    with_aa = _mean_metrics(con, args.with_aa_dir, args.gen_min)

    print()
    print("=" * 60)
    print("MCS-01 ecoli-core RE-GRADE RESULTS")
    print("=" * 60)
    print(f"{'Metric':<30} {'Basal':>12} {'With_AA':>12}")
    print("-" * 60)
    for k in ["growth_rate_per_h", "origins_per_cell", "ppgpp_conc",
              "rela_conc", "ribosome_conc", "cell_mass", "initiation_mass"]:
        bv = basal.get(k)
        wv = with_aa.get(k)
        print(f"  {k:<28} {bv:>12.3f} {wv:>12.3f}")
    print(f"  {'n_ticks (basal/with_aa)':<28} {basal['n_ticks']:>12} {with_aa['n_ticks']:>12}")
    print()

    # --- TEST 1: origins scale with growth rate ---
    orig_slope = (with_aa["origins_per_cell"] - basal["origins_per_cell"]) / \
                 (with_aa["growth_rate_per_h"] - basal["growth_rate_per_h"])
    t1 = orig_slope > 0
    print(f"TEST 1 origins-scale-with-growth-rate:")
    print(f"  slope = ({with_aa['origins_per_cell']:.3f} - {basal['origins_per_cell']:.3f}) /"
          f"  ({with_aa['growth_rate_per_h']:.3f} - {basal['growth_rate_per_h']:.3f})")
    print(f"  slope = {orig_slope:.3f} per (1/h)  → {'PASS' if t1 else 'FAIL'}")

    # --- TEST 2: ppgpp anti-correlates with growth ---
    t2 = basal["ppgpp_conc"] > with_aa["ppgpp_conc"]
    ppgpp_ratio = basal["ppgpp_conc"] / with_aa["ppgpp_conc"] if with_aa["ppgpp_conc"] else None
    print(f"\nTEST 2 ppgpp-anticorrelates-growth:")
    print(f"  basal ppgpp={basal['ppgpp_conc']:.2f}  with_aa ppgpp={with_aa['ppgpp_conc']:.2f}"
          f"  ratio={ppgpp_ratio:.2f}x  → {'PASS' if t2 else 'FAIL'}")

    # --- TEST 3: initiation mass constant (CV < 15%) ---
    init_masses = [basal["initiation_mass"], with_aa["initiation_mass"]]
    cv_init = _cv(init_masses)
    t3 = cv_init < 0.15
    print(f"\nTEST 3 initiation-mass-constant:")
    print(f"  basal={basal['initiation_mass']:.1f}fg  with_aa={with_aa['initiation_mass']:.1f}fg"
          f"  CV={cv_init:.3f}  → {'PASS' if t3 else 'FAIL'}")

    print()
    overall = "PASS" if (t1 and t2) else "PARTIAL" if (t1 or t2) else "FAIL"
    print(f"OVERALL: {overall} (primary: T1={t1}, T2={t2}; secondary: T3={t3})")

    print()
    print("--- YAML snippet for engine_migration update ---")
    verdict = "fully_regraded_ecoli_core" if (t1 and t2) else "partially_regraded_primary_pass" if (t1 or t2) else "fully_regraded_ecoli_core_FAIL"
    print(f"  verdicts_status: {verdict}")
    print(f"  basal_growth_rate_per_h: {basal['growth_rate_per_h']:.3f}")
    print(f"  basal_origins_per_cell: {basal['origins_per_cell']:.3f}")
    print(f"  basal_ppgpp_conc: {basal['ppgpp_conc']:.2f}")
    print(f"  basal_rela_conc: {basal['rela_conc']:.4f}")
    print(f"  basal_initiation_mass_fg: {basal['initiation_mass']:.1f}")
    print(f"  with_aa_growth_rate_per_h: {with_aa['growth_rate_per_h']:.3f}")
    print(f"  with_aa_origins_per_cell: {with_aa['origins_per_cell']:.3f}")
    print(f"  with_aa_ppgpp_conc: {with_aa['ppgpp_conc']:.2f}")
    print(f"  with_aa_rela_conc: {with_aa['rela_conc']:.4f}")
    print(f"  with_aa_initiation_mass_fg: {with_aa['initiation_mass']:.1f}")
    print(f"  origins_growth_slope_per_h: {orig_slope:.3f}")
    print(f"  ppgpp_ratio_basal_over_rich: {ppgpp_ratio:.2f}")
    print(f"  initiation_mass_cv: {cv_init:.3f}")

    return 0 if (t1 and t2) else 1


if __name__ == "__main__":
    raise SystemExit(main())
