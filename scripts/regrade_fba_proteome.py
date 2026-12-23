#!/usr/bin/env python3
"""Recompute three literature-validation correlations from a viva-ecoli-core sweep.

This is a self-contained port of two OLD-engine (v2ecoli) analyses onto
viva-ecoli-core's ported ParCa/validation loaders.  It reads a vEcoli-shaped,
hive-partitioned parquet sweep (DuckDB) and recomputes:

  1. Toya-2010 central-carbon flux Pearson R (linear space, signed fluxes), and
  2/3. Schmidt-2016 (glucose) and Wisniewski-2014 proteome Pearson r
       (log10(x+1) space).

Ported FAITHFULLY (exact math, units, filters) from:

  * Toya flux:
    ~/code/v2ecoli/v2ecoli/workflow/analyses/central_carbon_metabolism_scatter.py
    - _DATA_COLUMNS (lines ~50-57)
    - t=0 empty-FBA row drop (line ~110)
    - 1:1 base_reaction_ids<->flux-width alignment assertion (lines ~115-124)
    - flux unit conversion (lines ~126-136):
        model `base_reaction_fluxes` are mmol/gDW/s.
        coefficient = (dry_mass / cell_mass) * cell_density[g/L]
        flux_mmol_per_gDW_per_h = flux_raw / coefficient * 3600
    - per-agent mean then mean over agents; intersect with Toya reactions;
      scipy.stats.pearsonr on signed, linear-space fluxes (lines ~138-195).
    Toya experimental fluxes are Unum mmol/g/h -> .asNumber(units.mmol/units.g/units.h).

  * Proteome:
    ~/code/v2ecoli/v2ecoli/workflow/analyses/protein_counts_validation.py
    - average `listeners__monomer_counts` over the lineage (lines ~100-129)
    - sim monomer ids = sim_data.process.translation.monomer_data["id"];
      length must equal the monomer_counts width (lines ~134-142)
    - intersect sim ids with each validation set's monomerId ("MONOMER[c]")
      (lines ~40-72, 147-160)
    - pearsonr(np.log10(sim+1), np.log10(val+1)) (lines ~230-235)
      Schmidt uses the glucose column; Wisniewski uses mean of rep1-3 (the
      validation_data loader already stores that as avgCounts).

viva-ecoli-core APIs used (imported lazily inside main(), engine venv required):
  from viva_ecoli_core.processes.parca.data_loader import load_parca_state, hydrate_sim_data_from_state
  from viva_ecoli_core.library.validation_data import build_validation_data
  from wholecell.utils import units

Multiseed-scale filters (matched to the v2ecoli `multiseed` analyses):
  WHERE variant = 0
    AND CAST(agent_id AS VARCHAR) NOT LIKE '%1%'
    AND generation >= gen_min        (default gen_min = 3, the settled-state window)

Aggregation (matched to each source analysis):
  Toya flux: per-agent mean over timepoints, then mean over agents
    (central_carbon_metabolism_scatter).
  Proteome: flat mean of monomer_counts over all filtered rows, matching
    protein_counts_validation's single avg(monomer_counts) over the multiseed
    selection.

HONESTY: never fabricate.  A missing required column, or an array width that does
not equal its id list, raises a clear error rather than silently falling back.
"""

from __future__ import annotations

import argparse
import glob
import json
import os
import sys

import duckdb
import numpy as np
from scipy.stats import pearsonr


# ---------------------------------------------------------------------------
# Parquet columns (ported from central_carbon_metabolism_scatter._DATA_COLUMNS)
# ---------------------------------------------------------------------------

FLUX_COL = "listeners__fba_results__base_reaction_fluxes"
MONOMER_COL = "listeners__monomer_counts"
CELL_MASS_COL = "listeners__mass__cell_mass"
DRY_MASS_COL = "listeners__mass__dry_mass"
PARTITION_COLS = ["variant", "lineage_seed", "generation", "agent_id"]


# ---------------------------------------------------------------------------
# Parquet discovery / source
# ---------------------------------------------------------------------------

def _find_parquet_files(sweep: str) -> list[str]:
    """Return the HISTORY parquet files under ``sweep`` (file or directory).

    viva-ecoli-core writes hive-partitioned ``.pq`` under
    ``<out_dir>/<experiment_id>/history/.../generation=N/agent_id=M/<step>.pq``;
    the sibling ``configuration/`` and ``success/`` trees are NOT history and
    must be excluded (they carry config/success columns, not listeners).
    """
    if os.path.isfile(sweep):
        return [sweep]
    files = sorted(glob.glob(os.path.join(sweep, "**", "history", "**", "*.pq"), recursive=True))
    if not files:
        raise FileNotFoundError(f"No history/**/*.pq files found under sweep dir: {sweep}")
    return files


def _parquet_source(files: list[str]) -> str:
    """Build a ``read_parquet([...], hive_partitioning=true)`` SQL source."""
    escaped = ", ".join("'" + f.replace("'", "''") + "'" for f in files)
    return f"read_parquet([{escaped}], hive_partitioning=true)"


def _assert_columns_present(conn, source: str, required: list[str]) -> None:
    """Fail loud if any required column is absent from the parquet schema."""
    cols = {r[0] for r in conn.execute(f"DESCRIBE SELECT * FROM {source}").fetchall()}
    missing = [c for c in required if c not in cols]
    if missing:
        raise ValueError(
            f"Required column(s) missing from parquet sweep: {missing}. "
            f"Present columns include: {sorted(cols)[:40]}"
        )


def _agent_keys(seeds, gens, agents) -> list[tuple[int, int, object]]:
    """Unique (lineage_seed, generation, agent_id) triples, order-stable."""
    seen: dict[tuple[int, int, object], None] = {}
    for s, g, a in zip(seeds, gens, agents):
        seen.setdefault((int(s), int(g), a), None)
    return list(seen.keys())


# ---------------------------------------------------------------------------
# Toya 2010 flux Pearson R
# ---------------------------------------------------------------------------

def _compute_toya(conn, source, gen_min, sim_data, validation_data, units):
    """Port of central_carbon_metabolism_scatter.py lines ~99-195."""
    base_reaction_ids = list(sim_data.process.metabolism.base_reaction_ids)
    base_reaction_id_to_index = {rid: i for i, rid in enumerate(base_reaction_ids)}

    _assert_columns_present(
        conn, source, [FLUX_COL, CELL_MASS_COL, DRY_MASS_COL] + PARTITION_COLS
    )

    sql = f"""
        SELECT
            agent_id, generation, lineage_seed,
            {FLUX_COL} AS flux,
            {CELL_MASS_COL} AS cell_mass,
            {DRY_MASS_COL} AS dry_mass
        FROM {source}
        WHERE CAST(variant AS INTEGER) = 0
          AND CAST(agent_id AS VARCHAR) NOT LIKE '%1%'
          AND CAST(generation AS INTEGER) >= {int(gen_min)}
    """
    rows = conn.execute(sql).fetchnumpy()

    flux_raw = rows["flux"]
    n_rows = len(flux_raw)
    if n_rows == 0:
        raise ValueError(
            "No flux rows after multiseed filters (variant=0, agent_id NOT LIKE "
            f"'%1%', generation >= {gen_min})."
        )

    # Drop t=0 rows where FBA has not run (empty flux array).
    keep = np.array([f is not None and len(f) > 0 for f in flux_raw], dtype=bool)
    if not keep.any():
        raise ValueError("No non-empty FBA flux rows found after filtering.")
    flux_raw = flux_raw[keep]
    cell_mass = np.asarray(rows["cell_mass"], dtype=float)[keep]
    dry_mass = np.asarray(rows["dry_mass"], dtype=float)[keep]
    seeds = rows["lineage_seed"][keep]
    gens = rows["generation"][keep]
    agents = rows["agent_id"][keep]

    # 1:1 alignment assertion.
    flux_width = len(flux_raw[0])
    if len(base_reaction_ids) != flux_width:
        raise ValueError(
            f"base_reaction_ids ({len(base_reaction_ids)}) != flux width "
            f"({flux_width}); sim_data does not pair with this parquet."
        )

    fluxes_full = np.stack([np.asarray(f, dtype=float) for f in flux_raw])  # (N, n_rxns)

    # Convert mmol/gDW/s -> mmol/gDW/h.
    cell_density = sim_data.constants.cell_density.asNumber(units.g / units.L)
    coefficient = dry_mass / cell_mass * cell_density       # (N,)
    fluxes_converted = fluxes_full / coefficient[:, np.newaxis] * 3600

    # Per-agent mean over timepoints, then mean over agents.
    keys = _agent_keys(seeds, gens, agents)
    per_agent_means = []
    for seed, gen, agent in keys:
        mask = (
            (seeds.astype(np.int64) == seed)
            & (gens.astype(np.int64) == gen)
            & (agents == agent)
        )
        per_agent_means.append(fluxes_converted[mask].mean(axis=0))
    per_agent_means = np.stack(per_agent_means)              # (n_agents, n_rxns)
    model_mean_flux = per_agent_means.mean(axis=0)           # (n_rxns,)

    mmol_per_g_per_h = units.mmol / units.g / units.h
    toya = validation_data.reactionFlux.toya2010fluxes
    toya_reactions = toya["reactionID"]
    toya_fluxes = toya["reactionFlux"]
    toya_flux_dict = dict(zip(toya_reactions, toya_fluxes))

    model_vals, toya_vals = [], []
    for rxn, toya_flux in toya_flux_dict.items():
        if rxn in base_reaction_id_to_index:
            model_vals.append(float(model_mean_flux[base_reaction_id_to_index[rxn]]))
            toya_vals.append(float(toya_flux.asNumber(mmol_per_g_per_h)))

    if len(model_vals) < 2:
        raise ValueError(
            f"Only {len(model_vals)} Toya reactions intersected base_reaction_ids; "
            "cannot compute a Pearson R."
        )

    r = pearsonr(np.array(model_vals), np.array(toya_vals))[0]
    return float(r), len(model_vals), len(keys)


# ---------------------------------------------------------------------------
# Schmidt / Wisniewski proteome Pearson r
# ---------------------------------------------------------------------------

def _match_counts(validation_counts, avg_sim_counts, validation_ids, simulation_ids):
    """Port of protein_counts_validation._get_simulated_validation_counts."""
    sim_ids = list(simulation_ids)
    val_ids = list(validation_ids)
    overlap = set(sim_ids) & set(val_ids)
    if not overlap:
        raise ValueError(
            f"Zero overlap between {len(sim_ids)} sim monomer IDs and "
            f"{len(val_ids)} validation IDs — check ID format (e.g. 'MONOMER[c]')."
        )
    sim_idx = {s: i for i, s in enumerate(sim_ids) if s in overlap}
    val_idx = {v: i for i, v in enumerate(val_ids) if v in overlap}
    ids = list(overlap)
    sim_filtered = avg_sim_counts[[sim_idx[m] for m in ids]]
    val_filtered = validation_counts[[val_idx[m] for m in ids]]
    return sim_filtered, val_filtered


def _compute_proteome(conn, source, gen_min, sim_data, validation_data):
    """Port of protein_counts_validation.py lines ~40-236.

    avg_sim_counts: flat mean of monomer_counts over all filtered rows, matching
    the source's single avg(monomer_counts) over the multiseed selection.
    """
    _assert_columns_present(conn, source, [MONOMER_COL] + PARTITION_COLS)

    sql = f"""
        SELECT
            agent_id, generation, lineage_seed,
            {MONOMER_COL} AS monomer_counts
        FROM {source}
        WHERE CAST(variant AS INTEGER) = 0
          AND CAST(agent_id AS VARCHAR) NOT LIKE '%1%'
          AND CAST(generation AS INTEGER) >= {int(gen_min)}
    """
    rows = conn.execute(sql).fetchnumpy()
    counts_raw = rows["monomer_counts"]
    n_rows = len(counts_raw)
    if n_rows == 0:
        raise ValueError(
            "No monomer_counts rows after multiseed filters (variant=0, agent_id "
            f"NOT LIKE '%1%', generation >= {gen_min})."
        )

    keep = np.array([c is not None and len(c) > 0 for c in counts_raw], dtype=bool)
    if not keep.any():
        raise ValueError("No non-empty monomer_counts rows found after filtering.")
    counts_raw = counts_raw[keep]

    counts_full = np.stack([np.asarray(c, dtype=float) for c in counts_raw])  # (N, n_mon)

    sim_monomer_ids = list(sim_data.process.translation.monomer_data["id"])
    if counts_full.shape[1] != len(sim_monomer_ids):
        raise ValueError(
            f"monomer_counts width ({counts_full.shape[1]}) != sim monomer_ids "
            f"length ({len(sim_monomer_ids)}); listeners__monomer_counts does not "
            "pair with sim_data.process.translation.monomer_data."
        )

    # Flat mean over all filtered rows (matches protein_counts_validation's single
    # avg(monomer_counts) over the multiseed selection).
    avg_sim_counts = counts_full.mean(axis=0)   # (n_mon,)

    schmidt = validation_data.protein.schmidt2015Data
    wisniewski = validation_data.protein.wisniewski2014Data

    sim_schmidt, val_schmidt = _match_counts(
        schmidt["glucoseCounts"], avg_sim_counts, schmidt["monomerId"], sim_monomer_ids
    )
    sim_wis, val_wis = _match_counts(
        wisniewski["avgCounts"], avg_sim_counts, wisniewski["monomerId"], sim_monomer_ids
    )

    schmidt_r = float(
        pearsonr(np.log10(sim_schmidt + 1), np.log10(val_schmidt + 1))[0]
    )
    wis_r = float(
        pearsonr(np.log10(sim_wis + 1), np.log10(val_wis + 1))[0]
    )
    return {
        "schmidt_pearson_r": schmidt_r,
        "wisniewski_pearson_r": wis_r,
        "n_schmidt_overlap": int(len(sim_schmidt)),
        "n_wisniewski_overlap": int(len(sim_wis)),
        "n_sim_monomers": int(len(sim_monomer_ids)),
    }


# ---------------------------------------------------------------------------
# CLI
# ---------------------------------------------------------------------------

def _build_parser() -> argparse.ArgumentParser:
    p = argparse.ArgumentParser(
        description=(
            "Recompute Toya-2010 flux R and Schmidt/Wisniewski proteome r from a "
            "viva-ecoli-core parquet sweep (requires the engine venv)."
        )
    )
    p.add_argument("--sweep", required=True, help="Directory of (or single) parquet file(s).")
    p.add_argument("--parca-state", required=True, help="Path to parca_state.pkl(.gz).")
    p.add_argument("--gen-min", type=int, default=3, help="Settled-state generation floor (default 3).")
    p.add_argument("--out", required=True, help="Output JSON path.")
    return p


def main(argv: list[str] | None = None) -> int:
    args = _build_parser().parse_args(argv)

    # Engine imports are guarded here so py_compile and --help work without the
    # engine installed on this machine.
    try:
        from viva_ecoli_core.processes.parca.data_loader import (
            load_parca_state,
            hydrate_sim_data_from_state,
        )
        from viva_ecoli_core.library.validation_data import build_validation_data
        from wholecell.utils import units
    except Exception as exc:  # pragma: no cover - environment guard
        print(
            "ERROR: viva_ecoli_core / wholecell not importable — run with the "
            f"engine venv.\n  {type(exc).__name__}: {exc}",
            file=sys.stderr,
        )
        return 2

    files = _find_parquet_files(args.sweep)
    source = _parquet_source(files)

    sim_data = hydrate_sim_data_from_state(load_parca_state(args.parca_state))
    validation_data = build_validation_data(sim_data)
    if getattr(validation_data, "reactionFlux", None) is None:
        raise ValueError(
            "validation_data.reactionFlux is None — the Toya 2010 flat file "
            "(toya_2010_central_carbon_fluxes.tsv) is missing from viva_ecoli_core."
        )

    conn = duckdb.connect()
    try:
        toya_r, n_toya, n_agents = _compute_toya(
            conn, source, args.gen_min, sim_data, validation_data, units
        )
        prot = _compute_proteome(
            conn, source, args.gen_min, sim_data, validation_data
        )
    finally:
        conn.close()

    result = {
        "toya_pearson_r": toya_r,
        "n_toya_reactions": n_toya,
        "schmidt_pearson_r": prot["schmidt_pearson_r"],
        "n_schmidt_overlap": prot["n_schmidt_overlap"],
        "wisniewski_pearson_r": prot["wisniewski_pearson_r"],
        "n_wisniewski_overlap": prot["n_wisniewski_overlap"],
        "n_sim_monomers": prot["n_sim_monomers"],
        "gen_min": int(args.gen_min),
        "n_agents": int(n_agents),
        "sweep": os.path.abspath(args.sweep),
        "parca_state": os.path.abspath(args.parca_state),
    }

    with open(args.out, "w", encoding="utf-8") as fh:
        json.dump(result, fh, indent=2, sort_keys=True)

    print("Literature-validation regrade")
    print(f"  sweep           : {result['sweep']}")
    print(f"  parca_state     : {result['parca_state']}")
    print(f"  gen_min         : {result['gen_min']}   n_agents: {result['n_agents']}")
    print(
        f"  Toya 2010 flux R: {toya_r:+.4f}  (n={n_toya} reactions)"
    )
    print(
        f"  Schmidt 2016 r  : {prot['schmidt_pearson_r']:+.4f}  "
        f"(n={prot['n_schmidt_overlap']} / {prot['n_sim_monomers']} monomers)"
    )
    print(
        f"  Wisniewski r    : {prot['wisniewski_pearson_r']:+.4f}  "
        f"(n={prot['n_wisniewski_overlap']} / {prot['n_sim_monomers']} monomers)"
    )
    print(f"  wrote JSON      : {os.path.abspath(args.out)}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
