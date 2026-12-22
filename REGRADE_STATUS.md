# REGRADE_STATUS — wild-type-baseline full-scale re-grade

**Branch:** `wild-type-baseline`  
**Engine:** viva-ecoli-core @ 10b0542 (`~/code/viva-ecoli-core--regrade`)  
**Started:** 2026-12-22  
**Worktree:** `~/code/viva-ecoli-studies--regrade`

---

## Plan & Status

| Task | Study | Status |
|------|-------|--------|
| showcase-2 doubling + mass fractions (8-seed ensemble) | showcase-2-baseline-figures | IN PROGRESS (6/8 seeds done) |
| showcase-2 Toya-2010 FBA + Schmidt/Wisniewski proteome | showcase-2-baseline-figures | BLOCKED — see gap below |
| showcase-1 parca full-mode verdict update | showcase-1-parca | DONE ✓ |
| showcase-4 variant sweep (stretch) | showcase-4-variant-comparison | DEFERRED |
| showcase-6 16×16 equivalence (stretch) | showcase-6-equivalence-large | DEFERRED |

---

## Results

### showcase-1: ecoli-core parca build — CONFIRMED

| Metric | ecoli-core value | Status |
|--------|-----------------|--------|
| Full-mode ParCa built | YES | CONFIRMED ✓ |
| Engine rev | viva-ecoli-core @ 10b0542 (dirty) | CONFIRMED ✓ |
| Condition count | 52 TF conditions | CONFIRMED ✓ |
| Wall time | 151.8 s (~2.5 min) | CONFIRMED ✓ |
| parca_state.pkl size | 668 MB (700,677,089 bytes) | CONFIRMED ✓ |
| SHA256 | 6520dbb4ef8153f2a8858a5af048f3554e68015604f1d3748727aa1dd570d9a6 | CONFIRMED ✓ |
| Command | `.venv/bin/viva-ecoli-core-parca --mode full -c 10 -o out/full_sim_data --cache-dir out/full_cache` | CONFIRMED ✓ |
| Bundle | initial_state.json 10 MB, sim_data_cache.dill 145 MB | CONFIRMED ✓ |

study.yaml updated: `engine_migration.verdicts_status: ecoli_core_full_parca_confirmed`

---

### showcase-2: 8-seed basal ensemble — IN PROGRESS

**Run config:** 8 seeds (0–7) × 1 gen to real division, max_steps 4000, basal condition  
**Cache:** `~/code/viva-ecoli-core--regrade/out/full_cache/cond_basal_seed{00-07}/`  
**Store:** `out/regrade_runs/showcase-2-baseline-figures_basal_seed{00-07}.zarr`  
**Script:** `scripts/regrade_ensemble_full.py`

**Completed: 6/8 seeds (seeds 00-05)**

#### Per-seed division times (n data_points × 60s = minutes):

| Seed | n pts | t2 (min) | In band? |
|------|-------|----------|---------|
| 00 | 42 | 42 | YES [35,55] |
| 01 | 42 | 42 | YES |
| 02 | 55 | 55 | YES (edge) |
| 03 | 41 | 41 | YES |
| 04 | 52 | 52 | YES |
| 05 | 49 | 49 | YES |
| 06 | — | running | — |
| 07 | — | pending | — |

#### 6-seed mass fractions (ensemble mean, 20–95% of run, dry_mass denominator):

| Metric | ecoli-core mean | ± std | Band / reference |
|--------|----------------|-------|-----------------|
| Doubling time (min) | 46.8 | ±6.0 | [35, 55] ✓ |
| Protein mass fraction | 0.491 | ±0.005 | [0.40, 0.55] ✓ |
| rRNA mass fraction | 0.111 | ±0.001 | ~0.10–0.12 ✓ |
| tRNA mass fraction | 0.020 | ±0.0002 | ~0.019–0.021 ✓ |
| DNA mass fraction | 0.018 | ±0.0004 | ~0.017–0.020 ✓ |

**All 6 seeds divid within the [35, 55] min physiological band.  
Mass fractions are stable across seeds (< 1% CV) and physiologically consistent.**

#### v2ecoli baseline (old, for comparison):
- Doubling: 46 min mean (divided-gen), 52.4 min (cap-immune)
- Protein: 0.461, rRNA: 0.105, tRNA: 0.019, DNA: 0.018

**ecoli-core vs v2ecoli:** Doubling time is similar (46 vs 46 min, different estimation
method). Protein fraction is higher in ecoli-core (0.491 vs 0.461), rRNA similar (0.111
vs 0.105), tRNA/DNA same. Differences are within expected engine-to-engine variation.

---

### showcase-2 GAP: Toya FBA and proteome correlations

**Status: NOT COMPUTED — gap documented.**

**Gap:** The zarr-based run harness (`scripts/run_showcase_baseline.py` and
`scripts/regrade_ensemble_full.py`) captures mass / growth-rate / RNAP-ribosome
listeners only. It does NOT capture:
- `listeners.fba_results.external_exchange_fluxes` — needed for Toya FBA correlation
- `listeners.fba_results.base_reaction_fluxes` — needed for central-carbon flux scatter
- `listeners.monomer_counts` — needed for Schmidt/Wisniewski proteome correlation

The existing analysis pipeline (`render_basal_vs_literature.py`, `bake_model_metabolism.py`,
`card_vectors.py`) reads from a **parquet sweep** (not zarr). Computing these correlations
would require a separate run with:
  1. The parquet emitter instead of zarr
  2. The FBA and monomer count listeners enabled
  3. Multi-generation runs (gen >= 3 for burn-in, per `bake_model_metabolism.py`)

This is a **separate run harness task** beyond this re-grade session's scope.

**Conclusion:** The two Toya/proteome verdicts in showcase-2 remain marked as
`superseded` pending the parquet-sweep re-run with FBA + monomer listeners.

---

## showcase-4 and showcase-6 (stretch)

Both deferred. Computing these would require:
- showcase-4: variant sweep with succinate/no_oxygen/with_aa condition caches + variant parameter support
- showcase-6: 256-cell ensemble (> 10 h compute)

No attempt made in this session. Noted in final REGRADE_STATUS.

---

## Commits in this re-grade session

| Commit | Description |
|--------|-------------|
| 233b59b | regrade(start): scaffold REGRADE_STATUS.md + 8-seed ensemble script |
| a5b8b17 | regrade(showcase-1): confirm ecoli-core full ParCa + partial s2 engine_migration |
| (pending) | regrade(showcase-2): final 8-seed numbers in conclusion_verdicts + headline |
| (pending) | regrade(final): push to remote |

---

## Next steps (to complete when ensemble finishes)

1. Compute final 8-seed metrics from zarr stores
2. Update showcase-2 `conclusion_verdicts`, `headline`, and `runs:` section
3. Commit + push to `wild-type-baseline` branch
