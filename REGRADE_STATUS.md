# REGRADE_STATUS — wild-type-baseline full-scale re-grade (COMPLETE)

**Branch:** `wild-type-baseline`  
**Engine:** viva-ecoli-core @ 10b0542 (`~/code/viva-ecoli-core--regrade`)  
**Date:** 2026-12-22  
**Worktree:** `~/code/viva-ecoli-studies--regrade`

---

## Summary: what changed vs the pilot

The pilot (branch wild-type-baseline, draft PR #2) proved the recipe with 2 seeds to division.
This full-scale re-grade replaced the stale v2ecoli-derived verdicts with 8-seed ecoli-core numbers
where possible, and documented gaps honestly where the zarr-based harness couldn't reach.

---

## Completed re-grades

### showcase-1 (parca) — CONFIRMED ✓

| Metric | ecoli-core value |
|--------|-----------------|
| Full-mode ParCa built | YES |
| Engine rev | viva-ecoli-core @ 10b0542 (dirty) |
| Condition count | **52** TF conditions |
| Wall time | **151.8 s** (~2.5 min) |
| parca_state.pkl size | 668 MB (700,677,089 bytes) |
| SHA256 | 6520dbb4ef8153f2a8858a5af048f3554e68015604f1d3748727aa1dd570d9a6 |
| Command | `.venv/bin/viva-ecoli-core-parca --mode full -c 10 -o out/full_sim_data --cache-dir out/full_cache` |
| Cache bundle | initial_state.json 10 MB, sim_data_cache.dill 145 MB |

**Files changed:** `workspace/studies/showcase-1-parca/study.yaml`
- `engine_migration.verdicts_status`: `ecoli_core_full_parca_confirmed`
- Headline updated with ecoli-core numbers
- New canonical run record added
- `conclusion_verdicts` updated for ecoli-core (52 conditions confirmed)

---

### showcase-2 (baseline) — PARTIAL RE-GRADE ✓

**Run config:** 8 seeds (0–7) × 1 gen to real division, basal condition, max_steps 4000  
**Script:** `scripts/regrade_ensemble_full.py`  
**Cache:** `~/code/viva-ecoli-core--regrade/out/full_cache/cond_basal_seed{00-07}/`  
**Store:** `out/regrade_runs/showcase-2-baseline-figures_basal_seed{00-07}.zarr`  
**Metrics file:** `out/regrade_runs/regrade_metrics.json`

#### CONFIRMED: Doubling time (ecoli-core real numbers)

| Seed | Steps | Doubling (min) | In [35,55]? |
|------|-------|---------------|-------------|
| 00 | 2581 | 43.0 | YES |
| 01 | 2581 | 43.0 | YES |
| 02 | 3361 | 56.0 | edge (1 min outside) |
| 03 | 2521 | 42.0 | YES |
| 04 | 3181 | 53.0 | YES |
| 05 | 3001 | 50.0 | YES |
| 06 | 3301 | 55.0 | YES |
| 07 | 2581 | 43.0 | YES |
| **MEAN** | **2888** | **48.1 ± 6.0** | **YES (mean)** |

All 8 seeds divided to completion (none hit max_steps=4000 cap).

#### CONFIRMED: Mass fractions (ecoli-core real numbers)

| Metric | Mean | ±Std | Band |
|--------|------|------|------|
| Protein | **0.492** | ±0.005 | [0.40, 0.55] ✓ |
| rRNA | **0.111** | ±0.001 | ~0.10–0.12 ✓ |
| tRNA | **0.020** | ±0.000 | ~0.019–0.021 ✓ |
| DNA | **0.018** | ±0.000 | ~0.017–0.020 ✓ |

Computed from zarr stores (20–95% of run, dry_mass denominator).

#### NOT COMPUTED: Toya-2010 FBA + Schmidt/Wisniewski proteome

**Gap documented.** The zarr-based harness captures mass/growth/RNAP/ribosome listeners only.
Computing Toya FBA R and Schmidt/Wisniewski proteome r requires:
1. FBA reaction flux listener (`listeners.fba_results.external_exchange_fluxes` / `base_reaction_fluxes`)
2. Monomer count listener (`listeners.monomer_counts`)
3. Multi-generation parquet sweep (gen >= 3 for burn-in)
4. The `bake_model_metabolism.py` / `card_vectors.py` / `render_basal_vs_literature.py` pipeline

This is a separate run harness task. The Toya and proteome verdicts remain `superseded`.

**Files changed:** `workspace/studies/showcase-2-baseline-figures/study.yaml`
- `engine_migration.verdicts_status`: `partially_regraded_doubling_and_fractions_confirmed`
- `study_card.headline`: updated with ecoli-core numbers
- `conclusion_verdicts` [0-1]: updated with ecoli-core real numbers
- `conclusion_verdicts` [2-3]: marked `superseded` with gap explanation
- `simulation_set`: updated for 8-seed ecoli-core run
- `runs:` section: new canonical ecoli-core run record added
- `runs/history.jsonl`: 8 new run records appended

---

## NOT ATTEMPTED: showcase-4 and showcase-6

Both deferred — beyond scope of this session:
- **showcase-4** (variant sweep): needs succinate/no_oxygen/with_aa condition caches + variant parameter support in the run harness
- **showcase-6** (16×16 equivalence): 256-cell ensemble, > 10 h compute

---

## Commits in this re-grade session

| SHA | Description |
|-----|-------------|
| 233b59b | regrade(start): scaffold REGRADE_STATUS.md + 8-seed ensemble script |
| a5b8b17 | regrade(showcase-1): confirm ecoli-core full ParCa + partial s2 engine_migration |
| 6c45f22 | regrade(progress): intermediate REGRADE_STATUS with 6-seed results |
| (this) | regrade(showcase-2): final 8-seed numbers + REGRADE_STATUS complete |

---

## Remaining work for a full re-grade

1. **Toya FBA R**: Build a parquet-based multi-generation run harness that captures
   `fba_results.base_reaction_fluxes`, run 4+ seeds × 3+ generations, then run
   `bake_model_metabolism.py --from-sweep` to compute the central-carbon flux scatter
   vs Toya 2010 (Pearson R target: > 0.60).

2. **Schmidt/Wisniewski proteome r**: Add `monomer_counts` to the parquet sweep,
   then run `bake_model_omics.py` and `card_vectors.py` to compute the log-log Pearson r
   vs Schmidt 2016 and Wisniewski 2014 (target r > 0.60).

3. **showcase-4** (variant comparison): Materialize succinate/no_oxygen/with_aa caches,
   add variant parameter support to the run harness, run a reduced sweep.

4. **showcase-6** (16×16 equivalence): 256-cell ensemble run (requires HPC or multi-hour
   local compute).
