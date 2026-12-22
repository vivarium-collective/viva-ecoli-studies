# REGRADE_STATUS — wild-type-baseline full-scale re-grade

**Branch:** `wild-type-baseline`  
**Engine:** viva-ecoli-core @ 10b0542 (`~/code/viva-ecoli-core--regrade`)  
**Started:** 2026-12-22  
**Worktree:** `~/code/viva-ecoli-studies--regrade`

---

## Plan

| Task | Studies | Status |
|------|---------|--------|
| showcase-2 doubling + mass fractions (8-seed ensemble) | showcase-2-baseline-figures | IN PROGRESS |
| showcase-2 Toya-2010 FBA + Schmidt/Wisniewski proteome | showcase-2-baseline-figures | PENDING |
| showcase-1 parca full-mode verdict update | showcase-1-parca | PENDING |
| showcase-4 variant sweep (stretch) | showcase-4-variant-comparison | PENDING |
| showcase-6 16×16 equivalence (stretch) | showcase-6-equivalence-large | PENDING |

---

## Computation log

### showcase-2: 8-seed basal ensemble

**Goal:** Replace the stale v2ecoli-derived doubling/mass-fraction verdicts with real
viva-ecoli-core numbers. Run 8 independent seeds (0–7) to real division (max-steps 4000)
from the full ParCa cache at `~/code/viva-ecoli-core--regrade/out/full_sim_data/parca_state.pkl`.

**Cache source:** `~/code/viva-ecoli-core--regrade/out/full_cache/`
  - `cond_basal_seed00/` — pre-existing from pilot
  - `cond_basal_seed01..07/` — to be built by `scripts/build_regrade_caches.py`

**Run harness:** Extended SHOWCASE_PATHS to include `rRna_mass`, `tRna_mass`, `dna_mass`
(needed for mass-fraction breakdown). Script: `scripts/run_regrade_ensemble.py`.

**Status:** Building caches and running simulations...

---

## Results (to be filled in)

### showcase-2: ecoli-core numbers

| Metric | ecoli-core value | Band / reference | Status |
|--------|-----------------|-----------------|--------|
| Mean doubling time (min) | TBD | [35, 55] min | PENDING |
| Protein mass fraction | TBD | ~0.55 ± 0.05 | PENDING |
| rRNA mass fraction | TBD | ~0.21 ± 0.03 | PENDING |
| tRNA mass fraction | TBD | ~0.03 ± 0.01 | PENDING |
| DNA mass fraction | TBD | ~0.03 ± 0.01 | PENDING |
| Toya-2010 FBA flux R | TBD | > 0.60 | PENDING |
| Schmidt-2016 proteome r | TBD | > 0.60 | PENDING |
| Wisniewski-2014 proteome r | TBD | > 0.60 | PENDING |

### showcase-1: ecoli-core parca build

| Metric | ecoli-core value | Status |
|--------|-----------------|--------|
| Full-mode ParCa built | YES (parca_state.pkl 668 MB) | CONFIRMED |
| Engine rev | 10b0542 | CONFIRMED |
| Condition count | TBD (need to check pkl) | PENDING |
| Wall time | TBD | PENDING |

---

## Blockers / Gaps

- Toya-2010 FBA and Schmidt/Wisniewski proteome correlations require a supported
  extraction path from zarr run data. Investigating `library/vs_literature.py` to
  determine if there is a native path or if the gap must be noted.
- showcase-4 and showcase-6 are deferred until showcase-2 numbers are confirmed.

---

## Commits in this re-grade session

| Commit | Description |
|--------|-------------|
| (this) | Initial REGRADE_STATUS.md — plan and progress scaffold |
