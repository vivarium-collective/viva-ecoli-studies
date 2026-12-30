# #907 composition divergence from vEcoli is condition-dependent

**Status:** recorded, reproducible. **Engine:** `viva-ecoli-core 71d05e0` (v0.1.0).
**Studies commit:** `da814ad`. **User:** `eagmon`. **Env:** `ff8cf693ad48` (python 3.12.12).
**Runner:** `scripts/run_condition_equivalence.py` (each arm recorded to `runs/history.jsonl`).

## What this measures

ecoli-core (and current v2ecoli) carry PR #907 — the RNA-degradation fix that restores
live NMP recycling by requesting the exoRNase enzymes. Upstream **vEcoli does not have
#907**: it leaves the exoRNases un-requested, so RNA-degradation fragments
(`polymerized_*TP`) accumulate unboundedly in the smallMolecule pool instead of being
recycled. That hoard inflates the dry-mass denominator, lowering vEcoli's protein and RNA
mass fractions relative to ecoli-core.

To isolate the #907 effect per nutrient condition, each condition was run twice on
ecoli-core from the same ParCa cache:

- **907_on** — normal ecoli-core (#907 recycling live).
- **907_off** — the #907 exoRNase request is dropped at runtime, reproducing the
  pre-#907 / **vEcoli hoarding regime** (proven bit-identical to stale pre-#907 v2ecoli in
  the migration investigation).

The 907_on vs 907_off shift is the composition divergence between ecoli-core and the
vEcoli regime, attributable solely to #907.

## Result (seed 0, 3 generations, cells at gen ≥ 2)

| condition | protein/DW (on / off) | Δprotein | Δrna | Δdna | doubling |
|---|---|---|---|---|---|
| basal (glucose minimal) | 0.4988 / 0.4465 | +11.7% | +9.6% | -5.7% | 2700s |
| with_aa (rich, +amino acids) | 0.3803 / 0.3566 | +6.6% | +2.5% | +2.9% | 1200s |
| acetate | 0.5810 / 0.5164 | +12.5% | +10.2% | +1.6% | 3900s |
| succinate | 0.5909 / 0.5320 | +11.1% | +4.4% | -0.7% | 3700s |
| no_oxygen (anaerobic) | — | — | — | — | *no gen≥2 cells in budget* |

## Reading

- **The divergence is real and consistently positive** on protein and RNA mass fraction
  (+6.6% to +12.5% protein across the aerobic/fermentative conditions) — ecoli-core recycles,
  the vEcoli regime hoards.
- **It is condition-dependent, not a constant.** It is smallest in rich medium
  (**with_aa +6.6%**) and larger on minimal glucose / poor carbon
  (basal +11.7%, acetate +12.5%, succinate +11.1%). Mechanistically coherent: when amino
  acids are supplied the cell leans less on RNA-degradation NMP recycling, so clearing the
  fragment hoard perturbs composition less.
- **no_oxygen** produced no gen≥2 cells within the step budget (anaerobic growth is slow),
  so there is no settled-cell composition to compare — recorded honestly as null, not
  fabricated.

## Bearing on the showcase-6 vEcoli-equivalence verdict

This explains the Composition group's MISMATCH against the vEcoli reference. It is an
**explained, mechanistic divergence** (ecoli-core is the more correct of the two; vEcoli
still carries the recycling bug), in the same category as the #143 O₂/CO₂ exchange
divergence — not a regression in the migration. Physiology (doubling time, cell mass)
remains equivalent.

Evidence: `907-evidence/condition_equiv_summary.json`; per-run provenance in
`runs/history.jsonl` (filter `params.arm` starting `907`, `git_sha == da814ad`).
