# Streamlined whole-cell model comparison — design

**Date:** 2026-12-18
**Investigation:** `whole-cell-model-comparison` (dir name kept; title changes)
**Status:** design, awaiting approval

## Intent / why

Today the investigation is a **parity matrix**: 12 studies that are 5 media ×
{default, MetabolismRedux} + `parca` + `statistical`, every one asking the same
question — *"Does v2ecoli reproduce vEcoli on `<medium>`?"* The names are media,
the framing is asymmetric (one candidate graded against one reference), figures
are uneven and redundant (card *types* repeated per study), and only `basal`
carries the third model (`viva_ecoli_core`).

We want a **behavioral test battery across E. coli whole-cell models**: a small,
comprehensive set of studies each named for a *phenotype*, each showing **all
three models side by side**, each making it obvious **where the models agree and
where they diverge**, and each trivial to extend with a new model or a new run.

## Goals

- **Behavior-centric studies**, named for phenotypes, not media. Medium becomes a
  dimension *inside* a study (e.g. an x-axis / facet), not a separate study.
- **All three models in every study and every figure**, by construction — the
  render iterates the model list; a model with no data for a cell shows an
  explicit "awaiting run" marker, never a silently 2-model figure.
- **Symmetric display, vEcoli-referenced grade**: all three models shown as peers
  in every figure and the comparison card; the pass/drift/mismatch *margin* is
  computed against vEcoli as the established standard.
- **Easy to add a model or a run**: one investigation-level `models:` list (not
  per-config candidate blocks); adding a fourth model is a one-line edit that
  every study and figure picks up.
- **Legible similarity/difference**: each study ends in one comparison card that
  states, per phenotype axis, agree / drift / diverge for each model vs vEcoli,
  plus one overlaid figure with all models as series.
- **Simple but comprehensive**: ~10 phenotype studies replacing 12 permutation
  studies; redundant card types collapsed to one card + one figure per study.

## Non-goals

- Not re-running or re-deriving vEcoli/v2ecoli data we already have across media.
- Not building new simulator observables/listeners in the engine repos here. Where
  a phenotype needs an observable the harness can't yet read, the study is
  **scaffolded** (structure + honest placeholder), not faked.
- Not changing the cross-venv matched-state mechanism, the engine-package routing,
  or the parity gate — those are proven and carry forward.
- Not merging PR #1 or restructuring other investigations (colonies, pdmp, perf,
  structural, showcase) — out of scope.

## Anti-goals (failure even if it "works")

- A figure or card that silently shows only two models when the third has data.
- A fabricated third column (made-up numbers to fill the "all three" requirement).
  "Awaiting run" is the honest state; a plausible-looking fake is a failure.
- A study named for a phenotype that actually just re-runs a single medium.

## Constraints

- **No AI attribution, ever** — no `Co-Authored-By`, no generated-with footer, in
  any commit or PR. (Overrides the session reminder.)
- **Worktree discipline** — all work in `~/code/viva-ecoli-studies--3way-compare`;
  verify branch/HEAD before each commit; `git log origin/main..HEAD` shows only
  our commits. Squash-merge; never auto-merge; user approves each merge.
- **viva conventions** — study/investigation YAML changes go through the canonical
  mechanisms (viva skills / the compare harness), not ad-hoc hand-edits that skip
  canonicalization and provenance, wherever a skill covers the change.
- **Compute gap** — `viva_ecoli_core` has run data for **basal only**. The mini
  (the full-fidelity compute host) is offline. So the third column is fully
  populated for basal now and marked "awaiting run" elsewhere until a
  `viva_ecoli_core` compute pass lands.
- **Observable gap** — the comparison reader grades `cell_mass`, `growth_rate`,
  and (extended) `dry_mass`, `protein_mass`, `rna_mass`. Proteome, replication,
  and ppGpp/stress observables are not read today. Studies that need them are
  scaffolded.
- **Engine isolation** — `viva_ecoli_core` cannot co-install with vEcoli; its arm
  runs in its own venv and reads the exported matched-state anchor. Unchanged.

## Approaches considered

1. **Behavioral reframe (chosen).** Collapse the media/metabolism matrix into
   phenotype studies; medium and the FBA-vs-MetabolismRedux swap become internal
   dimensions/arms. Symmetric 3-column display, vEcoli-referenced grade. One card
   + one overlaid figure per study. Investigation-level `models:` list.
   *Trade-off:* the most restructuring up front; needs a naming/merge migration.
   *Why chosen:* directly delivers every stated goal — phenotype names, all three
   models everywhere, easy extension, legible divergence.

2. **Lighter touch.** Keep per-condition studies, just add the third column and
   dedupe card types. *Rejected:* leaves the names as media, keeps the asymmetric
   matrix, doesn't deliver the behavioral framing the user asked for.

3. **Fully symmetric all-vs-all.** No reference; report pairwise agreement among
   all three per axis. *Rejected (for now):* 3× the margins per axis, no single
   verdict, harder to read — contrary to "simple." vEcoli-referenced grade with
   symmetric *display* gives the divergence view without the blow-up.

## The behavioral battery (10 studies)

Each study: a **phenotype question**, the **media/arms it sweeps internally**, the
**observables** it grades, a **3-column comparison card** (vEcoli-referenced
margin), and **one overlaid figure** (all models as series). Feasibility today:

| # | Study (slug) | Phenotype question | Observables | Status now |
|---|---|---|---|---|
| 1 | `initial-state-fidelity` | Do all models start from the same ParCa t=0 state? | `mass.*` init (ParCa) | **Ready** (3-model for basal; v2/vE across media) |
| 2 | `growth-and-doubling` | Do models grow and double alike over the cycle? | `cell_mass`, `growth_rate`, doubling (from cell_mass segmentation) | **Ready** single-gen; doubling needs multi-gen |
| 3 | `nutrient-response` | Does growth/biomass scale across media alike? | `growth_rate`, `cell/dry mass` × 5 media | **Ready** (v2/vE 5 media; viva basal only) |
| 4 | `biomass-composition` | Same protein/RNA/DNA budget and RNA:protein law? | `protein_mass`, `rna_mass`, `dry_mass`, ratio | **Partial** (masses ready; DNA fraction scaffolded) |
| 5 | `metabolism-and-energy` | Same fluxes / energy balance; FBA vs MetabolismRedux? | exchange fluxes; MetabolismRedux as an arm | **Partial** (flux basis exists; energy scaffolded) |
| 6 | `statistical-robustness` | Statistically equivalent across seeds? | multi-seed pooled masses/growth | **Ready** (v2/vE basal; widen as runs land) |
| 7 | `cell-cycle-and-division` | Birth/division mass, cycle duration alike? | division events from `cell_mass` (physical_validity) | **Scaffolded** (needs multi-gen; pbg division bug) |
| 8 | `gene-expression-proteome` | Same mRNA/protein census? | per-gene mRNA/protein counts | **Scaffolded** (reader not implemented) |
| 9 | `dna-replication` | Same replication timing / fork count? | replication observables | **Scaffolded** (reader not implemented) |
| 10 | `stress-nutrient-shift` | Same ppGpp / growth transient on downshift? | ppGpp, growth transient; downshift protocol | **Scaffolded** (observables + protocol missing) |

"Ready" = can be populated with existing data (3-model for basal, 2-model across
media now, third column filling as `viva_ecoli_core` runs land). "Partial" = core
axes ready, some axes scaffolded. "Scaffolded" = study + card + figure skeleton
with honest "awaiting observable/run" placeholders and a one-line note on what
unblocks it.

## Model framing (symmetric display, vEcoli-referenced grade)

- Every figure and card shows **vEcoli, v2ecoli, viva_ecoli_core** as three peer
  series/columns in a fixed order and fixed color per model.
- The **grade** per axis is the existing ttest criterion (within 5% / drift
  5–10% / mismatch >10% & p<0.05) computed for each non-reference model **against
  vEcoli**. So each card row reads, e.g.: `cell_mass — v2ecoli: within · viva: drift`.
- A model with no data for a cell renders an explicit **"awaiting run"** chip, and
  its axis grade is `ungraded`, never omitted.

## Easy to add a model or run

- Lift the per-config `candidates:` into one investigation-level block:
  ```yaml
  models:
    - {id: vecoli,          role: reference, composite: vecoli, cache: out/compare_harness/vecoli_parca}
    - {id: v2ecoli,         composite: v2ecoli,          cache: out/cache_full}
    - {id: viva_ecoli_core, composite: viva_ecoli_core,  cache: out/cache_vivacore, python: env:VIVA_CORE_PYTHON}
  ```
- Each study declares which `models` + which media/arms it sweeps; the runner and
  the card/figure renderers iterate the list. Adding a 4th model = one entry here;
  every study and figure picks it up (showing "awaiting run" until its cache/data
  exists).
- The writer-arms-before-viva-reader ordering and `_engine_pkg` routing are
  preserved by keying off `role`/`id`, not hardcoded names.

## Figures

- Exactly **one overlaid comparison figure per study**, all models as series
  (e.g. nutrient-response = grouped bars of growth rate by medium, 3 bars/medium;
  growth-and-doubling = cell_mass trajectories, 3 lines). Interactive plotly where
  it already exists; static SVG fallback otherwise.
- Drop the redundant per-study duplication of card *types*. The per-axis detail
  lives in the single comparison card; the figure is the at-a-glance view.
- All figures use the shared fixed model order + color map so three models are
  always visually comparable.

## Migration (what happens to the 12 current studies)

- **Delete** the 10 condition/metabolism permutation studies as standalone dirs
  (`basal`, `with_aa`, `acetate`, `succinate`, `no_oxygen`, and the five
  `metabolism_redux_*`) **after** their data/figures are absorbed into the
  phenotype studies. Their run data (zarr/caches) is reused, not re-run.
- **`parca`** → becomes `initial-state-fidelity`.
- **`statistical`** → becomes `statistical-robustness`.
- The five media fold into `nutrient-response` (and feed axes of studies 1–6);
  the five `metabolism_redux_*` fold into `metabolism-and-energy` as the
  MetabolismRedux arm.
- `investigation.yaml`: new `title`, phenotype `members:` list, investigation-level
  `models:`, and `executive`/`scientific_argument` rewritten around phenotypes.

## Data strategy

- **basal**: fully 3-model now across the Ready studies.
- **other media / v2 vs vE**: already have data; shown 2-model with the viva
  column "awaiting run" until the compute pass.
- **scaffolded studies (7–10)**: skeleton + honest placeholders now; a short note
  per study naming the observable/protocol that unblocks it.
- When the mini returns, one `viva_ecoli_core` compute pass across media fills the
  third column everywhere it's currently "awaiting run" — no structural change.

## What's left to the builder

- Exact card/figure component reuse vs. new render helpers in `scripts/_compare/`.
- Exact dotted observable paths for the Partial/Scaffolded axes, and the
  placeholder render for "awaiting run" / "ungraded".
- The runner's iteration over the investigation-level `models:` list and how a
  study selects its media/arms.
- Whether this lands on the current `3way-compare` branch (extends PR #1, still
  draft/unmerged) or a fresh branch after #1 merges — **a decision for Eran**
  (see handoff).
