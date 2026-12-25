# Streamlined whole-cell model comparison — Implementation Plan

> **For agentic workers:** REQUIRED SUB-SKILL: Use superpowers:subagent-driven-development to implement this plan task-by-task. Steps use checkbox (`- [ ]`) syntax for tracking.

**Goal:** Replace the 12-study media/metabolism parity matrix with a ~10-study behavioral test battery where every study and figure shows all three models (vEcoli, v2ecoli, viva_ecoli_core) side by side, graded against vEcoli, and extending to a new model is a one-line edit.

**Architecture:** Keep the existing per-(condition, model) run layer and the `scripts/_compare/` render pipeline. Lift the model list to the investigation level so every run carries all candidates. Reframe studies as *phenotypes*: most read a single condition (basal) and grade different observable axes from existing runs; `nutrient-response` rolls up the five media. Each study renders one vEcoli-referenced comparison card + one overlaid 3-model figure, with an explicit "awaiting run" marker wherever a model has no data (never a silent 2-model view). Reuse existing run stores; do not re-run what we already have.

**Tech Stack:** Python 3.12, PyYAML, the `scripts/_compare/` harness (study_spec, runner, comparison_report_card, report_card_section, charts, materialize, theme), pytest (`tests/compare/`), zarr run stores.

**Spec:** `docs/superpowers/specs/2026-12-18-streamlined-model-comparison-design.md`

## Global Constraints

- **No AI attribution** in any commit or PR (no `Co-Authored-By`, no generated-with footer).
- **Worktree discipline**: all work in `~/code/viva-ecoli-studies--3way-compare` on branch `3way-compare`; before each commit/push verify branch+HEAD and that `git log origin/main..HEAD` shows only our commits. Squash-merge; never auto-merge.
- **No fabricated data**: a model with no run data for a cell renders an explicit "awaiting run" marker and grades `ungraded`. A plausible-looking fake third column is a failure, not a convenience.
- **Reuse existing runs**: basal is 3-model; the five media and the five metabolism_redux runs exist (2-model). Do not re-run them. viva_ecoli_core is basal-only until a later compute pass.
- **Model identity by role/id, not hardcoded names**: writer-arms-before-viva ordering and `_engine_pkg` routing must keep keying off `role`/`composite`, so a 4th model needs no code change.
- **vEcoli-referenced grade, symmetric display**: every figure/card shows all three models as peers; the pass/drift/mismatch margin for each non-reference model is computed against vEcoli with the existing ttest bands (within 5% / drift 5–10% / mismatch >10% & p<0.05).
- **Tests run from the worktree** with `PYTHONPATH=$PWD` so worktree scripts win over the editable install; verify `python -c "import scripts._compare.study_spec as m; print(m.__file__)"` resolves inside the worktree.

## Review Focus

- **Silent 2-model fallback**: a condition/study where one model lacks a store must still render that model's column/series as "awaiting run", not drop it. (Covered by Task 2 + Task 9 tests.)
- **Fabricated verdict on a scaffolded study**: studies 7–10 have no readable observables; their render must carry the unblock note and no numeric verdict. (Task 6.)
- **Data loss on migration**: deleting the 12 old study dirs must not orphan the run stores the phenotype studies read. (Task 8 — delete only after absorption; test that render still resolves data.)
- **`0` / falsy declarations**: model/axis/condition lists must use presence (`is not None`), not truthiness, consistent with the existing `_first_declared` discipline. (Task 1/4.)
- **Grade reference correctness**: each non-reference model is graded against vEcoli's values, not against the other candidate. (Task 2.)

---

### Task 1: Lift the model list to the investigation level

**Files:**
- Modify: `workspace/investigations/whole-cell-model-comparison/investigation.yaml` (move the per-config `basal.candidates:` block up to `comparison.candidates:`)
- Verify (no change expected): `scripts/_compare/study_spec.py` (`_context` already parses `comparison.candidates` into `ctx["candidates"]`; `specs_from_configs` already falls back to it)
- Test: `tests/compare/test_investigation_models.py`

**Interfaces:**
- Consumes: `load_investigation(name) -> (ctx, [StudySpec])`, `StudySpec.candidate_ids`.
- Produces: every config's `StudySpec.candidate_ids == ["v2ecoli", "viva_ecoli_core"]`.

- [ ] **Step 1: Write the failing test**

```python
# tests/compare/test_investigation_models.py
from scripts._compare.study_spec import load_investigation

def test_every_config_carries_all_models():
    _ctx, specs = load_investigation("whole-cell-model-comparison")
    assert specs, "no specs loaded"
    for s in specs:
        assert s.candidate_ids == ["v2ecoli", "viva_ecoli_core"], \
            f"{s.name} has {s.candidate_ids}"
```

- [ ] **Step 2: Run it, confirm it fails** — `PYTHONPATH=$PWD .venv/bin/pytest tests/compare/test_investigation_models.py -v` → FAIL (only `basal` carries both today).
- [ ] **Step 3: Move the `candidates:` block** out of the `basal` config entry up to the top of `comparison:` (sibling of `candidate:`/`v2_cache`). Remove the now-redundant per-config block and its explanatory comment. Keep `candidate: v2ecoli` removed in favor of the explicit list.
- [ ] **Step 4: Run the test** → PASS.
- [ ] **Step 5: Run the existing suite** — `PYTHONPATH=$PWD .venv/bin/pytest tests/compare/ -q` → no regressions.
- [ ] **Step 6: Commit** — `feat(compare): lift the model list to the investigation level`.

---

### Task 2: Fixed model order/colors + "awaiting run" column rendering

**Files:**
- Modify: `scripts/_compare/theme.py` (add `MODEL_ORDER` and `MODEL_COLORS` — a single source for vEcoli / v2ecoli / viva_ecoli_core order and color)
- Modify: `scripts/comparison_report_card.py` and/or `scripts/_compare/report_card_section.py` (render a column for **every** investigation model; when a model has no store for a condition, render an "awaiting run" chip and grade `ungraded`)
- Test: `tests/compare/test_awaiting_run_column.py`

**Interfaces:**
- Consumes: the investigation model list (reference + candidate ids), the per-(condition, model) stat dicts the renderer already builds.
- Produces: a render that always emits all model columns in `MODEL_ORDER`; a missing model → an `awaiting_run` marker, never an omitted column. Non-reference models graded vs the vEcoli reference values.

- [ ] **Step 1: Write the failing test** — construct a card input where `viva_ecoli_core` has no values for a condition and assert the rendered HTML/verdict contains an `awaiting run` marker for that cell and the model column is present in `MODEL_ORDER`; assert v2ecoli is graded against vEcoli ref values.

```python
# sketch — adapt to the real render entrypoint the implementer identifies
def test_missing_model_renders_awaiting_run_not_omitted():
    html, verdict = render_three_column_card(ref_vals, {"v2ecoli": vals, "viva_ecoli_core": []})
    assert "viva_ecoli_core" in html          # column present
    assert "awaiting run" in html.lower()     # explicit marker
    assert verdict["viva_ecoli_core"]["status"] == "ungraded"
    assert verdict["v2ecoli"]["criterion"]["ref_values"] == ref_vals  # graded vs vEcoli
```

- [ ] **Step 2: Run it, confirm it fails.**
- [ ] **Step 3: Add `MODEL_ORDER`/`MODEL_COLORS` to `theme.py`**; route the card/column render through them so columns are always the full model set in fixed order with fixed colors.
- [ ] **Step 4: Implement the `awaiting run` marker** for a model with no store/empty values; ensure its axis grade is `ungraded` (reuse the existing n=0 → ungraded path).
- [ ] **Step 5: Run the test** → PASS; **run the suite** → no regressions.
- [ ] **Step 6: Commit** — `feat(compare): always render every model column with an awaiting-run marker`.

---

### Task 3: One overlaid 3-model figure per study

**Files:**
- Modify: `scripts/_compare/charts.py` (and `plotly_helpers.py` / `viz_cards.py` as needed) — a single per-study figure with one series per investigation model, using `MODEL_COLORS`/`MODEL_ORDER`
- Test: `tests/compare/test_study_figure_models.py`

**Interfaces:**
- Consumes: `MODEL_ORDER`/`MODEL_COLORS` (Task 2), per-model series data.
- Produces: `build_study_figure(series_by_model, *, kind) -> figure spec` with exactly one series per investigation model (a model lacking data still appears in the legend, labeled "awaiting run", with no plotted points).

- [ ] **Step 1: Write the failing test** — `build_study_figure` with 3 models (one empty) yields a figure whose series/legend lists all three in `MODEL_ORDER`, the empty one flagged awaiting-run.
- [ ] **Step 2: Run it, confirm it fails.**
- [ ] **Step 3: Implement** the shared per-study figure builder; wire it so each study materializes exactly one overlaid figure (replace per-study duplication of multiple chart types).
- [ ] **Step 4: Run the test** → PASS; **suite** → green.
- [ ] **Step 5: Commit** — `feat(compare): one overlaid 3-model figure per study`.

---

### Task 4: Phenotype study schema + the single-condition phenotype studies

**Files:**
- Modify: `scripts/_compare/study_spec.py` — read optional `comparison.phenotype` (slug), `comparison.axes` (list of observable keys to grade), `comparison.status` (`ready|partial|scaffolded`) into `StudySpec` (presence-based, mirroring existing readers)
- Create: `workspace/studies/initial-state-fidelity/study.yaml`, `growth-and-doubling/`, `biomass-composition/`, `metabolism-and-energy/`, `statistical-robustness/` (each `condition: basal`, except metabolism uses the MetabolismRedux arm; each declares its `axes`)
- Test: `tests/compare/test_phenotype_spec.py`

**Interfaces:**
- Consumes: `load_study(slug)`, investigation `ctx["candidates"]`.
- Produces: `StudySpec` carrying `phenotype`, `axes`, `status`; `candidate_ids == ["v2ecoli","viva_ecoli_core"]` for each.

- [ ] **Step 1: Write the failing test** — load each new study; assert `status` parses, `axes` is non-empty for ready/partial studies, all carry both candidates, and `condition` resolves.
- [ ] **Step 2: Run it, confirm it fails** (dirs/fields absent).
- [ ] **Step 3: Add the `phenotype`/`axes`/`status` fields** to `StudySpec` + both parse routes (`_spec_from_study`, `specs_from_configs`), presence-based.
- [ ] **Step 4: Author the five study.yamls** — behavior-centric `title` + `question`, correct `condition`, `axes` (masses/growth for most; RNA:protein ratio for composition; exchange fluxes + MetabolismRedux arm for metabolism), `status` (`ready`/`partial` per the design table).
- [ ] **Step 5: Run the test** → PASS; **suite** → green.
- [ ] **Step 6: Commit** — `feat(compare): phenotype study schema + single-condition behavioral studies`.

---

### Task 5: `nutrient-response` cross-condition rollup

**Files:**
- Create: `workspace/studies/nutrient-response/study.yaml` (`condition: basal` as its nominal spec condition; `comparison.spans: [basal, with_aa, acetate, succinate, no_oxygen]` names the media it rolls up; declares the growth/mass axes)
- Modify: `scripts/_compare/study_spec.py` (read `comparison.spans` into `StudySpec.spans`, presence-based)
- Modify: `scripts/comparison_report_card.py` (a rollup render that reads the five conditions' **existing `out/` run stores by condition** into one card + one grouped figure: media on x, one series/bar per model)
- Test: `tests/compare/test_nutrient_response_rollup.py`

**Interfaces:**
- Consumes: the five media run stores already on disk (read by condition name, NOT via `specs_from_configs`), `MODEL_ORDER`, `StudySpec.spans`.
- Produces: one card whose rows are media × axis and columns are models (vEcoli-referenced), plus one grouped figure with a model series per medium; media with no data for a model show awaiting-run.

- [ ] **Step 1: Write the failing test** — load `nutrient-response`; assert `spec.spans` is the five media. Then the rollup over them yields a figure with 5 media groups × 3 model series and a card covering all five; viva non-basal media = awaiting-run.
- [ ] **Step 2: Run it, confirm it fails.**
- [ ] **Step 3: Add `spans` to `StudySpec`** (both parse routes); implement the rollup reader (resolve each medium's store from `out/` by condition) + render; author the study.yaml.
- [ ] **Step 4: Run the test** → PASS; **suite** → green.
- [ ] **Step 5: Commit** — `feat(compare): nutrient-response cross-media rollup across all models`.

---

### Task 6: Scaffolded phenotype studies (honest placeholders)

**Files:**
- Create: `workspace/studies/cell-cycle-and-division/study.yaml`, `gene-expression-proteome/`, `dna-replication/`, `stress-nutrient-shift/` (each `status: scaffolded` + a one-line `unblocked_by:` note naming the missing observable/protocol)
- Modify: the render (comparison_report_card.py / materialize) to emit a placeholder card for `status: scaffolded` — the question, the three model columns all "awaiting observable", the unblock note, and **no** numeric verdict
- Test: `tests/compare/test_scaffolded_studies.py`

**Interfaces:**
- Consumes: `StudySpec.status == "scaffolded"`, `unblocked_by`.
- Produces: a placeholder render containing the unblock note and zero fabricated numbers; verdict marked not-applicable/ungraded.

- [ ] **Step 1: Write the failing test** — render each scaffolded study; assert the HTML contains the `unblocked_by` text, lists all three models as "awaiting observable", and contains no numeric grade/percentage; verdict status is `scaffolded`/`ungraded`.
- [ ] **Step 2: Run it, confirm it fails.**
- [ ] **Step 3: Implement** the scaffolded render branch; author the four study.yamls.
- [ ] **Step 4: Run the test** → PASS; **suite** → green.
- [ ] **Step 5: Commit** — `feat(compare): scaffold four behavioral studies with honest placeholders`.

---

### Task 7: Rewrite investigation.yaml around phenotypes

**Files:**
- Modify: `workspace/investigations/whole-cell-model-comparison/investigation.yaml` (new `title`; `members:` = the 10 phenotype slugs; **remove `comparison.configs`** so `load_investigation` uses the members route — with `configs` present it short-circuits to `specs_from_configs` and ignores members; keep `comparison.candidates` from Task 1 and `reference`/caches; rewrite `executive`/`scientific_argument`/`how_to_read` around phenotypes and the three-model comparison)
- Preserve: the media/metabolism_redux run recipes (bare condition names + the `workspace/investigations/.../configs/metabolism_redux_*.json` paths already on disk) are documented in the design doc for the future viva compute pass — they are no longer live investigation `configs`, and the rollup reads existing `out/` stores, so removing them does not lose data.
- Test: `tests/compare/test_investigation_members.py`

**Interfaces:**
- Consumes: `load_investigation`.
- Produces: `load_investigation("whole-cell-model-comparison", skip_invalid=True)` returns specs for the 10 phenotype members (NOT the media configs); `ctx["members"]` == the 10 phenotype slugs.

- [ ] **Step 1: Write the failing test** — assert `ctx["members"]` equals the 10 phenotype slugs, each study dir exists, and the returned specs' names are the 10 phenotype slugs (proving the members route, not `specs_from_configs`, is taken).
- [ ] **Step 2: Run it, confirm it fails.**
- [ ] **Step 3: Rewrite investigation.yaml** — title e.g. "Behavioral comparison across E. coli whole-cell models"; `members:` = 10 phenotype slugs; **delete `comparison.configs`**; keep `comparison.candidates`/`reference`/caches; executive/argument rewritten (three models, phenotype framing, honest readiness).
- [ ] **Step 4: Run the test** → PASS; **suite** → green.
- [ ] **Step 5: Commit** — `feat(compare): reframe investigation around behavioral phenotypes`.

---

### Task 8: Migrate — delete the old permutation study dirs after absorption

**Files:**
- Delete: `workspace/studies/{basal,with_aa,acetate,succinate,no_oxygen,metabolism_redux_basal,metabolism_redux_with_aa,metabolism_redux_acetate,metabolism_redux_succinate,metabolism_redux_no_oxygen,parca,statistical}/`
- Verify: the phenotype studies + rollup still resolve their data from the run stores under `out/`
- Test: `tests/compare/test_no_legacy_study_dirs.py`

**Interfaces:**
- Consumes: filesystem + `load_investigation` render path.
- Produces: none of the 12 legacy dirs remain; `load_investigation(..., skip_invalid=True)` + a render of the phenotype studies still find their data.

- [ ] **Step 1: Write the failing test** — assert none of the 12 legacy study dirs exist, and that a dry render of the investigation resolves data for the ready/partial phenotype studies (no FileNotFound on the run stores).
- [ ] **Step 2: Run it, confirm it fails.**
- [ ] **Step 3: Confirm absorption first** — each legacy study's meaningful data/figure is reachable from a phenotype study (initial-state←parca, statistical-robustness←statistical, nutrient-response←5 media, metabolism-and-energy←metabolism_redux_basal). Then `git rm -r` the 12 dirs.
- [ ] **Step 4: Run the test** → PASS; **suite** → green.
- [ ] **Step 5: Commit** — `refactor(compare): remove legacy per-condition study dirs after absorption`.

---

### Task 9: Full render + verification

**Files:**
- No new code; a verification pass. Optionally a small script in the scratchpad.
- Test: `tests/compare/test_full_render_all_models.py` (render-only, over existing stores)

**Interfaces:**
- Consumes: `run_investigation(render_only=True)` (or the render entrypoint) over the restructured investigation.
- Produces: `out/report/standardized_comparison_report.html` + per-study materialized cards/figures where every rendered study and figure shows all three model columns/series (basal fully graded; media viva = awaiting-run; scaffolded = placeholder).

- [ ] **Step 1: Write the test** — run the render over the investigation; parse each materialized study card and assert all three models appear as columns and the single figure has three series (awaiting-run allowed); assert scaffolded studies carry the unblock note and no numbers.
- [ ] **Step 2: Run it** → iterate render fixes until PASS.
- [ ] **Step 3: Regenerate** the combined report; open it to eyeball the three-column phenotype views.
- [ ] **Step 4: Run the full suite** → green.
- [ ] **Step 5: Commit** — `test(compare): verify every study and figure shows all three models`.

---

## Notes for the executor

- Tasks 1→2→3 are foundational (model list, columns, figure); 4/5/6 author studies on top; 7/8 migrate; 9 verifies. Run them in order.
- Do **not** re-run engines; every task above is structure/render over existing stores (`out/cache_full`, `out/cache_vivacore`, `out/compare_harness/vecoli_parca`, and the per-condition run stores). The viva third column fills later via a `viva_ecoli_core` compute pass on the mini — no structural change then.
- When the render entrypoint's exact function names differ from the sketches, the implementer reads the module and keeps the **test contract** (all models present, awaiting-run marker, vEcoli-referenced grade, no fabricated numbers); the test is the authority, not the sketch.
