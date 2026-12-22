"""Run a study or investigation from YAML: engines -> render -> verdict -> materialize.

The study-YAML-only execution layer (replaces the manifest-driven run_comparison).
Per study it runs BOTH engines via run_comparison_ensemble.py — v2ecoli with
matched-initial-state on its ParCa cache, genuine vEcoli via vivarium-process on
the upstream cache — into out/<study.name>, then renders the report (which writes
the per-study report_card_verdict.json) and materializes the study's
report_cards/behavior_tests from its cards.
"""
from __future__ import annotations

import os
import subprocess

from scripts._compare.study_spec import (REPO, is_reference_config,
                                         load_investigation, load_study)
from scripts._compare.materialize import materialize_study

PER_GEN_STEPS = 15000          # per-generation tick budget (non-binding cap)
PY = str(REPO / ".venv/bin/python")


def _run_engines(spec, out: str, mode: str) -> None:
    """Run every arm for one study into out/<name>, then the vEcoli reference.

    ARMS & ORDERING (the cross-venv matched-state contract):
      * Each CANDIDATE (spec.candidates) runs through run_comparison_ensemble with
        its own --composite, --cache-dir, --store-prefix (= candidate id → the
        per-candidate `{id}_seed{NN}.zarr`), and, when it has one, its own --python
        (the viva_ecoli_core arm runs in a venv that must NOT import vEcoli).
      * The matched t=0 anchor is genuine vEcoli's state. The v2ecoli arm builds it
        in-process and WRITES it to {out}/<name>/match_state/{cond}_seed{NN}.npz;
        the viva_ecoli_core arm READS that file (--require-match-state-file) since
        it cannot build vEcoli. We therefore order WRITER arms (anything that is
        not viva_ecoli_core) BEFORE reader arms, so the anchor exists when the
        reader runs. Both arms overlay the IDENTICAL vEcoli state → apples-to-apples.
      * v2ecoli/viva_ecoli_core interpret --max-steps as a TOTAL across gens;
        vEcoli interprets it PER-generation.
    """
    # Store dir keyed by CONDITION (not study name) to match the render's
    # _study_store_dir, which reads out/<condition>/{model}_seed<NN>.zarr. For the
    # phenotype studies (name != condition, e.g. initial-state-fidelity on basal)
    # the old `out/<spec.name>` wrote stores the render never looked for, leaving
    # every card "ungraded / no paired trajectory".
    out_c = f"{out}/{spec.condition or spec.name}"
    ref_sd = f"{spec.ve_cache}/simData.cPickle"
    match_state_dir = f"{out_c}/match_state"
    per_gen = spec.max_steps_per_gen        # study-overridable (default 15000)
    v2_cap = str(spec.gens * per_gen)
    # config is the unit: a path drives a process swap on BOTH engines; a bare
    # condition name is a plain baseline comparison (no swap flag).
    is_path = is_reference_config(spec.config)
    swap_flags = ["--from-vecoli-config", spec.config] if is_path else []
    # Companion fork processes the study names (see StudySpec.inject_processes).
    # Passed on BOTH engine invocations: the genuine-vEcoli side ignores the flag
    # (its own config already lists the process), so a single list stays the
    # study's one declaration rather than two that can drift apart.
    for _p in getattr(spec, "inject_processes", None) or []:
        swap_flags += ["--inject-process", _p]
    # Metabolic exchange fluxes to emit onto listeners.exchange_flux.<leaf> on
    # BOTH arms (e.g. a product card's rate/yield inputs). Same flags on each
    # engine so candidate and reference emit the same leaves.
    flux_flags = [f
                  for leaf, key in (spec.exchange_fluxes or {}).items()
                  for f in ("--exchange-flux", f"{leaf}={key}")]
    # The BASIS rides with the map on BOTH invocations. Declared once by the
    # study so the two arms cannot report different quantities under one leaf
    # name; each engine reaches it by its own route (the candidate differences
    # its counts store, the reference reads the wrapped metabolism's own
    # gDCW-basis listener, which requires a metabolism that keys that leaf by
    # metabolite id).
    if flux_flags:
        flux_flags += ["--exchange-flux-basis",
                       str(getattr(spec, "exchange_flux_basis", None) or "counts")]
    # ⛔⛔ THE VARIANT RIDES THE REFERENCE INVOCATION ONLY, AND ONLY WHEN THE
    # STUDY DECLARED IT. Unlike the flux flags above, this is NOT symmetric: the
    # reference arm applies the config's variant through the fork's own
    # `apply_variant`, while the candidate arm takes its perturbation from
    # `--cache-dir`.
    # ⚠ CORRECTED: an earlier version of this comment said passing it to both
    # "would apply the same perturbation twice on the candidate side". That is
    # false and checkable — `make_run_one`'s `v2ecoli` branch never reads
    # `variant` at all. The flag would simply be inert there. The asymmetry is
    # still right, but for the plain reason and not a scary one.
    # ⛔ The real hazard on the candidate side is UNCHECKED and lives elsewhere:
    # this asymmetry is only correct if `v2_cache` is a perturbation-baked cache.
    # Nothing validates that, so a study pointing both arms at a stock cache
    # compares perturbed-vs-baseline and reads as a clean comparison.
    # ⚠ `is not None`, not truthiness: `variant: 0` is a study saying "baseline,
    # deliberately", and it must reach the runner as an explicit choice — passing
    # nothing instead would trip the runner's own refusal, which is exactly the
    # question the study already answered.
    variant_flags = ([] if getattr(spec, "variant", None) is None
                     else ["--variant", str(spec.variant)])
    # Arbitrary listener leaves ("group.leaf") to emit as measurements on BOTH
    # arms — the general observable-declaration hook.
    obs_flags = [f for o in (spec.observables or [])
                 for f in ("--observable", str(o))]
    # Bulk molecule KPIs (config-specific): emitted on BOTH arms under
    # listeners.observable_bulk.<id> for the bulk-aware comparison cards.
    obs_bulk_flags = [f for i in (spec.observable_bulk_ids or [])
                      for f in ("--observable-bulk", str(i))]

    # Candidate arms, WRITERS (non-viva, which build+export the vEcoli anchor)
    # FIRST so the reader arm finds the file. Stable sort preserves declared order
    # within each group, keeping v2ecoli the primary/first column.
    candidates = sorted(spec.candidates,
                        key=lambda c: c.composite == "viva_ecoli_core")
    for cand in candidates:
        is_viva = cand.composite == "viva_ecoli_core"
        # Per-candidate interpreter: explicit spec.python > $VIVA_CORE_PYTHON (for
        # the viva arm) > the harness python. The viva arm MUST run in a venv with
        # viva_ecoli_core installed and vEcoli ABSENT (co-install is forbidden).
        cand_py = cand.python or (
            os.environ.get("VIVA_CORE_PYTHON", PY) if is_viva else PY)
        # Writer arm computes the anchor in-process (needs the vEcoli simData);
        # reader arm (viva) must find the pre-exported file.
        match_flags = (["--require-match-state-file"] if is_viva
                       else ["--match-vecoli-simdata", ref_sd])
        subprocess.run([cand_py, "scripts/run_comparison_ensemble.py",
                        "--composite", cand.composite, "--condition", spec.condition,
                        "--cache-dir", cand.cache, "--n-seeds", str(spec.seeds),
                        "--max-generations", str(spec.gens), "--max-steps", v2_cap,
                        "--chunk", "60", "--mode", mode,
                        "--store-prefix", cand.id,
                        "--match-initial-state", "--match-state-dir", match_state_dir,
                        *match_flags,
                        *swap_flags, *flux_flags, *obs_flags, *obs_bulk_flags,
                        "--out-root", out_c], cwd=REPO, check=True)
    # vEcoli reference arm (shared reference for every candidate) — unchanged.
    subprocess.run([PY, "scripts/run_comparison_ensemble.py",
                    "--composite", "vecoli", "--condition", spec.condition,
                    "--cache-dir", spec.ve_cache, "--n-seeds", str(spec.seeds),
                    "--max-generations", str(spec.gens), "--max-steps", str(per_gen),
                    "--chunk", "60", "--mode", mode,
                    "--vecoli-source", "vivarium-process",
                    *swap_flags, *flux_flags, *variant_flags, *obs_flags,
                    *obs_bulk_flags,
                    "--out-root", out_c], cwd=REPO, check=True)


def _render(invest_ref: str, out: str, max_seeds: int, study: str | None = None) -> None:
    argv = [PY, "scripts/comparison_report_card.py",
            "--investigation", invest_ref, "--out", out,
            "--local-pbg-seeds", str(max(1, max_seeds))]
    if study:
        argv += ["--study", study]
    subprocess.run(argv, cwd=REPO, check=True)


def run_study(spec, out: str = "out/report", mode: str = "serial",
              render_only: bool = False) -> int:
    """Run one study: engines (unless render_only) -> render just this study ->
    write its verdict -> materialize its report_cards/behavior_tests."""
    if not render_only:
        _run_engines(spec, out, mode)
    _render(spec.invest_name, out, spec.seeds, study=spec.name)
    materialize_study(spec)
    print(f"study '{spec.name}' done -> {out}/{spec.name}; verdict + tests materialized")
    return 0


def run_investigation(inv_ref: str, out: str = "out/report", mode: str = "serial",
                      render_only: bool = False) -> int:
    """Run every study in an investigation, then render + verdict + materialize."""
    from scripts._compare.study_spec import _context, _invest_dir, specs_from_configs
    ctx = _context(_invest_dir(inv_ref))
    specs = specs_from_configs(ctx)
    if not specs:
        raise SystemExit(f"investigation {inv_ref!r} has no studies")
    if not render_only:
        for spec in specs:
            _run_engines(spec, out, mode)
    max_seeds = max((s.seeds for s in specs), default=1)
    _render(inv_ref, out, max_seeds)
    for spec in specs:
        materialize_study(spec)
    print(f"investigation '{inv_ref}' done: {len(specs)} studies -> {out}")
    return 0


# Re-exported for the CLI so it can resolve a study/investigation ref to a spec.
__all__ = ["run_study", "run_investigation", "load_study", "load_investigation"]
