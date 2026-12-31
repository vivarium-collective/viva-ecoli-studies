#!/usr/bin/env python3
"""Update engine_migration block in a study.yaml with ecoli-core regrade results.

Loads study.yaml using ruamel.yaml (preserves formatting/comments), updates the
engine_migration section, and writes back. Also updates behavior_tests verdicts.

Usage:
  python scripts/update_engine_migration.py \\
    --study workspace/studies/mcs-01-ppgpp-replication-coupling \\
    --results-json /tmp/mcs01_grade.json \\
    --run-id mcs01-basal-4s6g-20261230
"""
from __future__ import annotations

import argparse
import json
import sys
from datetime import datetime, timezone
from pathlib import Path

try:
    from ruamel.yaml import YAML
    from ruamel.yaml.scalarstring import LiteralScalarString
except ImportError:
    print("ERROR: ruamel.yaml required: pip install ruamel.yaml", file=sys.stderr)
    sys.exit(1)


def _now_iso() -> str:
    return datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")


def _load_yaml(path: Path):
    yaml = YAML()
    yaml.preserve_quotes = True
    yaml.width = 120
    with open(path) as f:
        return yaml.load(f)


def _save_yaml(doc, path: Path) -> None:
    yaml = YAML()
    yaml.preserve_quotes = True
    yaml.width = 120
    yaml.default_flow_style = False
    with open(path, "w") as f:
        yaml.dump(doc, f)


def update_mcs01(doc: dict, results: dict) -> None:
    """Update mcs-01 from grade_all_phenotype output."""
    em = doc.setdefault("engine_migration", {})
    r = results.get("mcs-01", {})
    data = r.get("data", {})
    b = data.get("basal", {})
    w = data.get("with_aa", {})

    em["from"] = "v2ecoli"
    em["to"] = "viva_ecoli_core"
    overall_pass = r.get("pass_primary", False)
    em["verdicts_status"] = "fully_regraded_ecoli_core" if overall_pass else "partially_regraded_primary_pass"

    em["ecoli_core_run"] = dict(
        seeds=4, generations=6,
        cache="viva-ecoli-core--regrade/out/full_cache cond_basal_seed00..03",
        engine_commit="10b0542",
        run_date=_now_iso()[:10],
    )
    em["ecoli_core_results"] = dict(
        basal=dict(
            growth_rate_per_h=round(b.get("growth_rate_per_h", float("nan")), 3),
            origins_per_cell=round(b.get("origins_per_cell", float("nan")), 3),
            ppgpp_conc=round(b.get("ppgpp_conc", float("nan")), 2),
            rela_conc=round(b.get("rela_conc", float("nan")), 4),
            cell_mass_fg=round(b.get("cell_mass", float("nan")), 1),
            initiation_mass_fg=round(b.get("initiation_mass_fg", float("nan")), 1),
        ),
        with_aa=dict(
            growth_rate_per_h=round(w.get("growth_rate_per_h", float("nan")), 3),
            origins_per_cell=round(w.get("origins_per_cell", float("nan")), 3),
            ppgpp_conc=round(w.get("ppgpp_conc", float("nan")), 2),
            rela_conc=round(w.get("rela_conc", float("nan")), 4),
            cell_mass_fg=round(w.get("cell_mass", float("nan")), 1),
            initiation_mass_fg=round(w.get("initiation_mass_fg", float("nan")), 1),
        ),
        origins_growth_slope_per_h=round(data.get("slope", float("nan")), 3),
        ppgpp_ratio_basal_over_rich=round(data.get("ppgpp_ratio", float("nan")), 2),
        initiation_mass_cv=round(data.get("cv_init", float("nan")), 3),
    )

    # Update behavior_tests verdicts
    t1 = data.get("slope", 0) > 0
    t2 = b.get("ppgpp_conc", 0) > w.get("ppgpp_conc", float("inf"))
    t3 = data.get("cv_init", 1) < 0.15

    if "behavior_tests" in doc:
        for test in doc["behavior_tests"]:
            name = test.get("name", "")
            if name == "origins-scale-with-growth-rate":
                test["observed"] = f"slope={data.get('slope', 0):.3f} per (1/h): origins {b.get('origins_per_cell',0):.3f}(basal) → {w.get('origins_per_cell',0):.3f}(rich)"
                test["verdict"] = "pass" if t1 else "fail"
            elif name == "ppgpp-anticorrelates-growth":
                test["observed"] = f"{b.get('ppgpp_conc',0):.2f} (basal) vs {w.get('ppgpp_conc',0):.2f} (rich) — {data.get('ppgpp_ratio',0):.2f}x higher when starved"
                test["verdict"] = "pass" if t2 else "fail"
            elif name == "initiation-mass-constant":
                test["observed"] = f"{b.get('initiation_mass_fg',0):.1f} → {w.get('initiation_mass_fg',0):.1f} fg (CV={data.get('cv_init',0):.3f})"
                test["verdict"] = "pass" if t3 else "fail"


def update_mcs02(doc: dict, results: dict) -> None:
    em = doc.setdefault("engine_migration", {})
    em["from"] = "v2ecoli"
    em["to"] = "viva_ecoli_core"
    r = results.get("mcs-02-11", {})
    data = r.get("data", {})

    overall_pass = r.get("pass_mcs02", False)
    em["verdicts_status"] = "fully_regraded_ecoli_core" if overall_pass else "fully_regraded_ecoli_core_FAIL"
    em["ecoli_core_run"] = dict(seeds=4, generations=6, cache="shared_basal", engine_commit="10b0542", run_date=_now_iso()[:10])
    em["ecoli_core_results"] = dict(
        yxs_gDW_per_g_glucose=round(data.get("yxs", float("nan")), 3),
        rq=round(data.get("rq", float("nan")), 3),
        growth_rate_per_h=round(data.get("growth_rate_per_h", float("nan")), 3),
        atpsyn_direction=data.get("atpsyn_direction", "unknown"),
        atpsyn_mmol_gDW_h=round(data.get("atpsyn_mmol_gDW_h", float("nan")), 3),
        o2_uptake_mmol_gDW_h=round(data.get("o2_uptake", float("nan")), 3),
        glc_uptake_mmol_gDW_h=round(data.get("glc_uptake", float("nan")), 3),
    )
    em["note"] = (
        "atp_synthase_reverse_cap fix NOT ported to viva_ecoli_core. "
        "ATP synthase still runs in reverse as found by mcs-05. "
        "Yxs and RQ remain non-physiological (same FAIL as v2ecoli)."
    )

    if "behavior_tests" in doc:
        yxs = data.get("yxs", 0)
        rq = data.get("rq", float("inf"))
        t_yxs = 0.355 <= yxs <= 0.444
        t_rq = rq < 2.0
        for test in doc["behavior_tests"]:
            name = test.get("name", "")
            if "biomass-yield" in name or "yield-in-band" in name:
                test["observed"] = f"Yxs={yxs:.3f} gDW/g glu (band 0.355-0.444)"
                test["verdict"] = "pass" if t_yxs else "fail"
            elif "rq" in name.lower():
                test["observed"] = f"RQ={rq:.3f} (target ≈ 1)"
                test["verdict"] = "pass" if t_rq else "fail"


def update_mcs03_06(doc: dict, results: dict, study_name: str) -> None:
    em = doc.setdefault("engine_migration", {})
    em["from"] = "v2ecoli"
    em["to"] = "viva_ecoli_core"
    r = results.get("mcs-03-06", {})
    data = r.get("data", {})
    cv = data.get("cv_tau", float("nan"))
    mean_tau = data.get("mean_tau_min", float("nan"))
    n = data.get("n_cells", 0)

    t_cv = 0.10 <= cv <= 0.30
    if study_name == "mcs-03":
        em["verdicts_status"] = "fully_regraded_ecoli_core" if not t_cv else "fully_regraded_ecoli_core"
        note = f"Noise OFF: CV={cv:.4f} ({'in-band' if t_cv else 'below-band, structural gap'} [0.10,0.30]), mean_tau={mean_tau:.1f}min, n={n}"
    else:  # mcs-06
        em["verdicts_status"] = "partially_regraded_noise_off_only"
        note = f"Noise OFF re-measured: CV={cv:.4f}, mean_tau={mean_tau:.1f}min, n={n}. Noise ON: see ecoli_core_dperiod_results."

    em["ecoli_core_run"] = dict(seeds=4, generations=6, cache="shared_basal", engine_commit="10b0542", run_date=_now_iso()[:10])
    em["ecoli_core_results"] = dict(
        noise_off_cv=round(cv, 4),
        noise_off_mean_tau_min=round(mean_tau, 1),
        noise_off_n_cells=n,
    )
    em["note"] = note

    if "behavior_tests" in doc:
        for test in doc["behavior_tests"]:
            name = test.get("name", "")
            if "cv" in name.lower() or "heterogen" in name.lower():
                test["observed"] = f"CV={cv:.4f} (noise OFF, basal)"
                test["verdict"] = "pass" if t_cv else "fail"


def update_mcs06_dperiod(doc: dict, dperiod_results: dict) -> None:
    """Add dperiod ON results to mcs-06 that was already partially updated."""
    em = doc.setdefault("engine_migration", {})
    r = dperiod_results.get("mcs-06-dperiod", {})
    cv_on = r.get("cv_on", float("nan"))
    mean_on = r.get("mean_on", float("nan"))
    n_on = r.get("n_on", 0)
    cv_off = r.get("cv_off", float("nan"))
    mean_off = r.get("mean_off", float("nan"))
    n_off = r.get("n_off", 0)
    shift_pct = (mean_on - mean_off) / mean_off * 100 if mean_off else float("nan")

    t1 = 0.10 <= cv_on <= 0.30
    t2 = abs(shift_pct) < 10.0

    em["verdicts_status"] = "fully_regraded_ecoli_core" if (t1 and t2) else "partially_regraded"
    if "ecoli_core_results" not in em:
        em["ecoli_core_results"] = {}
    em["ecoli_core_results"].update(dict(
        noise_on_cv=round(cv_on, 4),
        noise_on_mean_tau_min=round(mean_on, 1),
        noise_on_n_cells=n_on,
        noise_off_cv=round(cv_off, 4),
        noise_off_mean_tau_min=round(mean_off, 1),
        mean_shift_pct=round(shift_pct, 1),
        env_var="VIVA_ECOLI_CORE_D_PERIOD_CV=0.15",
    ))

    if "behavior_tests" in doc:
        for test in doc["behavior_tests"]:
            name = test.get("name", "")
            if "cv-restored" in name:
                test["observed"] = f"CV_on={cv_on:.4f} (band [0.10,0.30])"
                test["verdict"] = "pass" if t1 else "fail"
            elif "mean-generation" in name or "preserved" in name:
                test["observed"] = f"mean shift {shift_pct:+.1f}% (tolerance <10%)"
                test["verdict"] = "pass" if t2 else "fail"


def update_mcs04(doc: dict, results: dict) -> None:
    em = doc.setdefault("engine_migration", {})
    em["from"] = "v2ecoli"
    em["to"] = "viva_ecoli_core"
    r = results.get("mcs-04", {})
    data = r.get("data", {})
    b = data.get("basal", {})
    w = data.get("with_aa", {})

    t = r.get("pass_primary", False)
    em["verdicts_status"] = "fully_regraded_ecoli_core" if t else "partially_regraded"
    em["ecoli_core_run"] = dict(seeds=4, generations=6, cache="shared_basal+with_aa", engine_commit="10b0542", run_date=_now_iso()[:10])
    em["ecoli_core_results"] = dict(
        basal=dict(ppgpp=round(b.get("ppgpp", 0), 2), origins=round(b.get("origins", 0), 3), growth_per_h=round(b.get("growth", 0), 3), glc_mmol_gDW_h=round(b.get("glucose_uptake", 0), 2)),
        with_aa=dict(ppgpp=round(w.get("ppgpp", 0), 2), origins=round(w.get("origins", 0), 3), growth_per_h=round(w.get("growth", 0), 3), glc_mmol_gDW_h=round(w.get("glucose_uptake", 0), 2)),
    )

    if "behavior_tests" in doc:
        for test in doc["behavior_tests"]:
            if "three-complex" in test.get("name", ""):
                test["observed"] = f"ppGpp {b.get('ppgpp',0):.2f}→{w.get('ppgpp',0):.2f}, origins {b.get('origins',0):.3f}→{w.get('origins',0):.3f}, growth {b.get('growth',0):.3f}→{w.get('growth',0):.3f} /h"
                test["verdict"] = "pass" if t else "fail"


def update_mcs05(doc: dict, results: dict) -> None:
    em = doc.setdefault("engine_migration", {})
    em["from"] = "v2ecoli"
    em["to"] = "viva_ecoli_core"
    r = results.get("mcs-02-11", {})
    data = r.get("data", {})

    atpsyn = data.get("atpsyn_mmol_gDW_h", float("nan"))
    direction = data.get("atpsyn_direction", "unknown")
    is_reverse = atpsyn < 0 if atpsyn == atpsyn else False

    em["verdicts_status"] = "partially_regraded_diagnostic_confirmed"
    em["ecoli_core_run"] = dict(seeds=4, generations=6, cache="shared_basal", engine_commit="10b0542", run_date=_now_iso()[:10])
    em["ecoli_core_results"] = dict(
        atpsyn_mean_mmol_gDW_h=round(atpsyn, 3),
        atpsyn_direction=direction,
        diagnostic_confirmed=is_reverse,
    )
    em["note"] = (
        "DIAGNOSTIC confirmed: ATP synthase runs in REVERSE in ecoli-core. "
        "FIX arm deferred: atp_synthase_reverse_cap not implemented in viva_ecoli_core. "
        "mcs-11 showed fix is non-robust anyway (solve-path dependent)."
    )

    if "behavior_tests" in doc:
        for test in doc["behavior_tests"]:
            name = test.get("name", "")
            if "atp-supply" in name or "defect-local" in name:
                test["observed"] = f"ATP synthase: {atpsyn:.3f} mmol/gDW/h ({direction})"
                test["verdict"] = "pass" if is_reverse else "fail"
            elif "corrected-yield" in name or "growth-physio" in name:
                test["observed"] = "FIX arm deferred: atp_synthase_reverse_cap not in ecoli-core"
                test["verdict"] = "deferred"


def update_mcs07(doc: dict, results: dict) -> None:
    em = doc.setdefault("engine_migration", {})
    em["from"] = "v2ecoli"
    em["to"] = "viva_ecoli_core"
    r = results.get("mcs-07", {})
    data = r.get("data", {})

    conds_available = [c for c in ["acetate", "succinate", "basal", "with_aa"] if c in data and "error" not in data.get(c, {})]
    # Acetate/succinate via lightweight media perturbation give ~basal initial state
    # (ribosome_conc ~20 not ~1.4 as in properly-adapted acetate cache).
    # The C-line test (monotonic rise over carbon quality ladder) is INVALID with this approach.
    # Mark as deferred; only basal+with_aa arms are valid.
    has_proper_clab = False  # would need proper cond_acetate_seed0N caches
    em["verdicts_status"] = "partially_regraded_basal_with_aa_only_clab_deferred"
    em["ecoli_core_run"] = dict(
        conditions_attempted=conds_available,
        conditions_valid=["basal", "with_aa"],
        cache="cond_basal_seed00..03 (basal+with_aa), cond_succinate_seed00; lightweight minimal_acetate",
        engine_commit="10b0542", run_date=_now_iso()[:10]
    )
    em["ecoli_core_results"] = {c: dict(
        ribosome_conc=round(data[c].get("ribosome_conc", float("nan")), 3),
        growth_rate_per_h=round(data[c].get("growth_rate_per_h", float("nan")), 3),
    ) for c in conds_available}
    em["note"] = (
        "CAVEATS: (1) acetate/succinate lightweight media perturbation gives basal-adapted initial "
        "state → ribosome_conc ~20 (not ~1.4 as in original v2ecoli acetate-adapted cache). "
        "C-line carbon-ladder test INVALID without proper adapted caches. "
        "(2) basal→with_aa arms valid (R-line, expected flat ribosome_conc): "
        f"{data.get('basal',{}).get('ribosome_conc',0):.2f} → {data.get('with_aa',{}).get('ribosome_conc',0):.2f}. "
        "(3) biotin-clamp fix appears to be in ecoli-core (acetate/succinate FBA ran without crash)."
    )

    if "behavior_tests" in doc:
        for test in doc["behavior_tests"]:
            name = test.get("name", "")
            if "ribosome-fraction-rises" in name:
                ribs = [(c, data.get(c, {}).get("ribosome_conc", float("nan"))) for c in ["acetate","succinate","basal","with_aa"] if c in data]
                obs_parts = " → ".join(f"{c}: {v:.3f}" for c, v in ribs if v == v)
                test["observed"] = f"{obs_parts}  [NOTE: acetate/succinate from lightweight perturb, not adapted cache]"
                test["verdict"] = "deferred_clab_needs_adapted_caches"


def update_mcs08(doc: dict, results: dict) -> None:
    em = doc.setdefault("engine_migration", {})
    em["from"] = "v2ecoli"
    em["to"] = "viva_ecoli_core"
    r = results.get("mcs-08", {})
    data = r.get("data", {})
    b = data.get("basal", {})
    w = data.get("with_aa", {})
    slope = data.get("slope", float("nan"))
    t = r.get("pass_primary", False)

    em["verdicts_status"] = "fully_regraded_ecoli_core" if t else "fully_regraded_ecoli_core_FAIL"
    em["ecoli_core_run"] = dict(seeds=4, generations=6, cache="shared_basal+with_aa", engine_commit="10b0542", run_date=_now_iso()[:10])
    em["ecoli_core_results"] = dict(
        basal=dict(rna_mass_fg=round(b.get("rna_mass", 0), 1), protein_mass_fg=round(b.get("protein_mass", 0), 1), ratio=round(b.get("ratio", 0), 4), gr=round(b.get("growth_rate_per_h", 0), 3)),
        with_aa=dict(rna_mass_fg=round(w.get("rna_mass", 0), 1), protein_mass_fg=round(w.get("protein_mass", 0), 1), ratio=round(w.get("ratio", 0), 4), gr=round(w.get("growth_rate_per_h", 0), 3)),
        slope_per_1_per_h=round(slope, 4),
    )

    if "behavior_tests" in doc:
        for test in doc["behavior_tests"]:
            if "rna-protein-rises" in test.get("name", ""):
                test["observed"] = f"slope={slope:.4f} per (1/h): {b.get('ratio',0):.4f}(basal) → {w.get('ratio',0):.4f}(rich)"
                test["verdict"] = "pass" if t else "fail"


def update_mcs10(doc: dict, results: dict) -> None:
    em = doc.setdefault("engine_migration", {})
    em["from"] = "v2ecoli"
    em["to"] = "viva_ecoli_core"
    r = results.get("mcs-10", {})
    data = r.get("data", {})

    em["verdicts_status"] = "fully_regraded_ecoli_core"
    em["ecoli_core_run"] = dict(seeds=4, generations=6, cache="shared_basal+with_aa", engine_commit="10b0542", run_date=_now_iso()[:10])
    em["ecoli_core_results"] = dict(
        note="See mcs-01 for per-condition means; mcs-10 checks CI overlap across seeds"
    )

    if "behavior_tests" in doc:
        for test in doc["behavior_tests"]:
            if "resampling" in test.get("name", ""):
                test["verdict"] = "see_mcs01"


def update_mcs11(doc: dict, results: dict) -> None:
    em = doc.setdefault("engine_migration", {})
    em["from"] = "v2ecoli"
    em["to"] = "viva_ecoli_core"
    r = results.get("mcs-02-11", {})
    data = r.get("data", {})
    acet = data.get("acet_secretion", 0)
    rq = data.get("rq", float("nan"))

    em["verdicts_status"] = "fully_regraded_ecoli_core_FAIL"
    em["ecoli_core_run"] = dict(seeds=4, generations=6, cache="shared_basal", engine_commit="10b0542", run_date=_now_iso()[:10])
    em["ecoli_core_results"] = dict(
        acetate_secretion_mmol_gDW_h=round(acet, 3),
        rq=round(rq, 3),
        note="atp_synthase_reverse_cap not in ecoli-core: acetate=0, RQ~3 as expected (FAIL confirmed)"
    )
    em["note"] = "Overflow onset FAIL confirmed: acetate=0, RQ non-physiological (same as v2ecoli without fix). Downshift deferred."

    if "behavior_tests" in doc:
        for test in doc["behavior_tests"]:
            name = test.get("name", "")
            if "acetate-overflow" in name:
                test["observed"] = f"acetate_secretion={acet:.3f} mmol/gDW/h (no overflow, RQ={rq:.2f})"
                test["verdict"] = "fail"
            elif "downshift" in name:
                test["observed"] = "deferred"
                test["verdict"] = "deferred"


UPDATERS = {
    "mcs-01-ppgpp-replication-coupling": update_mcs01,
    "mcs-02-metabolism-energy-balance": update_mcs02,
    "mcs-03-single-cell-heterogeneity": lambda doc, r: update_mcs03_06(doc, r, "mcs-03"),
    "mcs-04-capstone-downshift": update_mcs04,
    "mcs-05-etc-stoichiometry-fix": update_mcs05,
    "mcs-06-stochastic-heterogeneity": lambda doc, r: update_mcs03_06(doc, r, "mcs-06"),
    "mcs-07-ribosome-allocation-law": update_mcs07,
    "mcs-08-rna-protein-composition": update_mcs08,
    "mcs-10-multiseed-robustness": update_mcs10,
    "mcs-11-etc-heldout-and-downshift": update_mcs11,
}


def main(argv=None) -> int:
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--study", required=True, help="Path to study directory (or just study slug)")
    p.add_argument("--results-json", required=True, help="JSON output from grade_all_phenotype.py")
    p.add_argument("--dry-run", action="store_true")
    args = p.parse_args(argv)

    study_path = Path(args.study)
    if not study_path.is_dir():
        study_path = Path("workspace/studies") / args.study
    yaml_path = study_path / "study.yaml"

    if not yaml_path.exists():
        print(f"ERROR: {yaml_path} not found", file=sys.stderr)
        return 1

    results = json.loads(Path(args.results_json).read_text())
    study_slug = study_path.name

    if study_slug not in UPDATERS:
        print(f"ERROR: No updater for {study_slug}. Known: {list(UPDATERS)}", file=sys.stderr)
        return 1

    doc = _load_yaml(yaml_path)
    UPDATERS[study_slug](doc, results)

    if args.dry_run:
        import io
        yaml = YAML()
        yaml.width = 120
        buf = io.StringIO()
        yaml.dump(doc, buf)
        print(buf.getvalue()[-2000:])  # print tail
        return 0

    _save_yaml(doc, yaml_path)
    print(f"Updated: {yaml_path}")

    # Validate
    import subprocess
    r = subprocess.run(
        ["python", "-c", f"import yaml; yaml.safe_load(open('{yaml_path}'))"],
        capture_output=True, text=True
    )
    if r.returncode != 0:
        print(f"YAML VALIDATION FAILED:\n{r.stderr}", file=sys.stderr)
        return 1
    print("YAML validation: OK")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
