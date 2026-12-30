#!/usr/bin/env python
"""Recorded cross-condition #907 composition-equivalence runner (viva-ecoli-core).

Promotes the throwaway "does the #907 NMP-recycling fix move composition away from
vEcoli, and is that condition-general?" diagnostic into reproducible, version-
controlled study runs. For each nutrient condition it runs the ecoli-core
``ecoli_baseline`` composite TWICE:

  arm ``907_on``  — normal ecoli-core (#907 exoRNase request live; NMP recycling on)
  arm ``907_off`` — monkeypatch drops the #907 exoRNase request, reproducing the
                    pre-#907 / vEcoli hoarding regime (proven bit-identical to
                    stale v2ecoli in the migration investigation)

Each run is recorded through scripts/_run_recorder.py — studies commit, engine
commit, GitHub user, config (condition/seed/generations/arm/cache), environment
fingerprint, cache fingerprint, timing, status, and the measured per-cell
composition (protein/RNA/DNA mass fraction, doubling time). The 907_on vs 907_off
shift per condition is the #907-attributable divergence from vEcoli.

Run under the engine venv (imports viva_ecoli_core). Example:

  python scripts/run_condition_equivalence.py --slug showcase-6-equivalence-large \
    --cache-dir out/cache-showcase --conditions basal,with_aa,acetate,succinate,no_oxygen \
    --generations 3 --gen-lb 2 --require-clean --out-summary out/condition_equiv_summary.json
"""
from __future__ import annotations

import argparse
import glob
import importlib
import json
import os
import sys
import time
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(Path(__file__).resolve().parent))  # for _run_recorder
import _run_recorder as rec  # noqa: E402

COMPOSITE_ARCH = "ecoli_baseline"


def _install_v2ecoli_alias() -> None:
    """The ParCa caches are pickled under the v2ecoli module path; alias it to
    viva_ecoli_core so unpickling resolves (active only when v2ecoli is truly
    absent, as in the engine venv)."""
    import importlib.abc
    import importlib.util
    old, new = "v2ecoli", "viva_ecoli_core"

    class _Loader(importlib.abc.Loader):
        def __init__(self, real): self._real = real
        def create_module(self, spec): return importlib.import_module(self._real)
        def exec_module(self, module): pass

    class _Finder(importlib.abc.MetaPathFinder):
        def find_spec(self, fullname, path=None, target=None):
            if fullname == old or fullname.startswith(old + "."):
                real = new + fullname[len(old):]
                try:
                    if importlib.util.find_spec(real) is None:
                        return None
                except (ImportError, ValueError):
                    return None
                return importlib.util.spec_from_loader(fullname, _Loader(real))
            return None

    if importlib.util.find_spec(old) is None:
        sys.meta_path.insert(0, _Finder())


def _make_revert_patch():
    """Return (apply, restore) that drop/restore the #907 exoRNase bulk request on
    RnaDegradation.calculate_request — reproducing the pre-#907 hoarding regime."""
    rd = importlib.import_module("viva_ecoli_core.processes.rna_degradation")
    RD = rd.RnaDegradation
    orig = RD.calculate_request

    def reverted(self, timestep, states):
        req = orig(self, timestep, states)
        bulk = req.get("bulk")
        if bulk:
            xi = getattr(self, "exoRNase_idx", None)
            req["bulk"] = [e for e in bulk
                           if not (isinstance(e, (tuple, list)) and len(e) and e[0] is xi)]
        return req

    return (lambda: setattr(RD, "calculate_request", reverted),
            lambda: setattr(RD, "calculate_request", orig))


def _composition(out_dir: str, exp: str, gen_lb: int) -> dict | None:
    import duckdb
    pq = [p for p in glob.glob(os.path.join(out_dir, exp, "**", "*.pq"), recursive=True)
          if "/configuration/" not in p and "/success/" not in p]
    if not pq:
        return None
    con = duckdb.connect()
    rel = "read_parquet(%s, union_by_name=true, hive_partitioning=true)" % repr(pq)
    gens = [g for (g,) in con.execute(
        "SELECT DISTINCT generation FROM %s ORDER BY generation" % rel).fetchall()
        if g is not None and g >= gen_lb]
    acc = {"protein_fraction": [], "rna_fraction": [], "dna_fraction": [], "doubling_s": []}
    n_rows = 0
    for g in gens:
        r = con.execute(
            "SELECT avg(listeners__mass__protein_mass_fraction), "
            "avg(listeners__mass__rna_mass_fraction), "
            "avg(listeners__mass__dna_mass/listeners__mass__dry_mass), "
            "max(global_time)-min(global_time), count(*) "
            "FROM %s WHERE generation=%s" % (rel, g)).fetchone()
        if r[0] is not None: acc["protein_fraction"].append(r[0])
        if r[1] is not None: acc["rna_fraction"].append(r[1])
        if r[2] is not None: acc["dna_fraction"].append(r[2])
        if r[3] is not None: acc["doubling_s"].append(r[3])
        n_rows += int(r[4] or 0)
    import statistics as st
    out = {k: (st.fmean(v) if v else None) for k, v in acc.items()}
    out["n_cells"] = len(gens)
    out["n_rows"] = n_rows
    return out


def _prior_arms(study_dir: Path, slug: str, git_sha: str | None) -> dict:
    """Map ``(condition, arm) -> record`` for #907 arms already completed under
    ``git_sha`` — so a re-run resumes instead of recomputing. Empty when git_sha is
    None (can't prove the code matches) or the ledger is absent."""
    done: dict = {}
    hist = Path(study_dir) / "runs" / "history.jsonl"
    if not git_sha or not hist.exists():
        return done
    for line in hist.read_text(encoding="utf-8").splitlines():
        try:
            r = json.loads(line)
        except ValueError:
            continue
        p = r.get("params", {})
        if (r.get("study") == slug and r.get("git_sha") == git_sha
                and r.get("status") == "completed"
                and str(p.get("arm", "")).startswith("907") and r.get("metrics")):
            done[(p.get("condition"), p.get("arm"))] = r
    return done


def run(slug: str, *, cache_dir: str, conditions: list[str], seed: int,
        generations: int, gen_lb: int, max_steps: int, store_root: str,
        require_clean: bool, engine_pkg: str = "viva_ecoli_core") -> dict:
    _install_v2ecoli_alias()
    os.environ["VIVA_ECOLI_CORE_SKIP_CACHE_VERIFY"] = "1"
    os.environ.setdefault("VIVA_ECOLI_CORE_GROWTH_LAW", "fitted")
    os.environ["VIVA_ECOLI_CORE_RUN_MULTIGEN"] = "1"

    build_composite = importlib.import_module(engine_pkg).build_composite
    run_multigen_parquet = importlib.import_module(
        f"{engine_pkg}.library.parquet_run").run_multigen_parquet
    apply_revert, restore = _make_revert_patch()

    study_dir = REPO_ROOT / "workspace" / "studies" / slug
    prov = rec.capture_provenance(REPO_ROOT, engine_pkg)
    if require_clean:
        rec.require_clean(prov)

    # Resume: reuse arms already completed under THIS studies commit, so a run
    # interrupted by a session boundary continues instead of recomputing.
    prior = _prior_arms(study_dir, slug, prov.studies_sha)

    summary = {"slug": slug, "generations": generations, "gen_lb": gen_lb,
               "seed": seed, "conditions": {}, "provenance_git_sha": prov.studies_sha,
               "engine_git_sha": prov.engine.get("git_sha"), "env_id": prov.env.get("env_id")}

    print("%-11s %-17s %10s %10s %8s" % ("condition", "metric", "ec(#907)", "vEcoli-reg", "shift%"),
          flush=True)
    for cond in conditions:
        cond_cache = os.path.join(cache_dir, "cond_%s_seed%02d" % (cond, seed))
        cache_fp = rec.cache_fingerprint(cond_cache)
        arms = {}
        for arm in ("907_on", "907_off"):
            if (cond, arm) in prior:  # already recorded under this commit — reuse
                pr = prior[(cond, arm)]
                arms[arm] = {"status": "completed", "error": None,
                             "metrics": pr.get("metrics"), "run_id": pr.get("run_id")}
                print(json.dumps({"run_id": pr.get("run_id"), "status": "reused",
                      "git_sha": prov.studies_sha}), flush=True)
                continue
            if arm == "907_off":
                apply_revert()
            exp = "%s-%s-%s-seed%02d" % (slug, cond, arm, seed)
            out_dir = os.path.join(store_root, exp)
            started, t0 = rec.now_iso(), time.time()
            status, err, metrics = "completed", None, None
            try:
                comp = build_composite(COMPOSITE_ARCH, cache_dir=cond_cache, seed=seed,
                                       emitter="null")
                run_multigen_parquet(comp, experiment_id=exp, out_dir=out_dir, emit_paths=[],
                                     max_steps=max_steps, max_generations=generations,
                                     chunk=200, initial_lineage_seed=seed,
                                     single_daughters=True, core=getattr(comp, "core", None))
                metrics = _composition(out_dir, exp, gen_lb)
            except Exception as e:  # noqa: BLE001 — record the failure, keep going
                status, err = "failed", f"{type(e).__name__}: {e}"
            finally:
                if arm == "907_off":
                    restore()
            run_id = "%s-%sZ" % (exp, started.replace(":", "").replace("-", ""))
            record = rec.build_record(
                prov, study=slug, run_id=run_id,
                composite=f"{engine_pkg}.composites.ecoli_baseline.baseline",
                params={"condition": cond, "seed": seed, "arm": arm,
                        "generations": generations, "gen_lb": gen_lb,
                        "max_steps": max_steps, "cache_dir": cond_cache,
                        "revert_907": arm == "907_off"},
                cache_fp=cache_fp, started_at=started, completed_at=rec.now_iso(),
                wall_seconds=time.time() - t0, status=status,
                steps=(metrics or {}).get("n_rows"), error=err,
                store=out_dir)
            record["metrics"] = metrics
            rec.append_run_history(study_dir, record)
            arms[arm] = {"status": status, "error": err, "metrics": metrics,
                         "run_id": run_id}
            print(json.dumps({"run_id": run_id, "status": status,
                  "git_sha": record["git_sha"], "github_user": record["github_user"],
                  "cache": (cache_fp or {}).get("fingerprint")}), flush=True)

        on, off = arms["907_on"]["metrics"], arms["907_off"]["metrics"]
        shift = {}
        if on and off:
            for k in ("protein_fraction", "rna_fraction", "dna_fraction"):
                if on.get(k) and off.get(k):
                    shift[k] = (on[k] - off[k]) / off[k] * 100.0
                    print("%-11s %-17s %10.5g %10.5g %+7.1f%%" % (
                        cond, k, on[k], off[k], shift[k]), flush=True)
        summary["conditions"][cond] = {"907_on": on, "907_off": off, "shift_pct": shift,
                                        "arms": {a: arms[a]["run_id"] for a in arms}}
    return summary


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--slug", required=True)
    ap.add_argument("--cache-dir", required=True, help="root holding cond_<c>_seed<nn>/")
    ap.add_argument("--conditions", default="basal,with_aa,acetate,succinate,no_oxygen")
    ap.add_argument("--seed", type=int, default=0)
    ap.add_argument("--generations", type=int, default=3)
    ap.add_argument("--gen-lb", type=int, default=2)
    ap.add_argument("--max-steps", type=int, default=24000)
    ap.add_argument("--store-root", default="out/condition_equiv")
    ap.add_argument("--require-clean", action="store_true")
    ap.add_argument("--out-summary", default="out/condition_equiv_summary.json")
    args = ap.parse_args(argv)
    conditions = [c for c in args.conditions.split(",") if c.strip()]
    summary = run(args.slug, cache_dir=args.cache_dir, conditions=conditions,
                  seed=args.seed, generations=args.generations, gen_lb=args.gen_lb,
                  max_steps=args.max_steps, store_root=args.store_root,
                  require_clean=args.require_clean)
    Path(args.out_summary).parent.mkdir(parents=True, exist_ok=True)
    Path(args.out_summary).write_text(json.dumps(summary, indent=1))
    print("\nwrote", args.out_summary, flush=True)
    ok = all(a for c in summary["conditions"].values()
             for a in (c["907_on"], c["907_off"]))
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
