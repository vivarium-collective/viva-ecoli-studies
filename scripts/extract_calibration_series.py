#!/usr/bin/env python3
"""Extract the derived per-generation series the calibration figure needs.

ONE LOADER for every arm (see two-tau-sources-must-not-be-mixed): tau and the oriC
path both come from each v2ecoli run's distilled.pq; vEcoli's come from its distilled
summaries, which are themselves per-tick-derived. No runner logs anywhere.
"""
import json, os, sys
import polars as pl

MIN_TAU = 25.0
M = "/Users/rashmidissasekara/Documents/code/v2ecoli-main"
U = os.path.expanduser("~/Documents/code/vEcoli-upstream")


def tau_and_paths(pq):
    d = pl.read_parquet(pq)
    O = [c for c in d.columns if c.endswith("number_of_oric")][0]
    T = "global_time" if "global_time" in d.columns else "time"
    out = {}
    for g, sub in d.group_by("generation", maintain_order=True):
        g = g[0] if isinstance(g, tuple) else g
        if "agent_id" in sub.columns:
            a = sub["agent_id"].value_counts().sort("count", descending=True)["agent_id"][0]
            sub = sub.filter(pl.col("agent_id") == a)
        sub = sub.sort(T)
        tv = sub[T].to_numpy()
        t = (tv[-1] - tv[0]) / 60
        if t < MIN_TAU:
            continue
        o = sub[O].to_numpy()
        idx = [i for i in range(1, len(o)) if o[i] > o[i - 1]]
        out[int(g)] = {"tau_min": float(t),
                       "path": "->".join(str(int(x)) for x in [o[0]] + [o[i] for i in idx])}
    return out


def upstream_seed(s):
    out = {}
    for part in ("12gen", "cont"):
        f = f"{U}/out/upstream_tau_basal_s{s}_{part}/distilled_summary.json"
        for r in json.load(open(f))["per_generation"]:
            out[int(r["generation"])] = {"tau_min": float(r["tau_min"]), "path": r["path"]}
    return out


ARMS = {
    "upstream": [(f"upstream_tau_basal_s{s}", upstream_seed(s)) for s in range(3)],
    "with":     [(f"main_newparca_21gen_s{s}",
                  tau_and_paths(f"{M}/out/main_newparca_21gen_s{s}/distilled.pq")) for s in range(3)],
    "pre":      [(f"main_prednaa_21gen_s{s}",
                  tau_and_paths(f"{M}/out/main_prednaa_21gen_s{s}/distilled.pq")) for s in range(3)],
}

doc = {
    "_description": "Per-generation doubling time and oriC path for 9 mass-gated glucose-minimal "
                    "lineages: 3 arms x 3 seeds x 21 generations.",
    "_source": "Derived from each run's distilled per-tick series -- ONE loader for every arm. "
               "tau = (last tick - first tick) of the followed agent, in minutes. Generations "
               "shorter than 25 min are the trailing stub and are dropped.",
    "_extracted": "2026-11-02",
    "arms": {k: [{"run": r, "per_generation": {str(g): v for g, v in sorted(d.items())}}
                 for r, d in v] for k, v in ARMS.items()},
}
out = sys.argv[1]
with open(out + ".tmp", "w") as f:
    json.dump(doc, f, indent=1, sort_keys=False)
os.replace(out + ".tmp", out)
n = sum(len(a["per_generation"]) for v in doc["arms"].values() for a in v)
print(f"wrote {out}  {os.path.getsize(out)} bytes  {n} generation rows")
for k, v in doc["arms"].items():
    print(f"  {k}: " + ", ".join(f"{a['run']}={len(a['per_generation'])}g" for a in v))
