#!/usr/bin/env python
"""mcs-07 carbon-quality ladder on ecoli-core with ParCa-ADAPTED caches.

For each condition (acetate/succinate/glucose/with_aa) build ecoli_baseline from
its OWN adapted cache + pinned media, warm past the initial transient, and measure
mean ribosome_conc (listeners.growth_limits.ribosome_conc, uM) and mean specific
growth rate (listeners.mass.instantaneous_growth_rate, 1/s -> 1/h). Tests the
Scott-Hwa C-line: ribosome fraction rises with growth rate across carbon quality.
"""
import json, os, sys
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from metabolism_probe import _agent_listeners, _q

CONDS = [
    ("acetate",   "cond_acetate_seed00",   "minimal_acetate"),
    ("succinate", "cond_succinate_seed00",  "minimal_succinate"),
    ("glucose",   "cond_basal_seed00",      "minimal"),
    ("with_aa",   "cond_with_aa_seed00",    "minimal_plus_amino_acids"),
]
CACHE_ROOT = sys.argv[1]
MIN = float(sys.argv[2]) if len(sys.argv) > 2 else 20.0
BURN = float(sys.argv[3]) if len(sys.argv) > 3 else 8.0
STEP = 10.0

rows = []
for name, cdir, media in CONDS:
    from viva_ecoli_core.composites._helpers import set_null_emitter_override
    set_null_emitter_override(True)
    from viva_ecoli_core import build_composite
    comp = build_composite("ecoli_baseline", cache_dir=os.path.join(CACHE_ROOT, cdir),
                           media=media, seed=0)
    rib, gr = [], []
    t = 0.0
    for _ in range(int(MIN * 60 / STEP)):
        try:
            comp.update({}, STEP)
        except Exception:
            t += STEP; continue
        t += STEP
        L = _agent_listeners(comp.state)
        if t / 60 >= BURN:
            r = _q(L.get("growth_limits", {}).get("ribosome_conc", 0.0))
            g = _q(L.get("mass", {}).get("instantaneous_growth_rate", 0.0)) * 3600
            if r > 0:
                rib.append(r)
            if g > 0:
                gr.append(g)
    row = {"condition": name, "media": media,
           "ribosome_conc_uM": float(np.mean(rib)) if rib else None,
           "growth_per_h": float(np.mean(gr)) if gr else None, "n": len(rib)}
    rows.append(row)
    print(f"{name:<10} media={media:<24} growth={row['growth_per_h'] and round(row['growth_per_h'],3)}  "
          f"ribosome_conc={row['ribosome_conc_uM'] and round(row['ribosome_conc_uM'],2)}  n={row['n']}", flush=True)

# monotonicity check (ribosome rises with growth across the ladder, ascending growth)
ordered = sorted([r for r in rows if r["growth_per_h"] and r["ribosome_conc_uM"]], key=lambda r: r["growth_per_h"])
ribs = [r["ribosome_conc_uM"] for r in ordered]
mono = all(ribs[i] <= ribs[i+1] for i in range(len(ribs)-1))
print("ascending-growth ribosome sequence:", [round(x,2) for x in ribs], "monotonic_rise:", mono)
json.dump({"ladder": rows, "monotonic_rise": mono,
           "ascending_growth_order": [r["condition"] for r in ordered]},
          open(os.path.join(HERE, "ladder_result.json"), "w"), indent=2)
print("WROTE ladder_result.json")
