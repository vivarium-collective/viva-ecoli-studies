#!/usr/bin/env python3
"""Unified structural analysis over the s01 birth pack for s03-s06.

Loads the pack ONCE into numpy arrays (positions, ingredient ids, compartments),
joins meta categories, then computes per-study metrics. Writes a metrics JSON.
"""
import json, sys, math
import numpy as np
from pathlib import Path
from collections import Counter, defaultdict

SCR = Path("/private/tmp/claude-502/-Users-eranagmon-code/26ece8ca-3de6-4989-b582-2e8a485a0f4a/scratchpad/s01-packs/birth")
PACK = SCR / "s01-birth.pack.json"
META = SCR / "s01-birth.meta.json"
OUT = Path("/private/tmp/claude-502/-Users-eranagmon-code/26ece8ca-3de6-4989-b582-2e8a485a0f4a/scratchpad/structural_metrics.json")

print("loading pack...", file=sys.stderr)
d = json.loads(PACK.read_text())
ings = d["ingredients"]
id2name = {i["id"]: i["name"] for i in ings}
name2enc = {i["name"]: i.get("shape", {}).get("enclosing_radius") for i in ings}
compartments = {c["id"]: c for c in d["compartments"]}
# cytoplasm + cell capsule geometry
cyto = next(c for c in d["compartments"] if c["name"] == "cytoplasm")
cell = next(c for c in d["compartments"] if c["name"] == "cell")

def capsule_vol_A3(c):
    a = np.array(c["a"]); b = np.array(c["b"]); r = c["radius"]
    L = np.linalg.norm(b - a)  # cylinder length between hemisphere centers
    return math.pi * r**2 * L + (4/3) * math.pi * r**3
def capsule_surface_A2(c):
    a = np.array(c["a"]); b = np.array(c["b"]); r = c["radius"]
    L = np.linalg.norm(b - a)
    return 2 * math.pi * r * L + 4 * math.pi * r**2

cyto_vol_A3 = capsule_vol_A3(cyto); cell_vol_A3 = capsule_vol_A3(cell)
im_surface_A2 = capsule_surface_A2(cyto)  # inner membrane ~ cytoplasm capsule
A3_PER_FL = 1e7  # 1 fL = 1e-15 L = 1 µm^3 = (1e4 Å)^3 = 1e12 Å^3 ... check below
# 1 µm = 1e4 Å; 1 µm^3 = 1e12 Å^3; 1 fL = 1 µm^3 => 1 fL = 1e12 Å^3
A3_PER_FL = 1e12
print(f"cytoplasm vol = {cyto_vol_A3/A3_PER_FL:.3f} fL, cell vol = {cell_vol_A3/A3_PER_FL:.3f} fL", file=sys.stderr)
print(f"inner-membrane surface = {im_surface_A2:.3e} Å^2 = {im_surface_A2/1e8:.3f} µm^2", file=sys.stderr)

# placements -> numpy
pl = d["placements"]
N = len(pl)
pos = np.empty((N, 3), dtype=np.float32)
ing_id = np.empty(N, dtype=np.int32)
comp = np.full(N, -1, dtype=np.int16)
for k, p in enumerate(pl):
    pos[k] = p["position"]
    ing_id[k] = p["ingredient"]
    c = p.get("compartment")
    if c is not None:
        comp[k] = c
del d, pl  # free the big JSON
print(f"{N:,} placements loaded", file=sys.stderr)

# meta categories
meta = json.loads(META.read_text())
mcat = {n: v.get("category") for n, v in meta.get("ingredients", {}).items() if isinstance(v, dict)}

# name per placement
names = np.array([id2name.get(int(i), "?") for i in ing_id], dtype=object)

# ingredient-name counts
name_counts = Counter(names.tolist())
cat_counts = Counter()
for n, c in name_counts.items():
    cat_counts[mcat.get(n, "?")] += c
print("categories (by placement):", dict(cat_counts), file=sys.stderr)

results = {}

# ---------- helpers ----------
def mask_names(substrs):
    s = [x.lower() for x in substrs]
    return np.array([any(t in nm.lower() for t in s) for nm in names])

# ribosome placements: 70S (active). Subunits 30S/50S are free pools.
ribo70 = names == "70S_ribosome"
ribo_sub = (names == "30S_subunit") | (names == "50S_subunit")
print("70S:", int(ribo70.sum()), "free 30S/50S:", int(ribo_sub.sum()), file=sys.stderr)

# chromosome/DNA placements
dna_mask = mask_names(["dna", "chromo", "nucleoid", "bna", "segment", "strand"])
dna_names = Counter(names[dna_mask].tolist())
print("DNA-ish names:", dict(list(dna_names.items())[:15]), "total", int(dna_mask.sum()), file=sys.stderr)

# ================= s03: ribosome number density =================
n70 = int(ribo70.sum())
cyto_vol_um3 = cyto_vol_A3 / A3_PER_FL  # fL == µm^3
dens_per_um3 = n70 / cyto_vol_um3
# concentration in µM: n / (NA * V_L); V_L = cyto_vol_fL * 1e-15
NA = 6.022e23
conc_uM = n70 / (NA * cyto_vol_um3 * 1e-15) * 1e6
results["s03_ribosome_density"] = {
    "n_active_70S": n70,
    "cytoplasm_vol_um3": round(cyto_vol_um3, 4),
    "number_density_per_um3": round(dens_per_um3, 1),
    "concentration_uM": round(conc_uM, 2),
    # literature: active (translating) 70S in a slow/med-growth E. coli newborn
    # ~ 10k-20k; total ribosomes ~15k-70k growth-dependent. cryo-ET number density
    # ~ 2000-4000 ribosomes/µm^3 (Ortiz 2006 Spiroplasma ~ , E. coli ~ few thousand/µm^3).
    "cryoet_band_per_um3": [1500, 4500],
}

# ================= s04: nucleoid-ribosome exclusion =================
# DNA centroid axis = x (cell long axis). Compare ribosome vs DNA spatial distributions.
if dna_mask.sum() > 100 and n70 > 100:
    dna_pos = pos[dna_mask]; r70 = pos[ribo70]
    # radial coordinate from long (x) axis: sqrt(y^2+z^2)
    def radial(a): return np.sqrt(a[:,1]**2 + a[:,2]**2)
    # local DNA density around each ribosome vs around random cytoplasm points:
    # grid the cytoplasm, count DNA and ribosomes per cell, test anti-correlation.
    nb = 24
    lo = pos.min(0); hi = pos.max(0)
    def hist3d(a):
        idx = ((a - lo) / (hi - lo + 1e-6) * nb).astype(int).clip(0, nb-1)
        H = np.zeros((nb, nb, nb), dtype=np.float64)
        np.add.at(H, (idx[:,0], idx[:,1], idx[:,2]), 1.0)
        return H
    Hd = hist3d(dna_pos); Hr = hist3d(r70)
    # only cells inside cytoplasm (both can be nonzero): use cells where either present
    occ = (Hd + Hr) > 0
    dvec = Hd[occ]; rvec = Hr[occ]
    # Pearson corr between DNA density and ribosome density across occupied cells
    if dvec.std() > 0 and rvec.std() > 0:
        corr = float(np.corrcoef(dvec, rvec)[0,1])
    else:
        corr = float("nan")
    # exclusion ratio: ribosome density in DNA-rich (top-quartile DNA) vs DNA-poor cells
    q = np.quantile(dvec, 0.75)
    rich = rvec[dvec >= q].mean() if (dvec>=q).any() else float("nan")
    poor = rvec[dvec < q].mean() if (dvec<q).any() else float("nan")
    excl_ratio = float(poor / rich) if rich and not math.isnan(rich) and rich>0 else float("nan")
    results["s04_nucleoid_exclusion"] = {
        "grid": nb,
        "dna_ribo_density_corr": round(corr, 3),
        "ribo_density_dna_poor": round(float(poor), 2),
        "ribo_density_dna_rich": round(float(rich), 2),
        "exclusion_ratio_poor_over_rich": round(excl_ratio, 2) if not math.isnan(excl_ratio) else None,
        "n_dna": int(dna_mask.sum()), "n_70S": n70,
    }
else:
    results["s04_nucleoid_exclusion"] = {"error": "insufficient DNA or ribosome placements",
                                         "n_dna": int(dna_mask.sum()), "n_70S": n70}

Path(OUT).write_text(json.dumps(results, indent=2))
print("\n=== RESULTS (s03,s04) ===")
print(json.dumps(results, indent=2))
print(f"\nwrote {OUT}")
