#!/usr/bin/env python3
"""s04 (refined) + s05 + s06 over the s01 birth pack. Appends to structural_metrics.json."""
import json, sys, math
import numpy as np
from pathlib import Path
from collections import Counter
from scipy.spatial import cKDTree

SCR = Path("/private/tmp/claude-502/-Users-eranagmon-code/26ece8ca-3de6-4989-b582-2e8a485a0f4a/scratchpad/s01-packs/birth")
PACK = SCR / "s01-birth.pack.json"
META = SCR / "s01-birth.meta.json"
OUT = Path("/private/tmp/claude-502/-Users-eranagmon-code/26ece8ca-3de6-4989-b582-2e8a485a0f4a/scratchpad/structural_metrics.json")

d = json.loads(PACK.read_text())
ings = d["ingredients"]
id2name = {i["id"]: i["name"] for i in ings}
name2enc = {i["name"]: (i.get("shape", {}).get("enclosing_radius") or 0.0) for i in ings}
cyto = next(c for c in d["compartments"] if c["name"] == "cytoplasm")
cell = next(c for c in d["compartments"] if c["name"] == "cell")

def capsule_vol(c):
    L = np.linalg.norm(np.array(c["b"]) - np.array(c["a"])); r = c["radius"]
    return math.pi*r*r*L + 4/3*math.pi*r**3
def capsule_surf(c):
    L = np.linalg.norm(np.array(c["b"]) - np.array(c["a"])); r = c["radius"]
    return 2*math.pi*r*L + 4*math.pi*r*r
cyto_vol = capsule_vol(cyto); im_surf = capsule_surf(cyto)
A3_PER_FL = 1e12

pl = d["placements"]; N = len(pl)
pos = np.empty((N,3), np.float32); ing_id = np.empty(N, np.int32)
for k,p in enumerate(pl):
    pos[k]=p["position"]; ing_id[k]=p["ingredient"]
del d, pl
names = np.array([id2name.get(int(i),"?") for i in ing_id], dtype=object)
enc = np.array([name2enc.get(nm,0.0) for nm in names], dtype=np.float32)
meta = json.loads(META.read_text())
mcat = {n:v.get("category") for n,v in meta.get("ingredients",{}).items() if isinstance(v,dict)}
cat = np.array([mcat.get(nm,"?") for nm in names], dtype=object)

results = json.loads(OUT.read_text()) if OUT.exists() else {}

# cytoplasm capsule test (point inside?)
ca = np.array(cyto["a"]); cb = np.array(cyto["b"]); cr = cyto["radius"]
axis = (cb-ca); axlen = np.linalg.norm(axis); axis_u = axis/axlen
def in_cyto(P):
    rel = P - ca
    t = np.clip(rel @ axis_u, 0, axlen)
    closest = ca + np.outer(t, axis_u)
    return np.linalg.norm(P - closest, axis=1) <= cr

# =============== s04 refined: nucleoid vs cytoplasm ribosome density ===============
ribo70 = names == "70S_ribosome"
dna_mask = names == "dna_segment"   # the chromosome (not RNA)
r70 = pos[ribo70]; dnap = pos[dna_mask]
# Define nucleoid occupancy on a fine grid, dilate, then compare ribosome density
# inside nucleoid voxels vs cytoplasm-outside-nucleoid voxels.
for nb in (48, 64):
    lo = pos.min(0); hi = pos.max(0); span = (hi-lo)+1e-6
    def idx(a): return ((a-lo)/span*nb).astype(int).clip(0,nb-1)
    di = idx(dnap); ri = idx(r70)
    Hd = np.zeros((nb,nb,nb)); Hr = np.zeros((nb,nb,nb))
    np.add.at(Hd,(di[:,0],di[:,1],di[:,2]),1.0)
    np.add.at(Hr,(ri[:,0],ri[:,1],ri[:,2]),1.0)
    # voxel centers inside cytoplasm
    xs = lo[0]+(np.arange(nb)+0.5)/nb*span[0]
    ys = lo[1]+(np.arange(nb)+0.5)/nb*span[1]
    zs = lo[2]+(np.arange(nb)+0.5)/nb*span[2]
    gx,gy,gz = np.meshgrid(xs,ys,zs,indexing="ij")
    centers = np.stack([gx.ravel(),gy.ravel(),gz.ravel()],1)
    incyto = in_cyto(centers).reshape(nb,nb,nb)
    nucleoid = (Hd > 0) & incyto          # voxels containing chromosome
    cyto_only = (~nucleoid) & incyto      # cytoplasm voxels without chromosome
    vox_vol = (span[0]/nb)*(span[1]/nb)*(span[2]/nb)/A3_PER_FL  # µm^3
    dens_nuc = Hr[nucleoid].sum()/(nucleoid.sum()*vox_vol) if nucleoid.sum() else float("nan")
    dens_out = Hr[cyto_only].sum()/(cyto_only.sum()*vox_vol) if cyto_only.sum() else float("nan")
    excl = dens_out/dens_nuc if dens_nuc else float("nan")
    # correlation at this scale across cytoplasm voxels
    dv = Hd[incyto]; rv = Hr[incyto]
    corr = float(np.corrcoef(dv,rv)[0,1]) if dv.std()>0 and rv.std()>0 else float("nan")
    results.setdefault("s04_nucleoid_exclusion_refined", {})[f"grid{nb}"] = {
        "voxel_edge_A": round(float(span.max()/nb),0),
        "nucleoid_voxels": int(nucleoid.sum()), "cyto_only_voxels": int(cyto_only.sum()),
        "ribo_density_in_nucleoid_per_um3": round(float(dens_nuc),0),
        "ribo_density_outside_nucleoid_per_um3": round(float(dens_out),0),
        "exclusion_ratio_out_over_in": round(float(excl),3),
        "dna_ribo_corr": round(corr,3),
    }
print("s04 refined done", file=sys.stderr)

# =============== s05: membrane surface budget + landmarks ===============
# Membrane PROTEINS: the pipeline 'membrane' stage include-list (EG*/CPLX* monomers),
# excluding the lipids (lipid_*). Category 'Envelope'/'Inner membrane' minus lipids.
lipid = np.array([nm.startswith("lipid_") for nm in names])
memb_prot = (cat == "Envelope") & (~lipid)
# cross-sectional area per protein ~ pi * (enc_radius)^2 (enclosing radius as proxy)
area_per = math.pi * (enc[memb_prot].astype(np.float64)**2)
memb_area_A2 = float(area_per.sum())
budget = memb_area_A2 / im_surf
# Only ~half the membrane proteins sit in the INNER membrane; report both bounds.
results["s05_surface_budget"] = {
    "n_membrane_proteins": int(memb_prot.sum()),
    "membrane_protein_xsection_A2": round(memb_area_A2,1),
    "inner_membrane_surface_A2": round(im_surf,1),
    "inner_membrane_surface_um2": round(im_surf/1e8,3),
    "area_occupancy_fraction_vs_IM": round(budget,3),
    "note": "enclosing-radius disk is an UPPER-BOUND cross-section (proxy > true footprint)",
}
# landmarks
land = {}
for nm_sub, label in [("replisome","replisome"),("dnaa","DnaA"),("ftsz","FtsZ/divisome"),
                      ("terminus","terminus"),("ori","oriC")]:
    m = np.array([nm_sub in nm.lower() for nm in names])
    if m.any():
        p = pos[m]; land[label] = {"n": int(m.sum()),
            "mean_x_A": round(float(p[:,0].mean()),0),
            "mean_radial_A": round(float(np.sqrt(p[:,1]**2+p[:,2]**2).mean()),0)}
# Replication category placements (n=5 seen)
repl = cat == "Replication"
if repl.any():
    p = pos[repl]; land["replication_category"] = {"n": int(repl.sum()),
        "names": list(Counter(names[repl].tolist()).keys()),
        "mean_x_A": round(float(p[:,0].mean()),0),
        "mean_radial_A": round(float(np.sqrt(p[:,1]**2+p[:,2]**2).mean()),0)}
results["s05_landmarks"] = land
print("s05 done", file=sys.stderr)

# =============== s06: free-volume / pore-size -> diffusion ===============
# Monte-Carlo probe: sample random points in cytoplasm; distance to nearest molecule
# CENTER minus that molecule's enclosing radius = clearance to nearest surface.
# free-volume fraction = fraction of probes outside all molecule proxies.
rng = np.random.default_rng(0)
ns = 200_000
# sample in cytoplasm bbox then reject outside capsule
samp = rng.uniform(ca - cr, cb + cr, size=(ns*2,3)).astype(np.float32)
samp = samp[in_cyto(samp)][:ns]
tree = cKDTree(pos)
# nearest molecule center distance
dist, nn = tree.query(samp, k=1, workers=-1)
nn_enc = enc[nn]
clearance = dist - nn_enc          # >0 = in void, <0 = inside a proxy
free_frac = float((clearance > 0).mean())
# pore radius proxy for void points: clearance to nearest surface (radius of empty gap)
void = clearance[clearance > 0]
pore = {
    "free_volume_fraction": round(free_frac,3),
    "occupied_fraction": round(1-free_frac,3),
    "pore_radius_A_median": round(float(np.median(void)),1) if void.size else None,
    "pore_radius_A_p90": round(float(np.quantile(void,0.9)),1) if void.size else None,
    "n_probes": int(samp.shape[0]),
}
# Diffusion: free-volume / obstruction estimate D/D0.
# Simple accessible-volume model: D/D0 ~ free_frac (very rough); and a tortuosity-aware
# bound. Report D/D0 ~ free_frac and note measured macromolecule D/D0 in E. coli
# cytoplasm is ~0.05-0.25 for proteins (crowding), higher for small metabolites.
pore["Drel_free_volume_estimate"] = round(free_frac,3)
pore["measured_Drel_band_small_metabolite"] = [0.4, 0.7]
pore["measured_Drel_band_protein"] = [0.05, 0.25]
results["s06_free_volume_diffusion"] = pore
print("s06 done", file=sys.stderr)

OUT.write_text(json.dumps(results, indent=2))
print(json.dumps({k:results[k] for k in ("s04_nucleoid_exclusion_refined","s05_surface_budget","s05_landmarks","s06_free_volume_diffusion")}, indent=2))
print(f"\nwrote {OUT}")
