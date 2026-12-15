#!/usr/bin/env python3
"""s05 recompute: membrane surface budget with realistic class footprints + IM/OM split."""
import json, math
import numpy as np
from pathlib import Path
from collections import Counter
SCR=Path("/private/tmp/claude-502/-Users-eranagmon-code/26ece8ca-3de6-4989-b582-2e8a485a0f4a/scratchpad/s01-packs/birth")
OUT=Path("/private/tmp/claude-502/-Users-eranagmon-code/26ece8ca-3de6-4989-b582-2e8a485a0f4a/scratchpad/structural_metrics.json")
d=json.loads((SCR/"s01-birth.pack.json").read_text())
id2name={i["id"]:i["name"] for i in d["ingredients"]}
meta=json.loads((SCR/"s01-birth.meta.json").read_text())
disp={n:v.get("display_name","") for n,v in meta["ingredients"].items() if isinstance(v,dict)}
mcat={n:v.get("category") for n,v in meta["ingredients"].items() if isinstance(v,dict)}
cnt=Counter(id2name[p["ingredient"]] for p in d["placements"])
cell=next(c for c in d["compartments"] if c["name"]=="cell")
cyto=next(c for c in d["compartments"] if c["name"]=="cytoplasm")
def surf(c):
    L=np.linalg.norm(np.array(c["b"])-np.array(c["a"])); r=c["radius"]
    return 2*math.pi*r*L+4*math.pi*r*r
om_area=surf(cell); im_area=surf(cyto)  # Å^2 ; OM ~ cell capsule, IM ~ cytoplasm capsule

# literature membrane footprints (nm^2 -> Å^2 via x100), by protein class keyword
NM2=100.0
def footprint_A2(name):
    dn=disp.get(name,"").lower()
    if "lipoprotein" in dn or "murein" in dn or name=="EG10544-MONOMER": return 1.5*NM2   # Lpp/Pal/SlyB small anchor
    if "fimbria" in dn or "pilin" in dn or "flagell" in dn: return 0.0                    # external appendage, not membrane area
    if "porin" in dn: return 8.0*NM2                                                      # trimeric β-barrel pore
    if "assembly" in dn or "transport system" in dn or "secretion" in dn or "channel" in dn: return 18.0*NM2  # BAM/LptD/TolC/Sec
    if "transporter" in dn or "abc" in dn: return 10.0*NM2
    if "outer membrane protein" in dn: return 4.0*NM2                                      # OmpA/OmpX β-barrel
    if "membrane" in dn: return 6.0*NM2
    return 5.0*NM2  # default membrane protein

# classify OM vs IM by display name
def is_om(name):
    dn=disp.get(name,"").lower()
    return ("outer membrane" in dn or "murein" in dn or "lipoprotein" in dn or "porin" in dn
            or "lps" in dn or "lipopolysaccharide" in dn or "fimbria" in dn)
def is_im(name):
    dn=disp.get(name,"").lower()
    return ("inner membrane" in dn or "sec" in dn and "secretion" in dn or "tat" in dn
            or "atp synth" in dn or "nadh" in dn or "cytochrome" in dn)

env=[(n,c) for n,c in cnt.items() if mcat.get(n)=="Envelope" and not n.startswith("lipid_")]
om_tot=im_tot=other_tot=0.0; by=[]
for n,c in env:
    fp=footprint_A2(n); a=fp*c
    loc="OM" if is_om(n) else ("IM" if is_im(n) else "other")
    if loc=="OM": om_tot+=a
    elif loc=="IM": im_tot+=a
    else: other_tot+=a
    by.append((disp.get(n,n),c,fp/NM2,loc,a))
by.sort(key=lambda x:-x[4])

res=json.loads(OUT.read_text())
res["s05_surface_budget"]={
  "method":"class-based literature footprints (nm^2): Lpp/lipoprotein 1.5, OM β-barrel 4, porin 8, transporter 10, assembly/channel 18; fimbriae 0 (external)",
  "om_area_um2":round(om_area/1e8,3),"im_area_um2":round(im_area/1e8,3),
  "om_protein_area_um2":round(om_tot/1e8,4),"im_protein_area_um2":round(im_tot/1e8,4),
  "om_occupancy_fraction":round(om_tot/om_area,3),
  "im_occupancy_fraction":round(im_tot/im_area,4),
  "n_envelope_proteins":int(sum(c for _,c in env)),
  "dominant": [{"name":nm,"count":c,"footprint_nm2":fp,"loc":loc,"area_um2":round(a/1e8,4)} for nm,c,fp,loc,a in by[:8]],
  "measured_OM_protein_area_fraction":[0.4,0.6],
}
# IM proteome presence check
im_present=[(disp.get(n,n),c) for n,c in cnt.items() if is_im(n)]
res["s05_surface_budget"]["im_proteome_placed"]=[{"name":nm,"count":c} for nm,c in sorted(im_present,key=lambda x:-x[1])[:10]]
OUT.write_text(json.dumps(res,indent=2))
import pprint; pprint.pp(res["s05_surface_budget"])
