"""OPM transmembrane footprints for key E. coli membrane proteins (m03 crowding input).

Method: query OPM for an E. coli entry, download the membrane-oriented PDB (DUM atoms mark the
bilayer), and compute each protein chain's cross-section as the convex-hull area of its heavy atoms
in a thin slab at the bilayer MIDPLANE (where only true TM segments sit, not interfacial loops).
The midplane hull fills a barrel lumen on purpose: for crowding it is the EXCLUDED membrane area
(lipids cannot occupy the protein's footprint incl. its pore). Per-chain = per-monomer footprint.

Honest caveats (disclosed, not hidden):
  - hull-fills-lumen over-reads a hollow barrel's protein area but is the right EXCLUDED area;
  - OPM name-matching can mis-hit (sensor ArcB vs efflux AcrB) or miss (LamB) -> curated search terms;
  - ligand/partner 'chains' add spurious values -> we report the spanning-chain spread + a
    low-confidence flag when chains disagree (CV>0.25); UniProt->chain mapping is the next refinement.
Per-protein footprints carry ~±30-50% uncertainty; adequate to test whether IM/OM crowding is ~25-40%.
"""
import urllib.request, json, numpy as np, time
from collections import defaultdict
from scipy.spatial import ConvexHull
SLAB=5.0
# curated E. coli membrane proteins: (label, membrane, opm_search_term)
TARGETS=[("OmpA","OM","OmpA"),("OmpF","OM","OmpF"),("OmpC","OM","OmpC"),("OmpX","OM","OmpX"),
         ("PhoE","OM","PhoE"),("LamB maltoporin","OM","maltoporin"),("TolC","OM","TolC"),
         ("BtuB","OM","BtuB cobalamin"),("FhuA","OM","FhuA"),("FepA","OM","FepA"),
         ("AcrB efflux","IM","multidrug efflux AcrB"),("GlpF aquaglyceroporin","IM","GlpF"),
         ("LacY permease","IM","lactose permease"),("MscS channel","IM","mechanosensitive small"),
         ("AqpZ aquaporin","IM","aquaporin Z"),("EmrE","IM","EmrE"),("F-ATPase c-ring","IM","ATP synthase c")]

def opm_ecoli(q):
    url=f"https://opm-back.cc.lehigh.edu/opm-backend/primary_structures?search={urllib.parse.quote(q)}&pageSize=40"
    d=json.load(urllib.request.urlopen(url,timeout=25))
    return [o for o in d.get("objects",[]) if o.get("species_name_cache")=="Escherichia coli"]
def oriented_pdb(p): return urllib.request.urlopen(f"https://opm-assets.storage.googleapis.com/pdb/{p}.pdb",timeout=30).read().decode("latin1")
def midplane_fps(pdb):
    by=defaultdict(list); dum=[]
    for ln in pdb.splitlines():
        if ln.startswith(("ATOM","HETATM")):
            res=ln[17:20].strip(); ch=ln[21]; el=ln[12:16].strip()
            try:x,y,z=float(ln[30:38]),float(ln[38:46]),float(ln[46:54])
            except ValueError:continue
            if res=="DUM":dum.append(z)
            elif el[:1]!="H" and res not in ("HOH","DOD"):by[ch].append((x,y,z))
    mid=(min(dum)+max(dum))/2 if dum else 0.0
    out={}
    for ch,at in by.items():
        a=np.array(at); sl=a[np.abs(a[:,2]-mid)<SLAB]
        if len(sl)<15:continue
        out[ch]=ConvexHull(sl[:,:2]).volume/100.0
    return out

rows=[]
for label,memb,term in TARGETS:
    try:
        hits=opm_ecoli(term)
        if not hits: rows.append({"label":label,"membrane":memb,"status":"no_ecoli_opm_entry"}); print(f"{label:24s} -- no E. coli OPM entry"); continue
        o=sorted(hits,key=lambda h:(len(h.get("uniprotcodes") or []),h.get("structure_subunits_count",9)))[0]
        fps=midplane_fps(oriented_pdb(o["pdbid"])); v=np.array(sorted(fps.values()))
        if len(v)==0: rows.append({"label":label,"membrane":memb,"status":"no_spanning_chain","pdbid":o["pdbid"]}); print(f"{label:24s} {o['pdbid']} no spanning chain"); continue
        # representative single-chain footprint = median; low-confidence if chains disagree
        fp=float(np.median(v)); cv=float(np.std(v)/np.mean(v)) if len(v)>1 else 0.0
        conf="low" if cv>0.25 else ("med" if len(v)==1 else "ok")
        rows.append({"label":label,"membrane":memb,"status":"ok","pdbid":o["pdbid"],
                     "opm_name":o["name"][:50],"thickness_A":o["thickness"],"n_spanning_chains":len(v),
                     "footprint_nm2_per_chain":round(fp,2),"chain_spread_cv":round(cv,2),"confidence":conf})
        print(f"{label:24s} {o['pdbid']} {memb} fp={fp:5.1f} nm^2/chain  chains={len(v)} cv={cv:.2f} [{conf}]")
        time.sleep(0.3)
    except Exception as e:
        rows.append({"label":label,"membrane":memb,"status":f"err:{type(e).__name__}"}); print(f"{label:24s} ERR {e}")
import os; os.makedirs("m03_out",exist_ok=True)
json.dump({"method":"OPM midplane convex-hull per-chain cross-section (excluded-area footprint)","slab_halfwidth_A":SLAB,
           "note":"per-protein ±30-50%; see script docstring for caveats","proteins":rows},
          open("m03_out/opm_footprints.json","w"),indent=2)
ok=[r for r in rows if r.get("status")=="ok"]
print(f"\n{len(ok)}/{len(TARGETS)} resolved; OM median {np.median([r['footprint_nm2_per_chain'] for r in ok if r['membrane']=='OM']):.1f} nm^2, "
      f"IM median {np.median([r['footprint_nm2_per_chain'] for r in ok if r['membrane']=='IM']):.1f} nm^2")
