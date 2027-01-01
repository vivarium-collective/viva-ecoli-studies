"""m03 crowding (monomer-level): expand every IM/OM species to monomers via sim_data get_monomers,
footprint each monomer (curated OPM > UniProt-TM estimate > 0 peripheral), sum area / membrane area."""
import json, pickle, sys, ast, re, importlib.util, urllib.request, urllib.parse, time
from pathlib import Path
import numpy as np
sys.path.insert(0,".")
S="/private/tmp/claude-502/s/602797145044/scratchpad/m03_out"
IM_AREA,OM_AREA=4.88e6,5.66e6
CUR_BY_KW={"ompa":4.9,"ompf":12.7,"ompc":13.1,"ompx":4.0,"phoe":12.7,"lamb":14.7,"maltoporin":14.7,
           "tolc":5.0,"btub":8.0,"fhua":9.4,"fepa":9.0,"acrb":14.1,"lacy":14.3,"glpf":7.7,"mscs":2.1,
           "aqpz":8.5,"emre":5.1,"ompt":6.5}
mc=json.load(open(f"{S}/membrane_counts.json"))
sd=pickle.load(open("out/cache/simData.cPickle","rb")); cx=sd.process.complexation
# flat maps for id->name + uniprot
FLAT=Path(importlib.util.find_spec("reconstruction.ecoli.flat").submodule_search_locations[0])
def ltsv(n):
    rows=[];h=None
    for line in open(FLAT/n):
        if line.startswith("#"):continue
        c=[x.strip().strip('"') for x in line.rstrip("\n").split("\t")]
        if h is None:h=c;continue
        if len(c)==len(h):rows.append(dict(zip(h,c)))
    return rows
prot={r["id"]:r.get("common_name",r["id"]) for r in ltsv("proteins.tsv")}
genes={r["id"]:r for r in ltsv("genes.tsv")}
umap=json.load(open("v2ecoli/structural/data/uniprot_map.json"))
def bnum(g):
    x=genes.get(g)
    if not x:return None
    try:syn=ast.literal_eval(x.get("synonyms","[]"))
    except Exception:syn=[]
    return next((s for s in syn if re.match(r"^b\d{4}$",s)),None)
def uni(mid):
    g=mid[:-len("-MONOMER")] if mid.endswith("-MONOMER") else mid
    b=bnum(g); return umap["by_bnumber"].get(b) if b else umap["by_gene"].get(g.lower())
def expand(base,tag):
    for t in (tag,"[c]","[i]","[o]",""):
        try:
            m=cx.get_monomers(base+t); subs=list(zip([s.split("[")[0] for s in m["subunitIds"]],[float(x) for x in m["subunitStoich"]]))
            if subs and not (len(subs)==1 and subs[0][0]==base): return subs
            if subs: return subs
        except Exception: continue
    return [(base,1.0)]
# accumulate monomer effective counts per membrane
mono_counts={"im":{},"om":{}}
for memb,tag in (("im","[i]"),("om","[o]")):
    for base,c in mc[memb].items():
        for sub,st in expand(base,tag):
            mono_counts[memb][sub]=mono_counts[memb].get(sub,0)+c*st
# fetch topology for all distinct monomer uniprots
accs=set()
m2u={}
for memb in ("im","om"):
    for mid in mono_counts[memb]:
        a=uni(mid); m2u[mid]=a
        if a: accs.add(a)
accs=list(accs); topo={}
for i in range(0,len(accs),80):
    ch=accs[i:i+80]; q=" OR ".join(f"accession:{a}" for a in ch)
    url="https://rest.uniprot.org/uniprotkb/stream?"+urllib.parse.urlencode({"query":q,"fields":"accession,ft_transmem,keyword","format":"json"})
    for r in json.load(urllib.request.urlopen(url,timeout=90)).get("results",[]):
        nh=nb=0
        for f in r.get("features",[]):
            if f.get("type")=="Transmembrane":
                if "beta" in (f.get("description") or "").lower():nb+=1
                else:nh+=1
        kw=[k.get("name","") for k in r.get("keywords",[])]
        topo[r["primaryAccession"]]={"h":nh,"b":nb,"barrel":nb>0 or "Porin" in kw}
    time.sleep(0.3)
def fp(mid):
    nm=(prot.get(mid,"") or "").lower()
    for kw,f in CUR_BY_KW.items():
        if kw in nm: return f,"curated"
    a=m2u.get(mid); t=topo.get(a)
    if t:
        if t["b"]>0: return round(0.6*t["b"],1),"barrel"
        if t["barrel"]: return 9.0,"barrel-kw"
        if t["h"]>0: return round(1.4*t["h"],1),"helix"
    return 0.0,"peripheral"
res={}
for memb,area in (("im",IM_AREA),("om",OM_AREA)):
    tot=0.0; integ=0.0; allc=0.0; contribs=[]
    for mid,c in mono_counts[memb].items():
        f,src=fp(mid); allc+=c
        if f>0: integ+=c
        tot+=c*f
        if f>0: contribs.append((c*f,prot.get(mid,mid)[:32],c,f,src))
    res[memb]={"membrane_area_um2":area/1e6,"protein_area_um2":round(tot/1e6,3),"crowding_pct":round(100*tot/area,1),
               "integral_monomer_frac":round(integ/allc,3) if allc else 0}
    print(f"\n=== {memb.upper()}: crowding {100*tot/area:.1f}%  (protein {tot/1e6:.2f}/{area/1e6:.2f} um^2; integral monomers {100*integ/allc:.0f}%) ===")
    for a,nm,c,f,src in sorted(contribs,reverse=True)[:9]:
        print(f"    {a/1e6:.3f} um^2  {nm:32s} {c:>8,.0f}x{f:5.1f} [{src}]")
json.dump(res,open(f"{S}/crowding.json","w"),indent=2)
print("\nMEASURED E. coli membrane protein area fraction ~25-40%.")
