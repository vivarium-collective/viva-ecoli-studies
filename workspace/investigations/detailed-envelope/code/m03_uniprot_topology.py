"""Fetch UniProt transmembrane topology for the abundant IM/OM proteins -> integral vs peripheral,
TM-segment count, barrel vs helical. The integral filter that m03 crowding requires."""
import json, urllib.request, urllib.parse, time
mn=json.load(open("m03_out/membrane_named.json"))
# collect accessions covering most copy mass per membrane
def abundant(memb, frac):
    items=sorted(mn[memb].items(), key=lambda kv:-kv[1]["count"])
    tot=sum(v["count"] for _,v in items); acc2ids={}; cum=0
    for mid,v in items:
        cum+=v["count"]
        a=v.get("uniprot")
        if a: acc2ids.setdefault(a,[]).append((mid,v["count"],v["name"]))
        if cum>=frac*tot: break
    return acc2ids
accs={}
for memb,frac in (("om",0.97),("im",0.80)):
    for a,v in abundant(memb,frac).items(): accs.setdefault(a,set()).add(memb)
acc_list=list(accs); print(f"{len(acc_list)} accessions to fetch")
# batch-fetch TM topology from UniProt REST stream
topo={}
B=80
for i in range(0,len(acc_list),B):
    chunk=acc_list[i:i+B]
    q=" OR ".join(f"accession:{a}" for a in chunk)
    url="https://rest.uniprot.org/uniprotkb/stream?"+urllib.parse.urlencode(
        {"query":q,"fields":"accession,ft_transmem,cc_subcellular_location,keyword","format":"json"})
    d=json.load(urllib.request.urlopen(url,timeout=60))
    for r in d.get("results",[]):
        acc=r["primaryAccession"]; nt_h=nt_b=0
        for f in r.get("features",[]):
            if f.get("type")=="Transmembrane":
                desc=(f.get("description") or "").lower()
                if "beta" in desc: nt_b+=1
                else: nt_h+=1
        kws=[k.get("name","") for k in r.get("keywords",[])]
        topo[acc]={"n_tm_helix":nt_h,"n_tm_beta":nt_b,
                   "barrel":nt_b>0 or "Porin" in kws or "Transmembrane beta strand" in kws,
                   "integral":(nt_h+nt_b)>0}
    time.sleep(0.4)
json.dump(topo,open("m03_out/uniprot_topology.json","w"),indent=1)
# summary
integ=[a for a,t in topo.items() if t["integral"]]
barrel=[a for a,t in topo.items() if t["barrel"]]
print(f"fetched {len(topo)}; integral {len(integ)}, barrel {len(barrel)}, peripheral {len(topo)-len(integ)}")
# show classification of the top OM + IM accessions
for memb in ("om","im"):
    items=sorted(mn[memb].items(),key=lambda kv:-kv[1]["count"])[:12]
    print(f"\n{memb.upper()}:")
    for mid,v in items:
        a=v.get("uniprot"); t=topo.get(a,{})
        cls=("BARREL" if t.get("barrel") else "helix" if t.get("integral") else "PERIPHERAL/none") if t else "no-uniprot"
        print(f"  {v['count']:>7,}  {v['name'][:34]:34s} {a}  TMh={t.get('n_tm_helix','?')} TMb={t.get('n_tm_beta','?')} -> {cls}")
