"""m03: membrane-protein copy numbers (IM/OM) from the birth snapshot, + totals to scope crowding."""
import numpy as np, pickle, json
st=np.load("v2ecoli/structural/data/v2ecoli_state.npz")
ids=[str(x) for x in st["ids"]]; cnts=[int(c) for c in st["counts"]]
def tag(i): return i[i.rfind("[")+1:-1] if i.endswith("]") and "[" in i else "c"
def base(i): return i[:i.rfind("[")] if i.endswith("]") and "[" in i else i
im={}; om={}
for i,c in zip(ids,cnts):
    t=tag(i)
    if c<=0: continue
    if t=="i": im[base(i)]=im.get(base(i),0)+c
    elif t=="o": om[base(i)]=om.get(base(i),0)+c
def summarize(d,label):
    tot=sum(d.values()); items=sorted(d.items(),key=lambda kv:-kv[1])
    print(f"\n=== {label}: {len(d)} species, total copies {tot:,} ===")
    top=items[:20]
    cum=0
    for k,v in top:
        cum+=v; print(f"  {v:>7,}  {k[:42]:42s}  (cum {100*cum/tot:4.1f}%)")
    # how many species cover 90% of the copy mass?
    c=0; n=0
    for k,v in items:
        c+=v; n+=1
        if c>=0.9*tot: break
    print(f"  -> {n} species cover 90% of copies")
    return items
im_items=summarize(im,"INNER MEMBRANE [i]")
om_items=summarize(om,"OUTER MEMBRANE [o]")
json.dump({"im":im,"om":om},open("/private/tmp/claude-502/s/602797145044/scratchpad/m03_out/membrane_counts.json","w"))
