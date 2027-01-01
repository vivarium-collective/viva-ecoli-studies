import sys, json, ast, importlib.util, re
from pathlib import Path
sys.path.insert(0,".")
FLAT=Path(importlib.util.find_spec("reconstruction.ecoli.flat").submodule_search_locations[0])
def load_tsv(name):
    rows=[];hdr=None
    for line in open(FLAT/name):
        if line.startswith("#"):continue
        c=[x.strip().strip('"') for x in line.rstrip("\n").split("\t")]
        if hdr is None:hdr=c;continue
        if len(c)==len(hdr):rows.append(dict(zip(hdr,c)))
    return rows
prot={r["id"]:r.get("common_name",r["id"]) for r in load_tsv("proteins.tsv")}
genes={r["id"]:r for r in load_tsv("genes.tsv")}
umap=json.load(open("v2ecoli/structural/data/uniprot_map.json"))
def bnum(gene_id):
    g=genes.get(gene_id)
    if not g:return None
    try:syn=ast.literal_eval(g.get("synonyms","[]"))
    except Exception:syn=[]
    for s in syn:
        if re.match(r"^b\d{4}$",s):return s
    return None
def uni(mid):
    gene=mid[:-len("-MONOMER")] if mid.endswith("-MONOMER") else mid
    b=bnum(gene); acc=umap["by_bnumber"].get(b) if b else None
    if not acc:
        nm=prot.get(mid,"")
        acc=umap["by_gene"].get(gene.lower())
    return acc
mc=json.load(open("/private/tmp/claude-502/s/602797145044/scratchpad/m03_out/membrane_counts.json"))
out={}
for memb in ("om","im"):
    d=mc[memb]; items=sorted(d.items(),key=lambda kv:-kv[1])
    print(f"\n=== {memb.upper()} top by copies ===")
    for mid,c in items[:20]:
        print(f"  {c:>7,}  {mid:18s}  {str(prot.get(mid,mid))[:40]:40s}  uni={uni(mid)}")
    out[memb]={mid:{"count":c,"name":prot.get(mid,mid),"uniprot":uni(mid)} for mid,c in items}
json.dump(out,open("/private/tmp/claude-502/s/602797145044/scratchpad/m03_out/membrane_named.json","w"),indent=1)
