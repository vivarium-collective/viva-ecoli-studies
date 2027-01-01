"""Recon: extract the E. coli IM/OM membrane-protein set + counts from sim_data.
This is the target set for OPM footprinting (m03 crowding)."""
import pickle, numpy as np
from collections import defaultdict
sd = pickle.load(open("out/cache/simData.cPickle","rb"))
# bulk molecule ids carry compartment tags [c][i][p][o][m][e]; i=inner membrane, o=outer membrane
# Get monomer + complex ids and their membrane localization.
try:
    mono = sd.process.translation.monomer_data
    mono_ids = [m.decode() if isinstance(m,bytes) else m for m in mono["id"]]
except Exception as e:
    mono_ids = []; print("monomer_data err:", e)
# Count membrane-tagged bulk molecules by compartment
bulk_ids = [b.decode() if isinstance(b,bytes) else b for b in sd.internal_state.bulk_molecules.bulk_data["id"]]
def tag(i):
    return i[i.rfind("[")+1:i.rfind("]")] if "[" in i else "?"
def base(i):
    return i[:i.rfind("[")] if "[" in i else i
by_tag = defaultdict(list)
for b in bulk_ids:
    by_tag[tag(b)].append(b)
print("=== bulk molecules by compartment tag ===")
for t in sorted(by_tag): print(f"  [{t}] {len(by_tag[t])}")
im = [b for b in bulk_ids if tag(b)=="i"]
om = [b for b in bulk_ids if tag(b)=="o"]
print(f"\nIM-tagged [i]: {len(im)}   OM-tagged [o]: {len(om)}")
print("sample IM:", [base(b) for b in im[:12]])
print("sample OM:", [base(b) for b in om[:12]])
# how many IM/OM are monomers (proteins)?
mset = set(mono_ids)
im_prot = [b for b in im if base(b) in mset]; om_prot = [b for b in om if base(b) in mset]
print(f"\nIM monomers: {len(im_prot)}   OM monomers: {len(om_prot)}")
# map monomer -> gene/uniprot if available
print("monomer_data fields:", list(mono.dtype.names) if hasattr(mono,'dtype') else "n/a")
