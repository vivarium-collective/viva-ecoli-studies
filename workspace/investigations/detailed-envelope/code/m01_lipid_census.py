"""m01 lipid census — extract viva-ecoli-core's lipid representation from sim_data.

Run with the v2ecoli venv from ~/code/v2ecoli:
    .venv/bin/python /private/.../m01_lipid_census.py
"""
import pickle, json, numpy as np

sd = pickle.load(open("out/cache/simData.cPickle", "rb"))

def num(q):
    """Strip unum units -> float (best effort)."""
    try:
        return float(q)
    except Exception:
        pass
    for meth in ("asNumber",):
        try:
            return float(getattr(q, meth)())
        except Exception:
            pass
    return None

out = {}

# --- the lipid classes the count model tracks ---
lipids = [str(x) for x in sd.molecule_groups.lipids]
bm = sd.internal_state.bulk_molecules.bulk_data
ids = [str(x) for x in bm["id"]]
idx = {i: k for k, i in enumerate(ids)}
mass = bm["mass"]  # UnitStructArray rows, units g/mol

# common-name lookup if available
cn = getattr(sd, "common_names", None)

def mw(key):
    row = mass[idx[key]]
    s = row.sum() if hasattr(row, "sum") else row
    return num(s)

lip_rows = []
for L in lipids:
    base = L.split("[")[0]
    variant = L if L in idx else next((i for i in ids if i.split("[")[0] == base), None)
    name = None
    if cn is not None:
        try:
            name = cn.get_common_name(base)
        except Exception:
            try:
                name = cn[base]
            except Exception:
                name = None
    lip_rows.append({"id": L, "bulk_variant": variant,
                     "mw_g_per_mol": round(mw(variant), 1) if variant in idx else None,
                     "common_name": name})
out["lipid_classes"] = lip_rows

# --- compartment tag distribution (where membrane species live) ---
from collections import Counter
tags = Counter(i.split("[")[-1].rstrip("]") for i in ids if "[" in i)
out["compartment_tag_counts"] = dict(tags)
out["lipid_compartments"] = sorted({r["id"].split("[")[-1].rstrip("]") for r in lip_rows})

# --- LPS / lipopolysaccharide present as its own species? ---
lps = [i for i in ids if any(k in i.lower() for k in ("lipopolysacc", "kdo", "lipid-a", "cpd0-939"))]
out["lps_species"] = lps[:20]

# --- cell mass composition: lipid vs protein mass fraction ---
massobj = sd.mass
mass_methods = [a for a in dir(massobj) if not a.startswith("_")
                and any(k in a.lower() for k in ("fraction", "composition", "lipid", "protein"))]
out["mass_api_candidates"] = mass_methods
# try the standard wcEcoli composition accessor
comp = None
for attr in ("getMassFractions", "mass_fractions"):
    if hasattr(massobj, attr):
        try:
            m = getattr(massobj, attr)
            comp = m() if callable(m) else m
            break
        except Exception as e:
            out.setdefault("mass_errors", []).append(f"{attr}: {e!r}"[:160])
if comp is not None:
    try:
        out["mass_fractions"] = {k: round(num(v), 4) for k, v in dict(comp).items()}
    except Exception:
        out["mass_fractions_repr"] = str(comp)[:400]

print(json.dumps(out, indent=2, default=str))
