# Method A — parsimony membrane-ingredient spec (engine work)

The concrete engineering plan for the detailed-envelope's method A, grounded in the
m01 census + m02 MD calibration + s05 geometry. Lives here because the investigation
consumes it; the code change is in the **engine** (`v2ecoli/v2ecoli/structural/build.py`,
to be migrated to viva-ecoli-core).

## What the engine does today

`select_ingredients` (build.py ~960–976) places the membrane as **four leaflets of a
single lumped "phospholipid" glyph**:

```
leaflet = lipid_count // 2          # lipid_count hardcoded = 240000
for memb in (IM, OM):
  for side in (outer, inner):
    Ingredient(id=f"lipid_{memb}_{side}", count=leaflet, sphere_radius=14.0 Å,
               region="surface", packing_mode="tiled", surface_offset=±20 Å)
```

No composition (PE/PG/CL are one glyph), no LPS, no leaflet-specific identity, a
hardcoded count, and a 14 Å glyph radius unrelated to a real lipid footprint.

## What it should be (consumes m01 + m02)

**Real counts** = leaflet area ÷ MD-calibrated area-per-lipid (m02 APL = 0.66 nm²),
split by composition (m01 PE/PG; cardiolipin pending its ITP), LPS on the OM outer
leaflet (larger footprint ~1.6 nm²):

| leaflet | lipid | count |
|---|---|---|
| IM both leaflets | PE (75%) + PG (25%) | **14.8M** (11.1M PE + 3.7M PG) |
| OM inner | phospholipid | 8.6M |
| OM outer | **LPS** | 3.5M |
| **total** | | **~27M** |

vs the model's hardcoded **0.24M — a ~112× under-count.** The per-lipid glyph radius
from the calibrated area is `sqrt(APL/π) ≈ 4.6 Å`, not 14 Å.

## The key design decision: analytical budget, not a literal pack

**~27M lipids cannot be packed** — the whole-cell s01 pack placed 2.1M instances for
the *entire* cell. So the membrane ingredient's quantitative role is an **analytical
area budget**, exactly as s05 did for membrane proteins: crowding = Σ(count × calibrated
footprint) / membrane area, computed from real counts, never from packed-proxy geometry
(s03 already found proxy occupancy is over-unity and unusable). The 3D pack keeps a
**scaled representative subset** of lipid glyphs for visualization only; the numbers come
from the budget.

This splits the ingredient into two concerns:
1. **Quantitative** — real per-class counts + m02-calibrated footprints feed the m03
   analytical IM/OM area-fraction crowding.
2. **Visual** — a down-scaled, leaflet-/composition-colored lipid set for the viewer,
   at the calibrated 4.6 Å glyph, replacing the single lumped glyph.

## Protein footprints (the s05 fix)

Replace s05's flat literature footprints with **OPM**-derived transmembrane cross-sections
(AlphaFold where absent), so IM/OM protein area crowding (m03) is structure-grounded, not
a class-average.

## Concrete change

In `select_ingredients`:
1. Accept membrane areas (IM 4.88, OM 5.66 µm² from the cell_shape envelope) and the
   calibrated APL (0.66 nm²) instead of `lipid_count`.
2. Emit per-class lipid ingredients (PE, PG, [CL], LPS) with real counts and calibrated
   footprints, leaflet- and membrane-tagged.
3. Emit an analytical `membrane_budget` record (counts × footprints per membrane/leaflet)
   that m03 reads for crowding.
4. Down-scale the placed glyph count for the visual pack (a `visual_scale` factor) so the
   viewer stays tractable while the budget stays real.

## Enables

- **m03** (IM/OM protein area crowding vs measured ~25–40%): analytical budget from real
  lipid + OPM protein footprints.
- **m04** (spanning complexes + OM LPS asymmetry): leaflet tags + LPS outer-leaflet.
- **m05** (lateral diffusion in the packed bilayer): the m02 D_lipid calibration.

## Testing / environment

Requires the pinned structural env (`pbg_parsimony` @ a1a99014 + `PARSIMONY_HOME` +
the parsimony rust binary) — not provisioned in the current v2ecoli `.venv`, so this
change is validated where the structural pack runs (the Mac mini / the pinned env), by
re-running the s01 pack and checking the membrane budget reproduces the measured
lipid:protein ratio (m01: 0.219 phospholipid:protein) and ~27M total lipids.
