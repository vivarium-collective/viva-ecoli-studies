# detailed-envelope — technical design

Successor to `structural-ecoli`, scoped to the E. coli envelope. Companion to
`investigation.yaml` (the research framing); this file holds the build spec.

## Why (what structural-ecoli left thin)

`s05-envelope-surface-budget` modeled the membrane as **two bare geometric capsule
surfaces** (OM r=5000 Å = 5.66 µm², IM r=4641.6 Å = 4.88 µm²) with:

- **no lipid bilayer** — lipids are placed ingredients but dropped from the analysis
  ("Envelope proteins = category Envelope **minus lipids**"); no leaflet, area-per-lipid,
  or composition;
- **flat literature protein footprints**, because the pack's own 3D enclosing radius
  over-estimates area ~9×;
- **no leaflet asymmetry, periplasm, or PG mesh.**

Result: surface-budget acceptance = *qualified* (under-filled), landmark-localization =
*refuted* (count model has no spatial regulation). This investigation makes the envelope a
real, MD-calibrated, leaflet-resolved 3D object.

## Method A — structure-grounded bilayer packer (engine work, viva-ecoli-core)

Extend the **parsimony** packing engine with a membrane-aware ingredient type:

- **leaflet tag** (inner / outer), **area-per-molecule** for lipids, **transmembrane
  footprint + topology** for integral proteins;
- lipids packed as area-per-molecule patches on the IM/OM surfaces, leaflet-aware;
- integral proteins embedded with **OPM**-derived transmembrane boundaries (AlphaFold where
  the PDB lacks a structure), not 3D enclosing radii;
- outputs per membrane: protein **area fraction**, lipid:protein ratio, leaflet composition.

Gate this engine PR on the m01+m02 spike passing. Registers alongside the existing
`v2ecoli.composites.ecoli_structural` composite.

## Method B — CG MD calibration (viva-genesis vesicle-MD)

A **small representative Martini patch**, not the whole envelope (full-envelope MD is
infeasible — this is the standard mesoscale-calibration move):

- inner-membrane PL patch (PE ~75 / PG ~20 / cardiolipin ~5) and an outer-membrane
  **LPS-asymmetric** patch;
- protein-free first; protein-embedded as a stretch goal;
- measure **area-per-lipid, bilayer thickness, lateral diffusion D_lipid** at native crowding.

These constants are the ground truth the cell-scale pack (A) must reproduce — the A+B loop.

## Quantification targets → acceptance tests (pre-registered)

| target | where measured | band (to be cited from literature at lock) |
|---|---|---|
| lipid:protein ratio + composition | m01 | ~3:1 area; PE/PG/CL inner; LPS outer |
| area-per-lipid / thickness / D_lipid | m02 (MD) | ~0.6–0.7 nm²; ~3.7–4 nm; D_lipid ~µm²/s |
| IM/OM protein **area crowding** | m03 | measured ~25–40% area fraction |
| spanning-complex topology + OM asymmetry | m04 | correct leaflet span; LPS outer-only |
| lateral diffusion in packed bilayer | m05 | consistent with m02's D_lipid |

Bands are **cited at lock**, not invented; numbers above are placeholders for the real
literature values each study's tests will carry.

## Data provenance

- **sim_data** (`out/cache/simData.cPickle`) — lipid + membrane-protein counts and masses.
- **OPM** (Orientations of Proteins in Membranes) — transmembrane boundaries / footprints.
- **AlphaFold** — structures absent from the PDB.
- No fabricated structures or numbers; every footprint maps to a sourced structure or a
  cited per-class value.

## Execution order

1. **Spike: m01 + m02** — lipid census (m01) + the MD calibration patch (m02). Go/no-go on
   `md-engine-feasibility-at-ecoli-composition`. Needs the engine + ParCa cache (drive on the
   Mac mini) and the viva-genesis MD engine.
2. If the patch calibrates: build the **parsimony membrane ingredient** (engine PR), then
   **m03 → m04 → m05**, each generating its findings/verdict from its run.
3. If not: re-scope to the analytical budget upgrade (method C) — numbers without the 3D
   bilayer.

## Open decisions

See `investigation.yaml` `decisions_needed`: MD feasibility (the spike gate), calibration-patch
scope, the parsimony membrane ingredient design, and structure-data provenance.
