# OPM transmembrane protein footprints (m03 crowding input)

The structure-grounded protein footprints that replace s05's flat literature footprints, feeding
m03's analytical IM/OM area-crowding (Σ count × footprint / membrane area). The lipid half of that
budget is the engine's `membrane_budget()` (method A, PR #1108); this is the protein half.

## Method (m03_opm_footprints.py)

For each E. coli membrane protein:
1. Query **OPM** (Orientations of Proteins in Membranes) for an *E. coli* entry.
2. Download the **membrane-oriented PDB** — OPM places the structure in the bilayer and adds DUM
   pseudo-atoms marking the two membrane planes.
3. Compute each protein chain's cross-section as the **convex-hull area of its heavy atoms in a thin
   (±5 Å) slab at the bilayer MIDPLANE** — where only true transmembrane segments sit, not the
   interfacial loops that inflate a full-thickness slab.

Per-chain = **per-monomer** footprint. The midplane hull fills a barrel lumen **on purpose**: for
crowding the relevant quantity is the **excluded membrane area** — lipids cannot occupy the protein's
footprint, pore included.

## Why midplane, not full-slab

An earlier full-thickness hull read OmpF at ~16 nm²/monomer and matched SecY to the *ribosome*-SecYE
complex at ~107 nm² (soluble partners within the DUM slab). Restricting to a thin central slice +
keeping only membrane-**spanning** chains removed both failure modes: OmpA 4.9, TolC 5.0, OmpF ~12.7
(its trimer monomer-share) — all biophysically sane.

## Honest caveats (disclosed, not hidden)

- **±30–50% per protein.** Adequate to test whether IM/OM crowding is ~25–40%, not for a 3-sig-fig
  area.
- **Name-matching is imperfect.** "AcrB" first collided with the sensor kinase **ArcB** (2 TM,
  3.0 nm²) instead of the AcrB efflux pump (12 TM, ~14 nm²) — fixed with a better search term. The
  real fix is **UniProt → chain** matching (OPM's subunit API), the next refinement.
- **Contamination flags.** When a structure's spanning chains disagree (CV > 0.25) the value is
  marked `low`; BtuB and FhuA (bound-ligand "chains") are correctly flagged. A single-chain OM barrel
  over ~18 nm² (FepA, 20.4 — plug-domain/orientation artifact) is flagged too.
- **Gaps.** SecYEG has no isolated E. coli OPM entry (only ribosome-bound) — excluded, literature
  TM footprint ~7 nm². Some targets resolve to a relative (MscS for MscL).

## Result (artifacts/opm_footprints.json)

17 key membrane proteins resolved. Representative footprints (nm²/monomer):

| OM β-barrels | | IM α-helical | |
|---|---|---|---|
| OmpX 4.0 · OmpA 4.9 · TolC 5.0 | (small) | MscS 2.1 · EmrE 5.1 · F-ATPase-c 6.6 | (small) |
| OmpF 12.7 · PhoE 12.7 · OmpC 13.1 · LamB 14.7 | (porins) | GlpF 7.7 · AqpZ 8.5 | (aquaporins) |
| BtuB 12.1ᴸ · FhuA 9.4ᴸ · FepA 20.4ᴸ | (TonB receptors) | AcrB 14.1 · LacY 14.3 | (transporters) |

**OM median ~12.4 nm², IM median ~7.7 nm²** (ᴸ = low-confidence). These are the per-monomer
excluded areas m03 multiplies by each protein's sim_data copy number.

## How m03 consumes it

m03 (IM/OM protein-area crowding) combines this table with the membrane protein **copy numbers** from
sim_data: crowding = [ Σ over membrane proteins (count × footprint) ] / membrane area, per membrane,
compared to the measured ~25–40% protein area fraction. The lipid complement of that area comes from
method A's `membrane_budget()`. Extending the table from these 17 to the full membrane proteome (via
UniProt-based matching + the sim_data count join) is m03 proper.
