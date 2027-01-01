"""m02 composition refinement — E. coli inner-membrane PE/PG mixed Martini bilayer MD.

Reuses viva_genesis's POPE geometry but builds a mixed bilayer at the E. coli inner-membrane
composition (PE:PG ~75:25 here; cardiolipin's ~5% is folded into PG because Martini 3 cardiolipin
is not in the shipped phospholipid library -- recorded as a followup). POPE and POPG share an
identical 12-bead layout; only the head bead differs (NH3 -> GL0), so the same placement is valid.
Residues are written grouped (all PE, then all PG, then water) so martini_openmm's sequential
molecule mapping matches the [molecules] section. Same MD protocol as the POPE baseline.
"""
import os, json, time
import numpy as np
from viva_genesis.membranes import martini_bilayer as mb
import martini_openmm as mo
from openmm import (app, unit, LangevinMiddleIntegrator, Platform, MonteCarloMembraneBarostat)

OUT = "/private/tmp/claude-502/s/602797145044/scratchpad/m02_out"
os.makedirs(OUT, exist_ok=True)
NX = NY = 8
FRAC_PG = 0.25            # PE:PG 75:25 (cardiolipin folded into PG; see note)
TEMP = 310.0; DT_FS = 20.0
EQUIL_STEPS = 5000; BAROSTAT_EQUIL = 25000; PROD_STEPS = 50000; SAMPLE_EVERY = 500
NB = len(mb._POPE_BEADS); PO4 = mb._POPE_BEADS.index("PO4")
rng = np.random.default_rng(0)

t0 = time.time()
# --- grid sites (2 leaflets) + geometry from the shared POPE placement ---
spacing = 1.0; z_bead = 0.30
lipid_len = (len(mb._HEAD) + len(mb._TAIL_A)) * z_bead
z_up = lipid_len + 0.1; z_dn = -lipid_len - 0.1
sites = []   # (x0,y0,z_head,direction)
for z_head, d in ((z_up, +1), (z_dn, -1)):
    for ix in range(NX):
        for iy in range(NY):
            sites.append(((ix+0.5)*spacing, (iy+0.5)*spacing, z_head, d))
n_total = len(sites); n_pg = round(FRAC_PG*n_total); n_pe = n_total-n_pg
is_pg = np.zeros(n_total, bool); is_pg[rng.choice(n_total, n_pg, replace=False)] = True

def beads_for(site, pg):
    out = mb._lipid_positions(*site, z_bead)   # [(name,xyz),...] POPE order
    if pg:   # swap head bead NH3 -> GL0 (same position)
        out = [("GL0", xyz) if nm == "NH3" else (nm, xyz) for nm, xyz in out]
    return out

# emit atoms grouped: all PE lipids, then all PG lipids, then water
atoms = []   # (resname, atom, xyz)
for grp_pg in (False, True):
    for k, site in enumerate(sites):
        if bool(is_pg[k]) != grp_pg:
            continue
        res = "POPG" if grp_pg else "POPE"
        for nm, xyz in beads_for(site, grp_pg):
            atoms.append((res, nm, xyz))
box_x, box_y = NX*spacing, NY*spacing
n_water = 0
for sign, z0 in ((+1, z_up+0.4), (-1, z_dn-0.4)):
    for layer in range(3):
        z = z0 + sign*layer*0.5
        for ix in range(NX):
            for iy in range(NY):
                atoms.append(("W", "W", ((ix+0.5)*spacing, (iy+0.5)*spacing, z))); n_water += 1
z_lo = z_dn-0.4-3*0.5-0.5; z_hi = z_up+0.4+3*0.5+0.5
box = (box_x, box_y, z_hi-z_lo)

gro = os.path.join(OUT, "ecoli_im.gro")
with open(gro, "w") as f:
    f.write("E. coli IM PE/PG bilayer (Martini 3)\n"); f.write(f"{len(atoms)}\n")
    resnum = 0; an = 0
    for res, atom, (x, y, z) in atoms:
        if res in ("POPE", "POPG"):
            if an % NB == 0: resnum += 1
        else: resnum += 1
        an += 1
        f.write(f"{resnum%100000:>5d}{res:<5s}{atom:>5s}{an%100000:>5d}{x:8.3f}{y:8.3f}{z-z_lo:8.3f}\n")
    f.write(f"{box[0]:10.5f}{box[1]:10.5f}{box[2]:10.5f}\n")

data = mb._data_dir()
top = os.path.join(OUT, "ecoli_im.top")
with open(top, "w") as f:
    f.write(f'#include "{os.path.join(data,"martini_v3.0.0.itp")}"\n')
    f.write(f'#include "{os.path.join(data,"martini_v3.0.0_phospholipids_v1.itp")}"\n')
    f.write(f'#include "{os.path.join(data,"martini_v3.0.0_solvents_v1.itp")}"\n')
    f.write("\n[ system ]\nE. coli IM PE/PG\n\n[ molecules ]\n")
    f.write(f"POPE {n_pe}\nPOPG {n_pg}\nW {n_water}\n")

n_per_leaflet = n_total // 2
conf = app.GromacsGroFile(gro); pbv = conf.getPeriodicBoxVectors()
topf = mo.MartiniTopFile(top, periodicBoxVectors=pbv, epsilon_r=15.0)
system = topf.create_system(nonbonded_cutoff=1.1*unit.nanometer)
system.addForce(MonteCarloMembraneBarostat(1.0*unit.bar, 0.0*unit.bar*unit.nanometer, TEMP*unit.kelvin,
                MonteCarloMembraneBarostat.XYIsotropic, MonteCarloMembraneBarostat.ZFree, 100))
integ = LangevinMiddleIntegrator(TEMP*unit.kelvin, 1.0/unit.picosecond, DT_FS*unit.femtosecond)
sim = app.Simulation(topf.topology, system, integ, Platform.getPlatformByName("CPU"))
sim.context.setPositions(conf.getPositions())
sim.minimizeEnergy(maxIterations=500)
integ.setStepSize(2.0*unit.femtosecond); sim.context.setVelocitiesToTemperature(TEMP*unit.kelvin)
sim.step(EQUIL_STEPS); integ.setStepSize(DT_FS*unit.femtosecond); sim.step(BAROSTAT_EQUIL)
print(f"built+equilibrated: PE {n_pe} / PG {n_pg} ({n_per_leaflet}/leaflet), t={time.time()-t0:.1f}s")

po4 = np.array([i*NB+PO4 for i in range(n_total)])
def state():
    st = sim.context.getState(getPositions=True); pos = np.asarray(st.getPositions().value_in_unit(unit.nanometer))
    bv = st.getPeriodicBoxVectors().value_in_unit(unit.nanometer); return pos[po4], np.array([bv[0][0],bv[1][1],bv[2][2]])
areas, thick = [], []; prev,_ = state(); unw = np.zeros((n_total,2)); disp=[unw.copy()]
for f_ in range(PROD_STEPS//SAMPLE_EVERY):
    sim.step(SAMPLE_EVERY); p,bx = state()
    areas.append(float(bx[0]*bx[1]/n_per_leaflet)); z=p[:,2]
    thick.append(float(z[z>z.mean()].mean()-z[z<=z.mean()].mean()))
    d = p[:,:2]-prev[:,:2]; d -= np.round(d/bx[:2])*bx[:2]; d -= d.mean(axis=0); unw=unw+d; disp.append(unw.copy()); prev=p
disp=np.array(disp); dt_ns=SAMPLE_EVERY*DT_FS/1e6; t=np.arange(len(disp))*dt_ns
msd=np.mean(np.sum((disp-disp[0])**2,axis=2),axis=1); h=len(t)//2
D=np.polyfit(t[h:],msd[h:],1)[0]/4.0
res={"composition":"E. coli inner membrane PE/PG 75:25 (cardiolipin ~5% folded into PG; no CL itp)",
     "n_lipids":n_total,"n_POPE":n_pe,"n_POPG":n_pg,"n_per_leaflet":n_per_leaflet,"n_water":n_water,
     "temperature_K":TEMP,"prod_ns":PROD_STEPS*DT_FS/1e6,"barostat":"MonteCarloMembraneBarostat 1 bar tensionless",
     "area_per_lipid_nm2":round(float(np.mean(areas[len(areas)//2:])),3),
     "bilayer_thickness_po4_nm":round(float(np.mean(thick[len(thick)//2:])),3),
     "D_lateral_nm2_per_ns":round(float(D),4),"D_lateral_um2_per_s":round(float(D*1e3),3),
     "wall_s":round(time.time()-t0,1)}
open(os.path.join(OUT,"ecoli_im_md_observables.json"),"w").write(json.dumps(res,indent=2))
print(json.dumps(res,indent=2))
