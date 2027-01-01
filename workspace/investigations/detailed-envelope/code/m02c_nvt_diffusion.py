"""m02 diffusion-tightening — dedicated barostat-off NVT production for a calibration-grade D_lipid.

The m02/m02b runs measured diffusion WITH the MonteCarloMembraneBarostat still active, whose
coordinate rescaling + the short window inflated the MSD ~4x. This does it properly:
  1. build the E. coli PE/PG mix (same as m02b), minimize, barostat-equilibrate -> equilibrated area;
  2. freeze the box at that area, REMOVE the barostat (rebuild the system NVT), re-equilibrate;
  3. run a long (>=8 ns) NVT production, COM-removed, and fit D over a linear diffusive window
     with a block-averaged error bar.
Emits D_lateral for m05.
"""
import os, json, time
import numpy as np
from viva_genesis.membranes import martini_bilayer as mb
import martini_openmm as mo
from openmm import (app, unit, LangevinMiddleIntegrator, Platform, MonteCarloMembraneBarostat)

OUT = "/private/tmp/claude-502/s/602797145044/scratchpad/m02_out"
os.makedirs(OUT, exist_ok=True)
NX = NY = 8
FRAC_PG = 0.25
TEMP = 310.0; DT_FS = 20.0
EQUIL_STEPS = 5000; BAROSTAT_EQUIL = 30000; AREA_SAMPLE_STRETCH = 20000; AREA_SAMPLES = 20
WATER_LAYERS = 5                                           # ~5 W/lipid beads (was 3); better hydrated
NVT_EQUIL = 10000; NVT_PROD = 400000; SAMPLE_EVERY = 1000   # 8 ns production, 400 frames
NB = len(mb._POPE_BEADS); PO4 = mb._POPE_BEADS.index("PO4")
rng = np.random.default_rng(0)

t0 = time.time()
spacing = 1.0; z_bead = 0.30
lipid_len = (len(mb._HEAD) + len(mb._TAIL_A)) * z_bead
z_up = lipid_len + 0.1; z_dn = -lipid_len - 0.1
sites = []
for z_head, d in ((z_up, +1), (z_dn, -1)):
    for ix in range(NX):
        for iy in range(NY):
            sites.append(((ix+0.5)*spacing, (iy+0.5)*spacing, z_head, d))
n_total = len(sites); n_pg = round(FRAC_PG*n_total); n_pe = n_total-n_pg
is_pg = np.zeros(n_total, bool); is_pg[rng.choice(n_total, n_pg, replace=False)] = True

def beads_for(site, pg):
    out = mb._lipid_positions(*site, z_bead)
    if pg:
        out = [("GL0", xyz) if nm == "NH3" else (nm, xyz) for nm, xyz in out]
    return out

atoms = []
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
    for layer in range(WATER_LAYERS):
        z = z0 + sign*layer*0.5
        for ix in range(NX):
            for iy in range(NY):
                atoms.append(("W", "W", ((ix+0.5)*spacing, (iy+0.5)*spacing, z))); n_water += 1
z_lo = z_dn-0.4-WATER_LAYERS*0.5-0.5; z_hi = z_up+0.4+WATER_LAYERS*0.5+0.5
box = (box_x, box_y, z_hi-z_lo)

gro = os.path.join(OUT, "ecoli_im_nvt.gro")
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
top = os.path.join(OUT, "ecoli_im_nvt.top")
with open(top, "w") as f:
    f.write(f'#include "{os.path.join(data,"martini_v3.0.0.itp")}"\n')
    f.write(f'#include "{os.path.join(data,"martini_v3.0.0_phospholipids_v1.itp")}"\n')
    f.write(f'#include "{os.path.join(data,"martini_v3.0.0_solvents_v1.itp")}"\n')
    f.write("\n[ system ]\nE. coli IM PE/PG\n\n[ molecules ]\n")
    f.write(f"POPE {n_pe}\nPOPG {n_pg}\nW {n_water}\n")

n_per_leaflet = n_total // 2
conf = app.GromacsGroFile(gro); pbv = conf.getPeriodicBoxVectors()
topf = mo.MartiniTopFile(top, periodicBoxVectors=pbv, epsilon_r=15.0)

# --- Phase 1: barostat equilibration to the relaxed area ---
sys1 = topf.create_system(nonbonded_cutoff=1.1*unit.nanometer)
sys1.addForce(MonteCarloMembraneBarostat(1.0*unit.bar, 0.0*unit.bar*unit.nanometer, TEMP*unit.kelvin,
              MonteCarloMembraneBarostat.XYIsotropic, MonteCarloMembraneBarostat.ZFree, 100))
integ1 = LangevinMiddleIntegrator(TEMP*unit.kelvin, 1.0/unit.picosecond, 2.0*unit.femtosecond)
sim1 = app.Simulation(topf.topology, sys1, integ1, Platform.getPlatformByName("CPU"))
sim1.context.setPositions(conf.getPositions()); sim1.minimizeEnergy(maxIterations=500)
sim1.context.setVelocitiesToTemperature(TEMP*unit.kelvin); sim1.step(EQUIL_STEPS)
integ1.setStepSize(DT_FS*unit.femtosecond); sim1.step(BAROSTAT_EQUIL)
# sample the box area over a final barostat stretch -> MEAN area (not one noisy snapshot)
area_samps = []
for _ in range(AREA_SAMPLES):
    sim1.step(AREA_SAMPLE_STRETCH//AREA_SAMPLES)
    bv = sim1.context.getState().getPeriodicBoxVectors().value_in_unit(unit.nanometer)
    area_samps.append(bv[0][0]*bv[1][1]/n_per_leaflet)
apl_eq = float(np.mean(area_samps)); apl_std = float(np.std(area_samps))
st1 = sim1.context.getState(getPositions=True)
eq_pos = np.asarray(st1.getPositions().value_in_unit(unit.nanometer))
bvs = st1.getPeriodicBoxVectors().value_in_unit(unit.nanometer)
cur = np.array([bvs[0][0], bvs[1][1], bvs[2][2]])
# rescale x,y (positions + box) so the frozen leaflet area equals the MEAN area
s = np.sqrt(apl_eq*n_per_leaflet/(cur[0]*cur[1]))
eq_pos[:,0]*=s; eq_pos[:,1]*=s; eq_bx = np.array([cur[0]*s, cur[1]*s, cur[2]])
print(f"P1 barostat-equil: mean area/lipid={apl_eq:.3f}+/-{apl_std:.3f} nm^2 (rescaled), t={time.time()-t0:.1f}s", flush=True)

# --- Phase 2: freeze box at MEAN area, NO barostat (NVT), run long production ---
sys2 = topf.create_system(nonbonded_cutoff=1.1*unit.nanometer)   # no barostat added
integ2 = LangevinMiddleIntegrator(TEMP*unit.kelvin, 1.0/unit.picosecond, DT_FS*unit.femtosecond)
sim2 = app.Simulation(topf.topology, sys2, integ2, Platform.getPlatformByName("CPU"))
from openmm import Vec3
sim2.context.setPeriodicBoxVectors(Vec3(eq_bx[0],0,0)*unit.nanometer, Vec3(0,eq_bx[1],0)*unit.nanometer, Vec3(0,0,eq_bx[2])*unit.nanometer)
sim2.context.setPositions(eq_pos*unit.nanometer)
sim2.context.setVelocitiesToTemperature(TEMP*unit.kelvin); sim2.step(NVT_EQUIL)
print(f"P2 NVT equilibrated, t={time.time()-t0:.1f}s", flush=True)

po4 = np.array([i*NB+PO4 for i in range(n_total)])
def xy_z():
    st = sim2.context.getState(getPositions=True)
    pos = np.asarray(st.getPositions().value_in_unit(unit.nanometer))
    return pos[po4]
areas, thick = [], []
prev = xy_z(); unw = np.zeros((n_total,2)); disp=[unw.copy()]
for fr in range(NVT_PROD//SAMPLE_EVERY):
    sim2.step(SAMPLE_EVERY); p = xy_z()
    areas.append(apl_eq); z=p[:,2]
    thick.append(float(z[z>z.mean()].mean()-z[z<=z.mean()].mean()))
    d = p[:,:2]-prev[:,:2]; d -= np.round(d/eq_bx[:2])*eq_bx[:2]; d -= d.mean(axis=0)
    unw = unw+d; disp.append(unw.copy()); prev=p
disp=np.array(disp); dt_ns=SAMPLE_EVERY*DT_FS/1e6; t=np.arange(len(disp))*dt_ns
msd=np.mean(np.sum((disp-disp[0])**2,axis=2),axis=1)
# linear diffusive window: skip first 10% (sub-diffusive), cap at 60% (noisy tail)
lo=max(2,int(0.10*len(t))); hi=int(0.60*len(t))
D=np.polyfit(t[lo:hi],msd[lo:hi],1)[0]/4.0
# block-averaged error: split the window into 4 blocks, fit each
blocks=np.array_split(np.arange(lo,hi),4)
Dbl=[np.polyfit(t[b],msd[b],1)[0]/4.0 for b in blocks if len(b)>1]
Derr=float(np.std(Dbl)) if len(Dbl)>1 else 0.0

res={"composition":"E. coli inner membrane PE/PG 75:25 (cardiolipin folded into PG; no CL itp)",
     "phase":"dedicated NVT (barostat removed, box frozen at equilibrated area)",
     "n_lipids":n_total,"n_POPE":n_pe,"n_POPG":n_pg,"n_per_leaflet":n_per_leaflet,
     "temperature_K":TEMP,"nvt_prod_ns":round(NVT_PROD*DT_FS/1e6,2),
     "area_per_lipid_nm2":round(apl_eq,3),"area_std_nm2":round(apl_std,3),
     "bilayer_thickness_po4_nm":round(float(np.mean(thick)),3),
     "msd_fit_window_ns":[round(float(t[lo]),3),round(float(t[hi-1]),3)],
     "D_lateral_nm2_per_ns":round(float(D),4),
     "D_lateral_um2_per_s":round(float(D*1e3),3),
     "D_lateral_cm2_per_s":f"{D*1e-3:.2e}",
     "D_block_err_um2_per_s":round(float(Derr*1e3),3),
     "wall_s":round(time.time()-t0,1)}
open(os.path.join(OUT,"ecoli_im_nvt_diffusion.json"),"w").write(json.dumps(res,indent=2))
print(json.dumps(res,indent=2), flush=True)
