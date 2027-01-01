"""m02 MD calibration (v2) — POPE Martini bilayer with a membrane barostat + unwrapped MSD.

Fixes over v1: add MonteCarloMembraneBarostat (semi-isotropic, tensionless) so the area relaxes
to its physical value, and compute lateral diffusion from a PBC-unwrapped MSD. POPE (~75% of the
E. coli inner membrane) is the m02 baseline lipid.
"""
import os, json, time
import numpy as np

from viva_genesis.membranes.martini_bilayer import build_pope_bilayer, _POPE_BEADS
import martini_openmm as mo
from openmm import (app, unit, LangevinMiddleIntegrator, Platform,
                    MonteCarloMembraneBarostat)

OUT = "/private/tmp/claude-502/s/602797145044/scratchpad/m02_out"
os.makedirs(OUT, exist_ok=True)

NX = NY = 8
TEMP = 310.0
DT_FS = 20.0
EQUIL_STEPS = 5000        # 2 fs soft ramp
BAROSTAT_EQUIL = 25000    # 0.5 ns @20fs, let the area relax under the barostat
PROD_STEPS = 50000        # 1 ns @20fs, sampled
SAMPLE_EVERY = 500
NBEADS = len(_POPE_BEADS)
PO4 = _POPE_BEADS.index("PO4")

t0 = time.time()
sysd = build_pope_bilayer(OUT, nx=NX, ny=NY)
print(f"built: {sysd.n_lipids} lipids ({sysd.n_per_leaflet}/leaflet), {sysd.n_water} water, box={sysd.box}")

conf = app.GromacsGroFile(sysd.gro_path)
box = conf.getPeriodicBoxVectors()
top = mo.MartiniTopFile(sysd.top_path, periodicBoxVectors=box, epsilon_r=15.0)
system = top.create_system(nonbonded_cutoff=1.1 * unit.nanometer)

# Membrane barostat: 1 bar, tensionless, XY isotropic, Z free -> area equilibrates.
barostat = MonteCarloMembraneBarostat(
    1.0 * unit.bar, 0.0 * unit.bar * unit.nanometer, TEMP * unit.kelvin,
    MonteCarloMembraneBarostat.XYIsotropic, MonteCarloMembraneBarostat.ZFree, 100)
system.addForce(barostat)

integ = LangevinMiddleIntegrator(TEMP * unit.kelvin, 1.0 / unit.picosecond, DT_FS * unit.femtosecond)
sim = app.Simulation(top.topology, system, integ, Platform.getPlatformByName("CPU"))
sim.context.setPositions(conf.getPositions())

sim.minimizeEnergy(maxIterations=500)
integ.setStepSize(2.0 * unit.femtosecond)
sim.context.setVelocitiesToTemperature(TEMP * unit.kelvin)
sim.step(EQUIL_STEPS)
integ.setStepSize(DT_FS * unit.femtosecond)
sim.step(BAROSTAT_EQUIL)
print(f"minimized + equil + barostat-equil, t={time.time()-t0:.1f}s")

po4_idx = np.array([i * NBEADS + PO4 for i in range(sysd.n_lipids)])

def state():
    st = sim.context.getState(getPositions=True)
    pos = np.asarray(st.getPositions().value_in_unit(unit.nanometer))
    bv = st.getPeriodicBoxVectors().value_in_unit(unit.nanometer)
    bx = np.array([bv[0][0], bv[1][1], bv[2][2]])
    return pos[po4_idx], bx

areas, thick = [], []
prev, _ = state()
unwrapped = np.zeros_like(prev[:, :2])   # accumulated lateral displacement
disp = [unwrapped.copy()]
n_frames = PROD_STEPS // SAMPLE_EVERY
for f in range(n_frames):
    sim.step(SAMPLE_EVERY)
    p, bx = state()
    areas.append(float(bx[0] * bx[1] / sysd.n_per_leaflet))
    z = p[:, 2]; thick.append(float(z[z > z.mean()].mean() - z[z <= z.mean()].mean()))
    # minimum-image lateral step vs previous frame, then accumulate (unwrap)
    d = p[:, :2] - prev[:, :2]
    d -= np.round(d / bx[:2]) * bx[:2]
    d -= d.mean(axis=0)   # remove collective (COM / leaflet) lateral drift
    unwrapped = unwrapped + d
    disp.append(unwrapped.copy())
    prev = p
disp = np.array(disp)                      # (F+1, n_lipids, 2)
dt_ns = SAMPLE_EVERY * DT_FS / 1e6
t = np.arange(len(disp)) * dt_ns
msd = np.mean(np.sum((disp - disp[0]) ** 2, axis=2), axis=1)   # nm^2
half = len(t) // 2
slope = np.polyfit(t[half:], msd[half:], 1)[0]                 # nm^2/ns
D_nm2_ns = slope / 4.0
D_um2_s = D_nm2_ns * 1.0e3                                     # 1 nm^2/ns = 1e3 um^2/s

res = {
    "lipid": "POPE", "note": "PE ~75% of E. coli inner membrane; m02 baseline patch (barostat + unwrapped MSD)",
    "n_lipids": sysd.n_lipids, "n_per_leaflet": sysd.n_per_leaflet, "n_water": sysd.n_water,
    "temperature_K": TEMP, "timestep_fs": DT_FS, "prod_ns": PROD_STEPS*DT_FS/1e6,
    "barostat": "MonteCarloMembraneBarostat 1 bar, tensionless, XY-isotropic",
    "com_drift_removed": True,
    "area_per_lipid_nm2": round(float(np.mean(areas[len(areas)//2:])), 3),
    "bilayer_thickness_po4_nm": round(float(np.mean(thick[len(thick)//2:])), 3),
    "D_lateral_nm2_per_ns": round(float(D_nm2_ns), 4),
    "D_lateral_um2_per_s": round(float(D_um2_s), 3),
    "wall_s": round(time.time() - t0, 1),
}
open(os.path.join(OUT, "pope_md_observables.json"), "w").write(json.dumps(res, indent=2))
print(json.dumps(res, indent=2))
