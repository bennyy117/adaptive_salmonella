"""Run MD from PRE-BAKED OpenMM systems. Needs ONLY `openmm` (no openff/ambertools/rdkit/torch).

Inputs in ./prebaked/ : system_<tag>.xml.gz (serialized System), complex_<tag>.pdb.gz (topology+positions).
Steps: minimize -> NVT 100 ps -> NPT 100 ps -> production (PROD_NS). Platform CUDA->OpenCL->CPU.
Outputs in ./md/<tag>/ : equil.pdb, prod.dcd, prod.chk, md.log, meta.json. Resumable. Self-logs errors.
"""
import os
os.environ["MPLBACKEND"] = "Agg"
import sys, gzip, json, time, traceback
import openmm as mm
from openmm import app, unit

PRE = "prebaked"; SEED = 20261007
PROD_NS = float(os.environ.get("PROD_NS", "3"))

def make_simulation(topology, system, integ):
    names = [mm.Platform.getPlatform(i).getName() for i in range(mm.Platform.getNumPlatforms())]
    order = [p for p in ("CUDA", "OpenCL", "CPU") if p in names] or ["Reference"]
    last = None
    for pname in order:
        try:
            plat = mm.Platform.getPlatformByName(pname)
            props = {"Precision": "mixed"} if pname == "CUDA" else {}
            sim = app.Simulation(topology, system, integ, plat, props)
            print(f"  using platform {pname}", flush=True)
            return sim, pname
        except Exception as e:
            print(f"  platform {pname} failed: {str(e)[:120]}", flush=True)
            last = e
            integ = mm.LangevinMiddleIntegrator(310 * unit.kelvin, 1.0 / unit.picosecond,
                                                0.004 * unit.picoseconds)
            integ.setRandomNumberSeed(SEED)
    raise last

def run(tag):
    out = f"md/{tag}"; os.makedirs(out, exist_ok=True)
    with gzip.open(f"{PRE}/complex_{tag}.pdb.gz", "rt") as fh:
        pdb = app.PDBFile(fh)
    with gzip.open(f"{PRE}/system_{tag}.xml.gz", "rt") as fh:
        system = mm.XmlSerializer.deserialize(fh.read())
    integ = mm.LangevinMiddleIntegrator(310 * unit.kelvin, 1.0 / unit.picosecond, 0.004 * unit.picoseconds)
    integ.setRandomNumberSeed(SEED)
    sim, pname = make_simulation(pdb.topology, system, integ)
    sim.context.setPositions(pdb.positions)
    chk = f"{out}/prod.chk"; resumed = False
    if os.path.exists(chk):
        try:
            sim.loadCheckpoint(chk); resumed = True; print(f"[{tag}] resumed")
        except Exception:
            pass
    if not resumed:
        print(f"[{tag}] platform={pname} atoms={system.getNumParticles()}; minimize", flush=True)
        sim.minimizeEnergy(maxIterations=5000)
        sim.context.setVelocitiesToTemperature(310 * unit.kelvin, SEED)
        sim.step(25000)  # NVT 100 ps
        system.addForce(mm.MonteCarloBarostat(1 * unit.bar, 310 * unit.kelvin, 25))
        sim.context.reinitialize(preserveState=True)
        sim.step(25000)  # NPT 100 ps
        with open(f"{out}/equil.pdb", "w") as fh:
            app.PDBFile.writeFile(sim.topology, sim.context.getState(getPositions=True).getPositions(), fh)
        t0 = time.time(); sim.step(2000); dt = time.time() - t0
        ns_day = (2000 * 0.004 / 1000) / (dt / 86400)
        json.dump(dict(tag=tag, platform=pname, n_atoms=system.getNumParticles(),
                       ns_per_day=round(ns_day, 1), production_ns=PROD_NS, seed=SEED,
                       ff="ff14SB/GAFF2/TIP3P", timestep_fs=4, hmr_amu=3, temperature_K=310,
                       ionic_strength_M=0.15, padding_nm=0.8), open(f"{out}/meta.json", "w"), indent=2)
        print(f"[{tag}] {ns_day:.0f} ns/day", flush=True)
    steps = int(PROD_NS * 1000 / 0.004)
    sim.reporters.append(app.DCDReporter(f"{out}/prod.dcd", 5000, append=resumed))
    sim.reporters.append(app.StateDataReporter(f"{out}/md.log", 5000, step=True, time=True,
                         potentialEnergy=True, temperature=True, density=True, speed=True, append=resumed))
    sim.reporters.append(app.CheckpointReporter(chk, 25000))
    print(f"[{tag}] PRODUCTION {steps} steps ({PROD_NS} ns)", flush=True)
    done = 0
    while done < steps:
        sim.step(min(25000, steps - done)); done += 25000
    print(f"[{tag}] DONE", flush=True)

if __name__ == "__main__":
    tags = sys.argv[1:] or ["wt", "mut"]
    os.makedirs("md", exist_ok=True)
    failed = False
    for t in tags:
        try:
            run(t)
        except Exception:
            failed = True; os.makedirs(f"md/{t}", exist_ok=True)
            tb = traceback.format_exc(); open(f"md/{t}/error.log", "w").write(tb)
            print(f"[{t}] FAILED — wrote md/{t}/error.log\n{tb}", flush=True)
    print("ALL MD DONE" if not failed else "MD FINISHED WITH ERRORS (see md/*/error.log)")
