"""PHASE 4 — explicit-solvent MD of the SMX–DHPS complex (WT or V256A) with OpenMM.

Force fields: AMBER ff14SB (protein), GAFF2 (SMX + PH2 cofactor via openmmforcefields), TIP3P water,
0.15 M NaCl. HMR (3 amu) + 4 fs timestep. Steps: minimize -> NVT (100 ps) -> NPT (100 ps) -> production.
Production length is auto-sized from a short benchmark and a wall-clock budget (BUDGET_HOURS, default 4 h);
on CPU this is an explicit short "trial run" per the hardware policy. Checkpointed + resumable.

Usage:  python phase4_md.py <wt|mut>
Env:    BUDGET_HOURS (float, default 4), MD_PLATFORM (optional override: CUDA/OpenCL/CPU)
Outputs (structural/results/md/<tag>/):  equil.pdb, prod.dcd, prod.chk, md.log, meta.json
"""
import os, sys, json, time
import numpy as np
from rdkit import Chem
from rdkit.Chem import AllChem
import openmm as mm
from openmm import app, unit
from openmmforcefields.generators import SystemGenerator
from openff.toolkit import Molecule

tag = sys.argv[1] if len(sys.argv) > 1 else "wt"
assert tag in ("wt", "mut")
REPO = "/Users/nloan/Downloads/salmonella"; DATA = f"{REPO}/structural/data"
OUT = f"{REPO}/structural/results/md/{tag}"; os.makedirs(OUT, exist_ok=True)
SEED = 20261007
BUDGET_H = float(os.environ.get("BUDGET_HOURS", "4"))

SMX_SMILES = open(f"{DATA}/smx.smi").read().strip()
PH2_SMILES = "C1C(=NC2=C(N1)N=C(NC2=O)N)CO"  # RCSB chemcomp PH2 (7,8-dihydropterin), C7H9N5O2

def mol_from_pose(pose_pdb, smiles, name):
    """RDKit mol with docked/crystal coords + correct bond orders (template) + Hs -> openff Molecule.
    Round-trips through a MolBlock to strip PDB residue metadata, else added Hs land in a separate
    residue and the OpenFF template matcher splits the ligand into two unmatchable residues."""
    pose = Chem.MolFromPDBFile(pose_pdb, removeHs=True, sanitize=False)
    templ = Chem.MolFromSmiles(smiles)
    mol = AllChem.AssignBondOrdersFromTemplate(templ, pose)
    mol = Chem.AddHs(mol, addCoords=True)
    mol = Chem.MolFromMolBlock(Chem.MolToMolBlock(mol), removeHs=False)  # drop PDB hierarchy -> 1 residue
    sdf = f"{OUT}/{name}.sdf"; w = Chem.SDWriter(sdf); w.write(mol); w.close()
    offmol = Molecule.from_rdkit(mol, allow_undefined_stereo=True)
    offmol.name = name
    return offmol, sdf

def best_smx_pose():
    # extract MODEL1 of seed1 pose to pdb
    import subprocess
    src = f"{REPO}/structural/results/poses/smx_{tag}_seed1.pdbqt"; pdb = f"{OUT}/smx_pose.pdb"
    subprocess.run(["obabel", src, "-O", pdb, "-f", "1", "-l", "1"], check=True,
                   stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
    return pdb

def pick_platform():
    want = os.environ.get("MD_PLATFORM")
    names = [mm.Platform.getPlatform(i).getName() for i in range(mm.Platform.getNumPlatforms())]
    if want and want in names:
        return mm.Platform.getPlatformByName(want)
    for p in ("CUDA", "OpenCL", "CPU"):
        if p in names:
            return mm.Platform.getPlatformByName(p)
    return mm.Platform.getPlatformByName("Reference")

# ---------- build molecules ----------
smx_off, _ = mol_from_pose(best_smx_pose(), SMX_SMILES, "SMX")
ph2_off, _ = mol_from_pose(f"{DATA}/ph2_cofactor.pdb", PH2_SMILES, "PH2")
print(f"[{tag}] SMX {smx_off.n_atoms} atoms, PH2 {ph2_off.n_atoms} atoms", flush=True)

# ---------- assemble complex (protein + SMX + PH2) ----------
prot = app.PDBFile(f"{DATA}/rec_{tag}.pdb")
model = app.Modeller(prot.topology, prot.positions)
for off, resn in [(smx_off, "LIG"), (ph2_off, "PTR")]:
    off_top = off.to_topology().to_openmm()
    for r in off_top.residues():
        r.name = resn
    pos = off.conformers[0].to_openmm()
    model.add(off_top, pos)
print(f"[{tag}] complex atoms before solvent: {model.topology.getNumAtoms()}", flush=True)

# ---------- system generator ----------
platform = pick_platform(); pname = platform.getName()
ff_kwargs = dict(constraints=app.HBonds, rigidWater=True, removeCMMotion=True,
                 hydrogenMass=3.0 * unit.amu)
sysgen = SystemGenerator(
    forcefields=["amber/ff14SB.xml", "amber/tip3p_standard.xml"],
    small_molecule_forcefield="gaff-2.11",
    molecules=[smx_off, ph2_off],
    forcefield_kwargs=ff_kwargs,
    periodic_forcefield_kwargs={"nonbondedMethod": app.PME},
)
model.addSolvent(sysgen.forcefield, model="tip3p", padding=1.0 * unit.nanometer,
                 ionicStrength=0.15 * unit.molar, neutralize=True)
n_atoms = model.topology.getNumAtoms()
print(f"[{tag}] solvated atoms: {n_atoms}; platform={pname}", flush=True)
system = sysgen.create_system(model.topology)

integ = mm.LangevinMiddleIntegrator(310 * unit.kelvin, 1.0 / unit.picosecond, 0.004 * unit.picoseconds)
integ.setRandomNumberSeed(SEED)
sim = app.Simulation(model.topology, system, integ, platform)
sim.context.setPositions(model.positions)

chk = f"{OUT}/prod.chk"; dcd = f"{OUT}/prod.dcd"; logf = f"{OUT}/md.log"
resumed = False
PROD_STEPS = None
if os.path.exists(chk):
    try:
        sim.loadCheckpoint(chk); resumed = True
        print(f"[{tag}] resumed from checkpoint", flush=True)
    except Exception as e:
        print(f"[{tag}] checkpoint load failed ({e}); restarting", flush=True)

if not resumed:
    print(f"[{tag}] minimizing...", flush=True)
    sim.minimizeEnergy(maxIterations=5000)
    sim.context.setVelocitiesToTemperature(310 * unit.kelvin, SEED)
    # NVT 100 ps
    print(f"[{tag}] NVT 100 ps...", flush=True); sim.step(25000)
    # NPT 100 ps
    system.addForce(mm.MonteCarloBarostat(1 * unit.bar, 310 * unit.kelvin, 25))
    sim.context.reinitialize(preserveState=True)
    print(f"[{tag}] NPT 100 ps...", flush=True); sim.step(25000)
    with open(f"{OUT}/equil.pdb", "w") as fh:
        app.PDBFile.writeFile(sim.topology, sim.context.getState(getPositions=True).getPositions(), fh)

    # ---------- benchmark to size production ----------
    t0 = time.time(); sim.step(2000); dt = time.time() - t0
    ns_per_day = (2000 * 0.004 / 1000) / (dt / 86400)
    budget_ns = ns_per_day * (BUDGET_H / 24.0)
    if os.environ.get("PROD_NS"):
        PROD_NS = float(os.environ["PROD_NS"])        # explicit override for a deterministic run length
    else:
        PROD_NS = float(max(1.0, min(50.0, budget_ns)))
    PROD_STEPS = int(PROD_NS * 1000 / 0.004)
    json.dump(dict(tag=tag, platform=pname, n_atoms=n_atoms, ns_per_day=round(ns_per_day, 2),
                   budget_hours=BUDGET_H, production_ns=round(PROD_NS, 2), seed=SEED,
                   ff="ff14SB/GAFF2/TIP3P", timestep_fs=4, hmr_amu=3, temperature_K=310,
                   ionic_strength_M=0.15),
              open(f"{OUT}/meta.json", "w"), indent=2)
    print(f"[{tag}] benchmark {ns_per_day:.1f} ns/day -> production {PROD_NS:.1f} ns ({PROD_STEPS} steps)", flush=True)
    if os.environ.get("SMOKE"):
        print(f"[{tag}] SMOKE test OK (build+equil+benchmark passed); exiting before production.", flush=True)
        sys.exit(0)

# reporters (append if resuming)
sim.reporters.append(app.DCDReporter(dcd, 5000, append=resumed))
sim.reporters.append(app.StateDataReporter(logf, 5000, step=True, time=True, potentialEnergy=True,
                     temperature=True, density=True, speed=True, append=resumed))
sim.reporters.append(app.CheckpointReporter(chk, 25000))

if PROD_STEPS is None:  # resumed run: read planned steps
    meta = json.load(open(f"{OUT}/meta.json"))
    PROD_STEPS = int(meta["production_ns"] * 1000 / 0.004)

# run production in chunks (checkpoints already periodic)
print(f"[{tag}] PRODUCTION {PROD_STEPS} steps...", flush=True)
done = 0
CHUNK = 25000
while done < PROD_STEPS:
    sim.step(min(CHUNK, PROD_STEPS - done)); done += CHUNK
print(f"[{tag}] PHASE 4 MD done.", flush=True)
