"""DHPS–SMX MD for Google Colab / Kaggle (CUDA). Standalone version of phase4_md.py.

Runs both complexes (wt, mut) at PROD_NS ns each on the fastest available platform (CUDA on Colab).
Inputs expected in ./inputs/ :  rec_wt.pdb rec_mut.pdb ph2_cofactor.pdb smx.smi
                                 smx_wt_seed1.pdbqt smx_mut_seed1.pdbqt
Outputs in ./md/<tag>/ :  equil.pdb prod.dcd prod.chk md.log meta.json   (resumable via prod.chk)
Force field: ff14SB / GAFF2(AM1-BCC) / TIP3P / 0.15 M NaCl, 310 K, 4 fs + HMR. Seed fixed.
"""
import os
os.environ["MPLBACKEND"] = "Agg"  # Colab sets MPLBACKEND=module://matplotlib_inline... which crashes
                                   # matplotlib when this runs as a subprocess (pulled in via openff.nagl).
import sys, json, time, subprocess
import numpy as np
from rdkit import Chem
from rdkit.Chem import AllChem
import openmm as mm
from openmm import app, unit
from openmmforcefields.generators import SystemGenerator
from openff.toolkit import Molecule

IN = "inputs"; SEED = 20261007
PROD_NS = float(os.environ.get("PROD_NS", "10"))
PADDING_NM = float(os.environ.get("PADDING_NM", "1.0"))  # shrink to 0.8 for a lighter/faster box
PH2_SMILES = "C1C(=NC2=C(N1)N=C(NC2=O)N)CO"
SMX_SMILES = open(f"{IN}/smx.smi").read().strip()

def available_platforms():
    return [mm.Platform.getPlatform(i).getName() for i in range(mm.Platform.getNumPlatforms())]

def make_simulation(topology, system, integ):
    """Try CUDA -> OpenCL -> CPU; fall through on errors like CUDA_ERROR_UNSUPPORTED_PTX_VERSION
    (OpenMM CUDA build newer than the GPU driver)."""
    names = available_platforms()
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

def mol_from_pose(pose_pdb, smiles, name, outdir):
    pose = Chem.MolFromPDBFile(pose_pdb, removeHs=True, sanitize=False)
    mol = AllChem.AssignBondOrdersFromTemplate(Chem.MolFromSmiles(smiles), pose)
    mol = Chem.AddHs(mol, addCoords=True)
    mol = Chem.MolFromMolBlock(Chem.MolToMolBlock(mol), removeHs=False)  # strip PDB hierarchy -> 1 residue
    off = Molecule.from_rdkit(mol, allow_undefined_stereo=True); off.name = name
    return off

def smx_pose_pdb(tag, outdir):
    src = f"{IN}/smx_{tag}_seed1.pdbqt"; pdb = f"{outdir}/smx_pose.pdb"
    subprocess.run(["obabel", src, "-O", pdb, "-f", "1", "-l", "1"], check=True,
                   stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
    return pdb

def run(tag):
    out = f"md/{tag}"; os.makedirs(out, exist_ok=True)
    smx = mol_from_pose(smx_pose_pdb(tag, out), SMX_SMILES, "SMX", out)
    ph2 = mol_from_pose(f"{IN}/ph2_cofactor.pdb", PH2_SMILES, "PH2", out)
    prot = app.PDBFile(f"{IN}/rec_{tag}.pdb")
    model = app.Modeller(prot.topology, prot.positions)
    for off, resn in [(smx, "LIG"), (ph2, "PTR")]:
        t = off.to_topology().to_openmm()
        for r in t.residues():
            r.name = resn
        model.add(t, off.conformers[0].to_openmm())
    sysgen = SystemGenerator(
        forcefields=["amber/ff14SB.xml", "amber/tip3p_standard.xml"],
        small_molecule_forcefield="gaff-2.11", molecules=[smx, ph2],
        forcefield_kwargs=dict(constraints=app.HBonds, rigidWater=True, removeCMMotion=True,
                               hydrogenMass=3.0 * unit.amu),
        periodic_forcefield_kwargs={"nonbondedMethod": app.PME})
    model.addSolvent(sysgen.forcefield, model="tip3p", padding=PADDING_NM * unit.nanometer,
                     ionicStrength=0.15 * unit.molar, neutralize=True)
    n_atoms = model.topology.getNumAtoms()
    system = sysgen.create_system(model.topology)
    integ = mm.LangevinMiddleIntegrator(310 * unit.kelvin, 1.0 / unit.picosecond, 0.004 * unit.picoseconds)
    integ.setRandomNumberSeed(SEED)
    sim, pname = make_simulation(model.topology, system, integ)
    sim.context.setPositions(model.positions)
    chk = f"{out}/prod.chk"; resumed = False
    if os.path.exists(chk):
        try:
            sim.loadCheckpoint(chk); resumed = True; print(f"[{tag}] resumed")
        except Exception:
            pass
    if not resumed:
        print(f"[{tag}] platform={pname} atoms={n_atoms}; minimize", flush=True)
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
        json.dump(dict(tag=tag, platform=pname, n_atoms=n_atoms, ns_per_day=round(ns_day, 1),
                       production_ns=PROD_NS, seed=SEED, ff="ff14SB/GAFF2/TIP3P", timestep_fs=4,
                       hmr_amu=3, temperature_K=310, ionic_strength_M=0.15),
                  open(f"{out}/meta.json", "w"), indent=2)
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
    import traceback
    tags = sys.argv[1:] or ["wt", "mut"]
    os.makedirs("md", exist_ok=True)
    failed = False
    for t in tags:
        try:
            run(t)
        except Exception:
            failed = True
            os.makedirs(f"md/{t}", exist_ok=True)
            tb = traceback.format_exc()
            open(f"md/{t}/error.log", "w").write(tb)   # travels back inside md_results.zip
            print(f"[{t}] FAILED — wrote md/{t}/error.log\n{tb}", flush=True)
    print("ALL MD DONE" if not failed else "MD FINISHED WITH ERRORS (see md/*/error.log)")
