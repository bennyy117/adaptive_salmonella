"""Pre-bake solvated, parametrised OpenMM systems LOCALLY (dhps-md env) so Colab only needs plain `openmm`.

For wt + mut: build protein+SMX+PH2, solvate (0.8 nm, 0.15 M NaCl), parametrise (ff14SB/GAFF2/TIP3P),
then serialize the System + the solvated topology/positions. Colab deserializes and runs production —
no openff / ambertools / torch / conda needed there (kills the RAM + CUDA-PTX pain).

Outputs: structural/colab/prebaked/{system_<tag>.xml.gz, complex_<tag>.pdb.gz}  + prebaked.tar.gz
"""
import os, gzip, tarfile
os.environ["MPLBACKEND"] = "Agg"
from rdkit import Chem
from rdkit.Chem import AllChem
import openmm as mm
from openmm import app, unit
from openmmforcefields.generators import SystemGenerator
from openff.toolkit import Molecule

HERE = os.path.dirname(os.path.abspath(__file__)); IN = f"{HERE}/inputs"
OUT = f"{HERE}/prebaked"; os.makedirs(OUT, exist_ok=True)
PADDING_NM = 0.8
SMX_SMILES = open(f"{IN}/smx.smi").read().strip()
PH2_SMILES = "C1C(=NC2=C(N1)N=C(NC2=O)N)CO"

def mol_from_pose(pose_pdb, smiles, name):
    pose = Chem.MolFromPDBFile(pose_pdb, removeHs=True, sanitize=False)
    mol = AllChem.AssignBondOrdersFromTemplate(Chem.MolFromSmiles(smiles), pose)
    mol = Chem.AddHs(mol, addCoords=True)
    mol = Chem.MolFromMolBlock(Chem.MolToMolBlock(mol), removeHs=False)
    off = Molecule.from_rdkit(mol, allow_undefined_stereo=True); off.name = name
    return off

def smx_pose_pdb(tag):
    import subprocess
    pdb = f"{OUT}/smx_pose_{tag}.pdb"
    subprocess.run(["obabel", f"{IN}/smx_{tag}_seed1.pdbqt", "-O", pdb, "-f", "1", "-l", "1"],
                   check=True, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
    return pdb

for tag in ("wt", "mut"):
    smx = mol_from_pose(smx_pose_pdb(tag), SMX_SMILES, "SMX")
    ph2 = mol_from_pose(f"{IN}/ph2_cofactor.pdb", PH2_SMILES, "PH2")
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
    system = sysgen.create_system(model.topology)
    # serialize system (gz) + solvated complex pdb (gz)
    with gzip.open(f"{OUT}/system_{tag}.xml.gz", "wt") as fh:
        fh.write(mm.XmlSerializer.serialize(system))
    with gzip.open(f"{OUT}/complex_{tag}.pdb.gz", "wt") as fh:
        app.PDBFile.writeFile(model.topology, model.positions, fh)
    print(f"[{tag}] {model.topology.getNumAtoms()} atoms  "
          f"system={os.path.getsize(f'{OUT}/system_{tag}.xml.gz')//1024}KB  "
          f"pdb={os.path.getsize(f'{OUT}/complex_{tag}.pdb.gz')//1024}KB", flush=True)

with tarfile.open(f"{HERE}/prebaked.tar.gz", "w:gz") as t:
    for tag in ("wt", "mut"):
        t.add(f"{OUT}/system_{tag}.xml.gz", arcname=f"system_{tag}.xml.gz")
        t.add(f"{OUT}/complex_{tag}.pdb.gz", arcname=f"complex_{tag}.pdb.gz")
print("bundle:", os.path.getsize(f"{HERE}/prebaked.tar.gz") // 1024, "KB")
