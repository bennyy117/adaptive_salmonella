"""PHASE 1c — prepare WT and V256A receptors from 1AJ0 using PDBFixer/OpenMM.

- Keep chain A protein + PH2 (dihydropterin cofactor, per D1.2). Remove SAN, SO4, waters.
- WT: fix missing atoms, add hydrogens at pH 7.4.
- Mutant: same, but apply V256A (PDBFixer applyMutations on chain A) before adding H.
- Record which residues/atoms were added; fixed seed not needed (deterministic).

Outputs (structural/data/):
  rec_wt.pdb, rec_mut.pdb         protein(+H) only, pH 7.4
  ph2_cofactor.pdb                 PH2 extracted (added back for docking receptor)
  rec_wt_holo.pdb, rec_mut_holo.pdb  protein(+H)+PH2 (docking/MD receptor)
Run with the dhps-struct env python.
"""
import os, sys
from pdbfixer import PDBFixer
from openmm.app import PDBFile, Modeller
from openmm import unit

REPO = "/Users/nloan/Downloads/salmonella"; DATA = f"{REPO}/structural/data"
SRC = f"{DATA}/1AJ0.pdb"

def extract_ph2(src, out):
    with open(src) as fh, open(out, "w") as o:
        for ln in fh:
            if ln.startswith("HETATM") and ln[17:20].strip() == "PH2":
                o.write(ln)
        o.write("END\n")

def build(mutate=False, tag="wt"):
    fixer = PDBFixer(filename=SRC)
    # drop all heterogens (PH2/SAN/SO4/HOH); re-add PH2 later as rigid cofactor
    fixer.removeHeterogens(keepWater=False)
    if mutate:
        # PDBFixer uses 3-letter codes: VAL-256-ALA on chain A
        fixer.applyMutations(["VAL-256-ALA"], "A")
    fixer.findMissingResidues()
    fixer.findMissingAtoms()
    fixer.addMissingAtoms()
    fixer.addMissingHydrogens(7.4)
    out = f"{DATA}/rec_{tag}.pdb"
    with open(out, "w") as fh:
        PDBFile.writeFile(fixer.topology, fixer.positions, fh)
    n_atoms = fixer.topology.getNumAtoms()
    print(f"[{tag}] wrote {out}: {n_atoms} atoms, mutate={mutate}", flush=True)
    return out

ph2 = f"{DATA}/ph2_cofactor.pdb"; extract_ph2(SRC, ph2)
print(f"extracted PH2 -> {ph2}", flush=True)

for mut, tag in [(False, "wt"), (True, "mut")]:
    rec = build(mut, tag)
    # make holo (protein+H + PH2) by concatenation (PH2 kept rigid)
    holo = f"{DATA}/rec_{tag}_holo.pdb"
    with open(holo, "w") as o:
        for ln in open(rec):
            if ln.startswith(("ATOM", "TER")):
                o.write(ln)
        for ln in open(ph2):
            if ln.startswith("HETATM"):
                o.write(ln)
        o.write("END\n")
    print(f"[{tag}] wrote holo {holo}", flush=True)

# verify V256A actually applied
import re
for tag in ["wt", "mut"]:
    res256 = [ln[17:20].strip() for ln in open(f"{DATA}/rec_{tag}.pdb")
              if ln.startswith("ATOM") and ln[22:26].strip() == "256"]
    print(f"[{tag}] residue 256 = {set(res256)}", flush=True)
print("PHASE 1c done.")
