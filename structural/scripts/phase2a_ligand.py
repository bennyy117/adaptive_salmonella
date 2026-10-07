"""PHASE 2a — prepare SMX (sulfamethoxazole) and the SAN (sulfanilamide, redock control) ligands.

- Fetch canonical SMILES from PubChem PUG-REST (CID 5329 sulfamethoxazole; CID 5333 sulfanilamide).
- RDKit: parse, add Hs, embed 3D (ETKDGv3, seed=0xf00d), MMFF optimise.
- Protonate at pH 7.4 with OpenBabel (SMX sulfonamide pKa~5.7 -> mostly anionic at 7.4; recorded).
- Meeko: write ligand PDBQT for Vina.
Outputs: structural/data/{smx,san}.{smi,sdf,pdbqt}
"""
import os, sys, json, subprocess, requests
REPO = "/Users/nloan/Downloads/salmonella"; DATA = f"{REPO}/structural/data"
from rdkit import Chem
from rdkit.Chem import AllChem

CIDS = {"smx": 5329, "san": 5333}
SEED = 0xf00d

def pubchem_smiles(cid):
    for prop in ("IsomericSMILES", "CanonicalSMILES", "SMILES"):
        u = f"https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/cid/{cid}/property/{prop}/TXT"
        r = requests.get(u, timeout=60)
        if r.status_code == 200 and r.text.strip():
            return r.text.strip().split("\n")[0]
    raise RuntimeError(f"PubChem SMILES fetch failed for CID {cid}")

meta = {}
for tag, cid in CIDS.items():
    smi = pubchem_smiles(cid)
    open(f"{DATA}/{tag}.smi", "w").write(smi + "\n")
    m = Chem.MolFromSmiles(smi)
    m = Chem.AddHs(m)
    params = AllChem.ETKDGv3(); params.randomSeed = SEED
    AllChem.EmbedMolecule(m, params)
    AllChem.MMFFOptimizeMolecule(m)
    sdf = f"{DATA}/{tag}.sdf"
    w = Chem.SDWriter(sdf); w.write(m); w.close()
    # protonation at pH 7.4 via obabel (writes a new sdf), then meeko to pdbqt
    sdf74 = f"{DATA}/{tag}_pH74.sdf"
    subprocess.run(["obabel", sdf, "-O", sdf74, "-p", "7.4"], check=True,
                   stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
    pdbqt = f"{DATA}/{tag}.pdbqt"
    # Meeko CLI (name differs across versions): try mk_prepare_ligand.py then meeko
    ok = False
    for cmd in (["mk_prepare_ligand.py", "-i", sdf74, "-o", pdbqt],
                ["mk_prepare_ligand", "-i", sdf74, "-o", pdbqt]):
        try:
            subprocess.run(cmd, check=True, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
            ok = True; break
        except Exception:
            continue
    if not ok:  # fallback: obabel pdbqt
        subprocess.run(["obabel", sdf74, "-O", pdbqt], check=True,
                       stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
    meta[tag] = dict(cid=cid, smiles=smi, n_heavy=m.GetNumHeavyAtoms(),
                     sdf=sdf, pdbqt=pdbqt, pdbqt_ok=os.path.exists(pdbqt))
    print(f"[{tag}] CID {cid} SMILES={smi} -> {pdbqt} ({'ok' if os.path.exists(pdbqt) else 'FAIL'})", flush=True)

json.dump(meta, open(f"{DATA}/ligand_meta.json", "w"), indent=2)
print("PHASE 2a done:", json.dumps(meta, indent=2))
