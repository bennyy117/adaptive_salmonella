"""PHASE 1b — map Salmonella folP polymorphisms onto the 1AJ0 (E. coli DHPS) scaffold and
identify binding-pocket residues (within 5 A of the bound sulfanilamide SAN and dihydropterin PH2).

Outputs:
  structural/results/pocket_residues.csv       1AJ0 residues lining the SAN/PH2 pocket
  structural/results/mutation_mapping.csv       Salmonella folP polymorphisms -> 1AJ0 numbering + pocket distance
  structural/results/phase1b_summary.json
Picks the final WT/mutant pair: the folP polymorphism nearest the pocket (else most frequent).
"""
import os, json, warnings
warnings.filterwarnings("ignore")
import numpy as np
from Bio.PDB import PDBParser
from Bio.Align import PairwiseAligner
from Bio.Data.IUPACData import protein_letters_3to1 as t31
t31 = {k.upper(): v for k, v in t31.items()}

REPO = "/Users/nloan/Downloads/salmonella"
DATA = f"{REPO}/structural/data"; RES = f"{REPO}/structural/results"
consensus = open(f"{DATA}/folp_consensus.fasta").read().split("\n")[1].strip()

p = PDBParser(QUIET=True)
st = p.get_structure("1AJ0", f"{DATA}/1AJ0.pdb")
chain = st[0]["A"]

# protein residues (ordered) + ligand atoms
res_list, seq, resnums = [], [], []
lig_atoms = []  # (resname, atom coords)
for r in chain:
    het = r.id[0]
    if het == " ":  # standard residue
        nm = r.resname.upper()
        if nm in t31:
            res_list.append(r); seq.append(t31[nm]); resnums.append(r.id[1])
    elif r.resname.strip() in ("SAN", "PH2"):
        for a in r:
            lig_atoms.append((r.resname.strip(), a.coord))
seq = "".join(seq)
print(f"1AJ0 chain A: {len(seq)} residues, resnum {resnums[0]}..{resnums[-1]}", flush=True)
print(f"ligand atoms: SAN={sum(1 for n,_ in lig_atoms if n=='SAN')} PH2={sum(1 for n,_ in lig_atoms if n=='PH2')}", flush=True)

# --- pocket residues: min distance from residue (any atom) to any SAN or PH2 atom <= 5 A ---
lig_san = np.array([c for n, c in lig_atoms if n == "SAN"])
lig_ph2 = np.array([c for n, c in lig_atoms if n == "PH2"])
pocket = []
for r in res_list:
    coords = np.array([a.coord for a in r])
    dmin = lambda L: float(np.min(np.linalg.norm(coords[:, None, :] - L[None, :, :], axis=2))) if len(L) else 1e9
    dsan, dph2 = dmin(lig_san), dmin(lig_ph2)
    if min(dsan, dph2) <= 5.0:
        pocket.append(dict(resnum=r.id[1], resname=r.resname, aa=t31.get(r.resname.upper(), "X"),
                           dist_SAN=round(dsan, 2), dist_PH2=round(dph2, 2)))
import pandas as pd
pock = pd.DataFrame(pocket).sort_values("dist_SAN")
pock.to_csv(f"{RES}/pocket_residues.csv", index=False)
print(f"\npocket residues (<=5 A of SAN/PH2): {len(pock)}")
print(pock.to_string(index=False))

# --- align Salmonella consensus to 1AJ0 seq; map consensus position -> 1AJ0 resnum ---
aligner = PairwiseAligner()
aligner.mode = "global"; aligner.open_gap_score = -10; aligner.extend_gap_score = -0.5
aligner.substitution_matrix = __import__("Bio.Align.substitution_matrices", fromlist=["load"]).load("BLOSUM62")
aln = aligner.align(consensus, seq)[0]
idA = aln.indices[0]; idB = aln.indices[1]  # columns -> index into consensus / seq (or -1)
identical = sum(1 for a, b in zip(idA, idB) if a >= 0 and b >= 0 and consensus[a] == seq[b])
aligned_cols = sum(1 for a, b in zip(idA, idB) if a >= 0 and b >= 0)
pct_id = round(100 * identical / aligned_cols, 1)
print(f"\nSalmonella folP vs 1AJ0 (E. coli): {pct_id}% identity over {aligned_cols} aligned residues", flush=True)
# map consensus index (0-based) -> 1AJ0 resnum
cons2pdb = {}
for a, b in zip(idA, idB):
    if a >= 0 and b >= 0:
        cons2pdb[a] = resnums[b]

pocket_resnums = set(pock["resnum"])
# --- map polymorphisms ---
vt = pd.read_csv(f"{RES}/folp_variant_table.csv")
# collapse to one row per position (dominant variant)
vt = vt.sort_values("count", ascending=False).drop_duplicates("position")
rows = []
for _, v in vt.iterrows():
    cpos = int(v["position"]) - 1  # 0-based in consensus
    pdbnum = cons2pdb.get(cpos)
    in_pocket = pdbnum in pocket_resnums if pdbnum else False
    dmin_pocket = None
    if pdbnum:
        rr = pock[pock["resnum"] == pdbnum]
        dmin_pocket = float(rr[["dist_SAN", "dist_PH2"]].min().min()) if len(rr) else None
        if dmin_pocket is None:
            # distance even if not within 5A: compute to pocket
            for r in res_list:
                if r.id[1] == pdbnum:
                    coords = np.array([a.coord for a in r])
                    alllig = np.array([c for _, c in lig_atoms])
                    dmin_pocket = round(float(np.min(np.linalg.norm(coords[:, None, :] - alllig[None, :, :], axis=2))), 2)
    rows.append(dict(sal_position=int(v["position"]), consensus_aa=v["consensus_aa"], variant_aa=v["variant_aa"],
                     count=int(v["count"]), freq=float(v["freq"]), pdb1AJ0_resnum=pdbnum,
                     pdb_resname=(dict(zip(resnums, seq)).get(pdbnum) if pdbnum else None),
                     in_pocket_5A=bool(in_pocket), dist_to_ligand=dmin_pocket))
mm = pd.DataFrame(rows).sort_values(["in_pocket_5A", "freq"], ascending=[False, False])
mm.to_csv(f"{RES}/mutation_mapping.csv", index=False)
print("\n=== Salmonella folP polymorphisms mapped to 1AJ0 ===")
print(mm.to_string(index=False))

# --- choose WT/mutant ---
pocket_muts = mm[mm["in_pocket_5A"]]
if len(pocket_muts):
    chosen = pocket_muts.iloc[0]; reason = "nearest pocket (within 5 A of SAN/PH2)"
else:
    # nearest to ligand overall, else most frequent
    with_d = mm.dropna(subset=["dist_to_ligand"])
    if len(with_d):
        chosen = with_d.sort_values("dist_to_ligand").iloc[0]; reason = "closest to ligand (none within 5 A)"
    else:
        chosen = mm.sort_values("freq", ascending=False).iloc[0]; reason = "most frequent (mapping/pocket distance unavailable)"

summary = dict(scaffold_pdb="1AJ0", scaffold_organism="Escherichia coli",
               resolution_A=2.0, ligands=["SAN (sulfanilamide)", "PH2 (7,8-dihydropterin)", "SO4"],
               identity_Salmonella_vs_1AJ0_pct=pct_id, n_pocket_residues=len(pock),
               chosen_mutation=dict(salmonella=f"{chosen['consensus_aa']}{chosen['sal_position']}{chosen['variant_aa']}",
                                    pdb1AJ0_resnum=(None if chosen["pdb1AJ0_resnum"] is None else int(chosen["pdb1AJ0_resnum"])),
                                    freq=float(chosen["freq"]), in_pocket_5A=bool(chosen["in_pocket_5A"]),
                                    dist_to_ligand=(None if chosen["dist_to_ligand"] is None else float(chosen["dist_to_ligand"])),
                                    reason=reason))
json.dump(summary, open(f"{RES}/phase1b_summary.json", "w"), indent=2, default=str)
print("\n=== CHOSEN PAIR ===")
print(json.dumps(summary["chosen_mutation"], indent=2, default=str))
print("\nwrote pocket_residues.csv, mutation_mapping.csv, phase1b_summary.json")
