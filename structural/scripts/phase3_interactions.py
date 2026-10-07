"""PHASE 3 — PLIP interaction profiling of the best SMX pose in WT vs V256A, + PyMOL figure.

- Build complex PDB = receptor holo (protein + PH2) + best SMX pose (lowest-energy, seed 1) as HETATM LIG.
- Run PLIP (library) -> hydrogen bonds, hydrophobic, salt bridges, pi-stacking, pi-cation per residue.
- Per-residue comparison table WT vs mutant.
- PyMOL (open-source, headless) renders each pocket to PNG and saves a .pse session.
Outputs: structural/results/plip_{wt,mut}.csv, interaction_comparison.csv; figures/pose_{wt,mut}.png, sessions.
"""
import os, sys, json, subprocess, collections
REPO = "/Users/nloan/Downloads/salmonella"; DATA = f"{REPO}/structural/data"
RES = f"{REPO}/structural/results"; FIG = f"{REPO}/structural/figures"; POSE = f"{RES}/poses"
os.makedirs(FIG, exist_ok=True)

def best_pose_to_pdb(tag):
    """extract MODEL 1 (best) from smx_{tag}_seed1.pdbqt -> pdb HETATM LIG chain Z."""
    src = f"{POSE}/smx_{tag}_seed1.pdbqt"; pdb = f"{DATA}/smx_{tag}_best.pdb"
    subprocess.run(["obabel", src, "-O", pdb, "-f", "1", "-l", "1"],
                   check=True, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
    # rewrite as HETATM, resname LIG, chain Z, resid 900
    out = []
    for l in open(pdb):
        if l.startswith(("ATOM", "HETATM")):
            l = "HETATM" + l[6:17] + "LIG Z 900" + l[26:]
        if l.startswith(("HETATM", "END")):
            out.append(l)
    open(pdb, "w").writelines(out)
    return pdb

def make_complex(tag):
    lig = best_pose_to_pdb(tag)
    comp = f"{DATA}/complex_{tag}.pdb"
    with open(comp, "w") as o:
        for l in open(f"{DATA}/rec_{tag}_holo.pdb"):
            if l.startswith(("ATOM", "HETATM", "TER")):
                o.write(l)
        for l in open(lig):
            if l.startswith("HETATM"):
                o.write(l)
        o.write("END\n")
    return comp

def run_plip(comp):
    from plip.structure.preparation import PDBComplex
    mol = PDBComplex(); mol.load_pdb(comp); mol.analyze()
    rows = []
    for key, site in mol.interaction_sets.items():
        if site.ligand.hetid != "LIG":
            continue
        for hb in site.hbonds_ldon + site.hbonds_pdon:
            rows.append(("hbond", hb.resnr, hb.restype, round(hb.distance_ad, 2)))
        for hc in site.hydrophobic_contacts:
            rows.append(("hydrophobic", hc.resnr, hc.restype, round(hc.distance, 2)))
        for sb in site.saltbridge_lneg + site.saltbridge_pneg:
            rows.append(("saltbridge", sb.resnr, sb.restype, round(sb.distance, 2)))
        for pi in site.pistacking:
            rows.append(("pistack", pi.resnr, pi.restype, round(pi.distance, 2)))
        for pc in site.pication_laro + site.pication_paro:
            rows.append(("pication", pc.resnr, pc.restype, round(pc.distance, 2)))
    return rows

import pandas as pd
allcmp = {}
for tag in ("wt", "mut"):
    comp = make_complex(tag)
    rows = run_plip(comp)
    df = pd.DataFrame(rows, columns=["type", "resnr", "restype", "distance"])
    df.to_csv(f"{RES}/plip_{tag}.csv", index=False)
    allcmp[tag] = df
    print(f"[{tag}] {len(df)} interactions: {dict(collections.Counter(df['type']))}", flush=True)

# per-residue comparison
def keyset(df):
    return {(r.type, r.resnr, r.restype) for r in df.itertuples()}
kw, km = keyset(allcmp["wt"]), keyset(allcmp["mut"])
comp_rows = []
for k in sorted(kw | km, key=lambda x: (x[1], x[0])):
    comp_rows.append(dict(type=k[0], resnr=k[1], restype=k[2],
                          in_WT=k in kw, in_MUT=k in km))
cmpdf = pd.DataFrame(comp_rows)
cmpdf.to_csv(f"{RES}/interaction_comparison.csv", index=False)
print("\n=== WT vs V256A interaction comparison ===")
print(cmpdf.to_string(index=False))

# PyMOL figures
for tag in ("wt", "mut"):
    pml = f"{DATA}/_fig_{tag}.pml"
    open(pml, "w").write(f"""
load {DATA}/complex_{tag}.pdb, cx
hide everything
bg_color white
show cartoon, polymer
color grey80, polymer
select lig, resn LIG
select ptr, resn PH2
select pocket, byres (polymer within 5 of lig)
show sticks, lig
show sticks, ptr
show sticks, pocket
color marine, lig
color yellow, ptr
util.cbag("pocket")
set cartoon_transparency, 0.5
orient lig
zoom lig, 8
set ray_opaque_background, 0
ray 1400, 1000
png {FIG}/pose_{tag}.png, dpi=150
save {FIG}/pose_{tag}.pse
""")
    try:
        subprocess.run(["pymol", "-cq", pml], check=True, timeout=300,
                       stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
        print(f"[{tag}] PyMOL figure -> figures/pose_{tag}.png", flush=True)
    except Exception as e:
        print(f"[{tag}] PyMOL failed: {e}", flush=True)
print("\nPHASE 3 done.")
