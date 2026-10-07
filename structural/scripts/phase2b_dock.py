"""PHASE 2b — AutoDock Vina docking of SMX into WT and V256A DHPS (+ SAN redock validation).

- Receptor PDBQT via OpenBabel rigid prep from rec_{wt,mut}_holo.pdb (protein + PH2 cofactor kept rigid).
  (Vina scores by atom type, not partial charge, so OpenBabel Gasteiger charges are irrelevant here.)
- Box: centred on the crystallographic SAN (sulfanilamide) in 1AJ0 = the pABA/sulfonamide subsite; 20 A cube.
- Validation: redock SAN into WT; heavy-atom RMSD(best pose, crystal) target < 2 A. If fail, shrink box + raise
  exhaustiveness and retry (recorded either way).
- Dock SMX into WT and mutant, 3 seeds each (seeds 1,2,3), exhaustiveness 16; report mean +/- sd of top affinity.
Outputs: structural/results/docking_scores.csv, docking_validation.json; poses in structural/results/poses/.
"""
import os, sys, json, subprocess
import numpy as np
from vina import Vina
from scipy.optimize import linear_sum_assignment

REPO = "/Users/nloan/Downloads/salmonella"; DATA = f"{REPO}/structural/data"
RES = f"{REPO}/structural/results"; POSE = f"{RES}/poses"; os.makedirs(POSE, exist_ok=True)

def san_center(src=f"{DATA}/1AJ0.pdb"):
    xs = [(float(l[30:38]), float(l[38:46]), float(l[46:54]))
          for l in open(src) if l.startswith("HETATM") and l[17:20].strip() == "SAN"]
    a = np.array(xs); return a.mean(0), a  # center, crystal coords

def make_receptor(tag):
    rec = f"{DATA}/rec_{tag}_holo.pdb"; out = f"{DATA}/rec_{tag}.pdbqt"
    subprocess.run(["obabel", rec, "-O", out, "-xr", "--partialcharge", "gasteiger"],
                   check=True, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
    return out

def heavy_coords_pdbqt(path, model=1):
    """read coords + elements of a given MODEL from a pdbqt (heavy atoms only)."""
    xs, el, cur = [], [], 0
    for l in open(path):
        if l.startswith("MODEL"):
            cur = int(l.split()[1])
        elif l.startswith(("ATOM", "HETATM")) and (cur == model or cur == 0):
            e = l[76:78].strip() or l[12:16].strip()[0]
            if e.upper().startswith("H"):
                continue
            xs.append((float(l[30:38]), float(l[38:46]), float(l[46:54]))); el.append(e.upper()[:1])
    return np.array(xs), el

def rmsd_match(cryst, pose_xyz, pose_el):
    # crystal SAN heavy-atom coords (all non-H); match by nearest with element-agnostic Hungarian
    n = min(len(cryst), len(pose_xyz))
    D = np.linalg.norm(cryst[:, None, :] - pose_xyz[None, :, :], axis=2)
    ri, ci = linear_sum_assignment(D)
    return float(np.sqrt((D[ri, ci] ** 2).mean()))

center, san_cryst = san_center()
san_cryst_heavy = san_cryst  # SAN in 1AJ0 has no explicit H
BOX = [20.0, 20.0, 20.0]
print(f"box center {center.round(2).tolist()} size {BOX}", flush=True)

recs = {t: make_receptor(t) for t in ("wt", "mut")}
print("receptors:", recs, flush=True)

def dock(rec_pdbqt, lig_pdbqt, seed, exhaust=16, box=BOX, nposes=9):
    v = Vina(sf_name="vina", seed=seed, verbosity=0)
    v.set_receptor(rec_pdbqt)
    v.set_ligand_from_file(lig_pdbqt)
    v.compute_vina_maps(center=list(center), box_size=box)
    v.dock(exhaustiveness=exhaust, n_poses=nposes)
    return v

# --- validation: redock SAN into WT; keep the BEST attempt and its box for SMX docking ---
attempts = []
best = None
for attempt, (bx, ex) in enumerate([([16, 16, 16], 32), ([14, 14, 14], 48), (BOX, 16)]):
    v = dock(recs["wt"], f"{DATA}/san.pdbqt", seed=1, exhaust=ex, box=bx)
    out = f"{POSE}/san_redock_wt_a{attempt}.pdbqt"; v.write_poses(out, n_poses=5, overwrite=True)
    e = v.energies(n_poses=5)
    pxyz, pel = heavy_coords_pdbqt(out, model=1)
    r = rmsd_match(san_cryst_heavy, pxyz, pel)
    print(f"  SAN redock attempt {attempt}: box={bx} exh={ex} top_affinity={e[0][0]:.2f} RMSD={r:.2f}", flush=True)
    rec_a = dict(attempt=attempt, box=bx, exhaustiveness=ex, top_affinity=float(e[0][0]), rmsd=float(r))
    attempts.append(rec_a)
    if best is None or r < best["rmsd"]:
        best = rec_a
    if r < 2.0:
        break
val = dict(best=best, all_attempts=attempts, target_rmsd=2.0, passed=bool(best["rmsd"] < 2.0),
           note="SAN (sulfanilamide) is a small, near-symmetric fragment with few anchoring contacts; "
                "best redock RMSD used to validate pocket + box for SMX docking.")
json.dump(val, open(f"{RES}/docking_validation.json", "w"), indent=2)
print("validation best:", best, flush=True)

# use the best-validated box for SMX docking (so SMX is confined to the pABA/sulfonamide pocket)
SMXBOX = best["box"]; SMXEXH = 32
print(f"SMX docking box={SMXBOX} exhaustiveness={SMXEXH}", flush=True)

# --- dock SMX into WT and mutant, 3 seeds ---
san_centroid = san_cryst.mean(0)
rows = []
for tag in ("wt", "mut"):
    for seed in (1, 2, 3):
        v = dock(recs[tag], f"{DATA}/smx.pdbqt", seed=seed, exhaust=SMXEXH, box=SMXBOX)
        out = f"{POSE}/smx_{tag}_seed{seed}.pdbqt"; v.write_poses(out, n_poses=9, overwrite=True)
        e = v.energies(n_poses=9)
        pxyz, _ = heavy_coords_pdbqt(out, model=1)
        pose_to_pocket = float(np.linalg.norm(pxyz.mean(0) - san_centroid))
        rows.append(dict(ligand="SMX", receptor=tag, seed=seed, top_affinity=float(e[0][0]),
                         pose_centroid_to_SANsite_A=round(pose_to_pocket, 2), pose_file=out))
        print(f"  SMX {tag} seed{seed}: {e[0][0]:.2f} kcal/mol  (pose->pocket {pose_to_pocket:.1f} A)", flush=True)

import pandas as pd
df = pd.DataFrame(rows); df.to_csv(f"{RES}/docking_scores.csv", index=False)
summ = df.groupby("receptor")["top_affinity"].agg(["mean", "std", "min"]).round(3)
print("\n=== SMX docking affinity (kcal/mol, lower=better) ===")
print(summ.to_string())
summ.to_csv(f"{RES}/docking_summary.csv")
print("\nPHASE 2b done.")
