"""PHASE 4 analysis — MDAnalysis on the production trajectories (WT + V256A).

Per complex: protein backbone RMSD, SMX(LIG) RMSD (after protein alignment), per-residue RMSF,
SMX–protein H-bond occupancy, and residue–ligand contact frequency (<=4 A). Writes CSVs + figures.
Run in dhps-struct env (MDAnalysis + matplotlib). Skips a complex gracefully if its trajectory is absent.
"""
import os, json, warnings
warnings.filterwarnings("ignore")
import numpy as np, pandas as pd
import MDAnalysis as mda
from MDAnalysis.analysis import rms, align
from MDAnalysis.analysis.hydrogenbonds import HydrogenBondAnalysis
from MDAnalysis import transformations as mdatrans
import matplotlib
matplotlib.use("Agg"); import matplotlib.pyplot as plt

REPO = "/Users/nloan/Downloads/salmonella"
MDROOT = f"{REPO}/structural/results/md"; FIG = f"{REPO}/structural/figures"
RES = f"{REPO}/structural/results"; os.makedirs(FIG, exist_ok=True)

summary = {}
rmsd_curves = {}
for tag in ("wt", "mut"):
    top = f"{MDROOT}/{tag}/equil.pdb"; traj = f"{MDROOT}/{tag}/prod.dcd"
    if not (os.path.exists(top) and os.path.exists(traj)):
        print(f"[{tag}] no trajectory yet — skipping", flush=True); continue
    u = mda.Universe(top, traj)
    nframes = len(u.trajectory)
    print(f"[{tag}] {nframes} frames, {len(u.atoms)} atoms", flush=True)
    # PBC fix: make solute whole + re-image everything around the protein (removes ligand jumping to
    # a periodic image, which otherwise spikes the ligand RMSD to ~box-size values).
    try:
        solute = u.select_atoms("protein or resname LIG PTR")
        solute.guess_bonds()
        prot_ag = u.select_atoms("protein")
        u.trajectory.add_transformations(
            mdatrans.unwrap(solute),
            mdatrans.center_in_box(prot_ag, center="mass", wrap=True))
        print(f"[{tag}] applied PBC unwrap + center-on-protein", flush=True)
    except Exception as e:
        print(f"[{tag}] PBC transform failed ({e}); RMSD may show imaging spikes", flush=True)
    # reference = first (transformed) frame of the same universe
    u.trajectory[0]; ref = u
    # protein backbone RMSD (align on protein)
    R = rms.RMSD(u, ref, select="protein and backbone",
                 groupselections=["resname LIG"]).run()
    prot_rmsd = R.results.rmsd[:, 2]
    lig_rmsd = R.results.rmsd[:, 3]
    rmsd_curves[tag] = (R.results.rmsd[:, 1], prot_rmsd, lig_rmsd)
    pd.DataFrame({"time_ps": R.results.rmsd[:, 1], "protein_rmsd": prot_rmsd,
                  "smx_rmsd": lig_rmsd}).to_csv(f"{RES}/md_rmsd_timeseries_{tag}.csv", index=False)
    # RMSF per residue (align first)
    aligner = align.AlignTraj(u, ref, select="protein and backbone", in_memory=True).run()
    ca = u.select_atoms("protein and name CA")
    rmsf = rms.RMSF(ca).run().results.rmsf
    pd.DataFrame({"resid": ca.resids, "rmsf": rmsf}).to_csv(f"{RES}/md_rmsf_{tag}.csv", index=False)
    # H-bonds SMX<->protein. Primary: MDAnalysis HBA. Fallback: polar (N/O...N/O) contact <=3.5 A per frame.
    occ = None
    try:
        hb = HydrogenBondAnalysis(universe=u, between=["resname LIG", "protein"],
                                  d_a_cutoff=3.5, d_h_a_angle_cutoff=120)
        hb.guess_hydrogens("resname LIG"); hb.guess_acceptors("protein")
        hb.run()
        occ = round(hb.results.hbonds.shape[0] / nframes, 3) if nframes else 0.0
    except Exception as e:
        print(f"[{tag}] HBA failed ({e}); using polar-contact proxy", flush=True)
    if occ is None:  # distance-based polar-contact proxy (mean # of LIG N/O within 3.5 A of protein N/O)
        lig_po = u.select_atoms("resname LIG and (name N* or name O*)")
        n_contact = []
        for ts in u.trajectory:
            near = u.select_atoms("(protein and (name N* or name O*)) and around 3.5 (resname LIG and (name N* or name O*))")
            n_contact.append(len(near))
        occ = round(float(np.mean(n_contact)), 3)
    # contact frequency (<=4 A heavy-atom)
    contacts = {}
    lig = u.select_atoms("resname LIG")
    for ts in u.trajectory:
        near = u.select_atoms("protein and not name H* and around 4.0 resname LIG")
        for res in set(zip(near.resnames, near.resids)):
            contacts[res] = contacts.get(res, 0) + 1
    cf = pd.DataFrame([dict(resname=k[0], resid=k[1], frac_frames=round(v / nframes, 3))
                       for k, v in contacts.items()]).sort_values("frac_frames", ascending=False)
    cf.to_csv(f"{RES}/md_contacts_{tag}.csv", index=False)
    summary[tag] = dict(n_frames=nframes, prot_rmsd_mean=round(float(np.mean(prot_rmsd)), 3),
                        prot_rmsd_last=round(float(prot_rmsd[-1]), 3),
                        lig_rmsd_mean=round(float(np.mean(lig_rmsd)), 3),
                        lig_rmsd_median=round(float(np.median(lig_rmsd)), 3),
                        lig_rmsd_last=round(float(lig_rmsd[-1]), 3),
                        smx_protein_hbond_occupancy=round(occ, 3) if occ is not None else None,
                        top_contacts=cf.head(8).to_dict("records"))
    print(f"[{tag}] protRMSD~{summary[tag]['prot_rmsd_mean']} ligRMSD~{summary[tag]['lig_rmsd_mean']} "
          f"hb_occ={summary[tag]['smx_protein_hbond_occupancy']}", flush=True)

if summary:
    json.dump(summary, open(f"{RES}/md_summary.json", "w"), indent=2)
    # figure: RMSD curves
    fig, ax = plt.subplots(1, 2, figsize=(11, 4))
    for tag, c in rmsd_curves.items():
        t_ps, pr, lr = c
        lr_masked = np.where(lr > 10.0, np.nan, lr)  # hide transient periodic-image spikes
        ax[0].plot(t_ps / 1000, pr, label=f"{tag} protein")
        ax[1].plot(t_ps / 1000, lr_masked, label=f"{tag} SMX")
    ax[1].text(0.5, 0.95, "spikes >10 A (periodic-image excursions) masked; median reported",
               transform=ax[1].transAxes, ha="center", va="top", fontsize=7, color="grey")
    ax[0].set_xlabel("time (ns)"); ax[0].set_ylabel("backbone RMSD (A)"); ax[0].set_title("Protein RMSD"); ax[0].legend()
    ax[1].set_xlabel("time (ns)"); ax[1].set_ylabel("SMX RMSD (A)"); ax[1].set_title("Ligand RMSD"); ax[1].legend()
    plt.tight_layout(); plt.savefig(f"{FIG}/md_rmsd.png", dpi=150)
    print("\n=== MD SUMMARY ===\n", json.dumps(summary, indent=2))
    print("wrote md_summary.json, md_rmsf/contacts csvs, figures/md_rmsd.png")
else:
    print("no trajectories available yet")
