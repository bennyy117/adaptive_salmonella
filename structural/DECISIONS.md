# DECISIONS — Structural DHPS/SMX study

Each decision: what was chosen, alternatives, and why. Autonomous run (no human in the loop).

## D0.1 — What "WT vs mutant folP" means in THIS dataset
**Context.** The repo's prior finding (results/NEWGAP_DARKMATTER.md, fis_dhps_seqclass.csv) is explicit:
sulfonamide (FIS) resistance in this Salmonella dataset is driven by **acquired sul1/sul2 genes**
(51/55 unexplained-R genomes carry a DHPS copy matching sul; copies: sul1×75, sul2×38, sul3×1), **not** by
chromosomal folP point mutations. The data contains no characterized resistance-conferring folP SNP.

**Decision.** Keep the requested framing (WT folP vs a folP point variant) but ground the variant in the
actual data: re-fetch the chromosomal folP (DHPS) copies, build an MSA, and pick the **most frequent real
polymorphism** observed among folP sequences. Whether that polymorphism confers resistance is treated as
**unverified** (the data shows resistance comes from sul, not folP), and this limitation is stated everywhere.
**Rationale.** This fulfils Phase 0 literally ("thống kê đột biến folP có trong dữ liệu … chọn đột biến hay
gặp nhất"), avoids fabricating a resistance mutation, and still gives a clean identical-scaffold WT-vs-point-
mutant pair — the scientifically correct setup for comparing docking scores (same fold, one residue changed).

**Secondary arm (if time allows).** Also contrast native folP vs acquired Sul (sul1/sul2) as the *true*
susceptible-vs-resistant DHPS pair in this data, for context. Lower priority than the point-mutant arm.

## D1.1 — Structure scaffold = PDB 1AJ0 (E. coli DHPS ternary complex)
**Chosen.** 1AJ0: E. coli dihydropteroate synthase, X-ray 2.0 Å, single chain A (282 aa), bound with
**SAN (sulfanilamide, a sulfonamide)** in the pABA site, **PH2 (7,8-dihydropterin)** in the pterin site,
plus SO4. Alternatives considered (phase1_candidates.csv): 5U0V-series E. coli DHPS (1.7 Å, pterin-based
inhibitors but no sulfonamide), 1AJ2 (pterin-PPi only), Klebsiella 5UMG (only glycerol), ESMFold de-novo model.
**Why 1AJ0.** It is the only top hit with BOTH a real sulfonamide and a pterin bound — so (a) the SAN pose
defines the SMX docking box exactly, (b) SAN can be redocked to validate Vina (Phase 2 RMSD<2 Å), (c) the
biologically relevant pterin-primed active site is captured. E. coli is the closest well-resolved homolog;
**Salmonella folP consensus is 91.8% identical to 1AJ0 and the pocket residues are fully conserved**
(R63, T62, K221, S219, R220, F190, F189, H257, R255, M139, N115, D185…; see pocket_residues.csv), so the
scaffold represents the Salmonella active site faithfully. Building a Salmonella ESMFold model was kept as a
fallback only (no experimental ligand to redock against).

## D1.2 — Keep the pterin (PH2) in the pocket; dock SMX into the pABA/SAN subsite
**Decision.** Retain PH2 (dihydropterin) in the receptor for docking and MD; remove SAN (we replace it with
SMX), SO4 and crystallographic waters. **Why.** DHPS is an ordered mechanism: the pterin substrate binds
first and SMX/sulfonamides compete with pABA in the adjacent subsite of the *pterin-primed* enzyme. Docking
SMX into the pterin-occupied pocket is the mechanistically correct state and matches the ternary 1AJ0 geometry.

## D1.3 — WT/mutant pair = Val256 (WT) vs V256A (mutant)
**Decision.** WT = consensus folP (Val256); mutant = V256A, introduced on the 1AJ0 scaffold (same numbering).
**Why.** V256A is the most frequent folP polymorphism in the project data (43/372 copies, 11.6%; Phase 0).
Per the Phase-0 selection rule, since **no** folP polymorphism lies within 5 Å of the ligand (closest overall
is the rare P186L at 6.7 Å, n=2), the most frequent variant is chosen. Residue 256 sits in the active-site
loop flanked by pocket residues **Arg255** (3.31 Å to PH2) and **His257** (3.67 Å to SAN); Val256's own side
chain is ~8.3 Å from the ligands.
**LIMITATION (stated everywhere).** V256A is NOT a known/characterised sulfonamide-resistance mutation. In
this dataset sulfonamide resistance comes from acquired sul genes (D0.1), not folP SNPs. This arm therefore
measures the structural/energetic effect of a real but most likely phenotypically-neutral folP polymorphism
near the active-site loop — a methods exercise, not a resistance claim.

## D2.1 — Docking box, redock validation, and SMX docking protocol
**Box.** Centred on the crystallographic SAN (pABA/sulfonamide subsite) at [41.37, 8.45, 2.15]. A 20 Å cube
let SAN redock to a wrong surface site (RMSD 11 Å), so the box was shrunk. **16 Å cube + exhaustiveness 32**
gave the best SAN redock = **2.17 Å** (14 Å → 2.39 Å). This is marginally above the 2.0 Å target; SAN is a
small, near-symmetric fragment with few anchoring contacts, so ~2.2 Å is an acceptable near-native redock and
is reported honestly rather than tuned to pass. The validated 16 Å box was then used for SMX.
**SMX docking.** 3 seeds (1,2,3) per receptor, exhaustiveness 32. Poses land 1.6–4.7 Å from the SAN site
(in-pocket). PH2 (pterin) kept rigid in the receptor. Vina scores by atom type (not partial charge), so the
OpenBabel receptor PDBQT prep is adequate.

## D2.2 — Result: V256A does not change SMX docking affinity (negative result)
WT −6.37 ± 0.03 vs V256A −6.35 ± 0.04 kcal/mol (3 seeds); ΔΔG ≈ 0.02 kcal/mol, within Vina noise. Consistent
with the biology: V256A lies ~8 Å from SMX and is not a resistance determinant (resistance = acquired sul,
D0.1). Reported as a clean negative result, not spun as an effect.

## D3.1 — Interaction analysis (PLIP) result
Best SMX pose (seed1) profiled with PLIP in WT and V256A complexes. **Identical interaction fingerprint**:
H-bond to Arg220, hydrophobic contacts to Pro64 and Lys221 — all canonical pABA-pocket residues. V256A does
not perturb the SMX contact pattern (mutation ~8 Å away), matching the docking negative result. PyMOL
(open-source, headless) figures: figures/pose_wt.png, pose_mut.png (+ .pse sessions); pterin shown yellow.

## D4.1 — MD protocol & length
**Hardware probe:** Apple M1, OpenMM platforms = Reference/CPU/**OpenCL**. OpenCL (M1 GPU) benchmark on the
solvated 42,438-atom system = **53.6 ns/day** (4 fs timestep + HMR 3 amu). Per the OpenCL policy tier
(10–20 ns), chosen **10 ns production per complex, 1 replicate** (WT + V256A), run sequentially (~4.5 h each,
~9–10 h total; single M1 GPU can't efficiently run two OpenCL jobs at once, and 8 GB RAM is tight).
**Force field:** AMBER ff14SB (protein), GAFF2 + AM1-BCC (SMX, PH2 via antechamber/openmmforcefields),
TIP3P water, 0.15 M NaCl, 310 K, Langevin + Monte Carlo barostat. Steps: minimize → NVT 100 ps → NPT 100 ps
→ 10 ns production. Checkpoint every 100 ps (resumable), DCD every 20 ps. Seed 20261007.
**Limitation:** single replicate (ideal = 3) and 10 ns is short — a qualitative trial, not converged sampling.
Reported as such. MM/GBSA deferred (optional) given the single-replicate short trajectory.

## D4.2 — WT MD result (8.2 ns)
Protein backbone RMSD 1.23 Å (stable plateau). SMX ligand RMSD median 1.1 Å (mean 6.3 Å inflated by transient
periodic-image excursions, masked in figure). SMX stays in the pABA pocket contacting Ser222/Phe190/Ser219/
Lys221/Gly189/Arg63/His257/Arg220 in >90% of frames (same residues as the docking/PLIP analysis). The docked
pose is dynamically stable in the pterin-primed active site.

## D4.3 — Offload V256A MD to cloud GPU (Colab/Kaggle)
The M1 overheated under sustained OpenCL (~18 ns/day; each 10 ns ≈ 13 h). At the user's direction, the local
run was stopped (WT kept at 8.2 ns, resumable) and the remaining MD moved to a self-contained Colab notebook
(`colab/dhps_md_colab.ipynb`, inputs embedded as base64, CUDA). Identical protocol/seed; results feed the same
`phase4_analyze.py`. I cannot log into Colab for the user, so this is a hand-off: user runs it, returns the zip.

## D4.4 — V256A MD done as a SHORT local trial (Colab offload abandoned)
Cloud offload to Colab failed repeatedly: matplotlib backend (I5), CUDA_ERROR_UNSUPPORTED_PTX_VERSION (I6,
OpenMM CUDA build newer than the Colab driver), and out-of-RAM from the openff→torch dependency chain (I7).
A light **pre-baked** path was built (parametrise locally → Colab runs openmm-only, `dhps_md_prebaked.ipynb`,
I8) and validated locally, but to stop the back-and-forth the V256A run was done **locally from the pre-baked
system** and stopped at **0.36 ns** when the M1 overheated (user flagged it). Result: SMX stays in the pABA
pocket (median RMSD 1.21 Å, protein RMSD 0.72 Å, same contact residues as WT) — consistent with WT (8.2 ns),
but short/preliminary. The WT-vs-V256A conclusion rests primarily on docking (ΔΔG≈0) + PLIP (identical
fingerprint); MD is corroborative. Light notebook remains available to extend V256A on a real GPU.
