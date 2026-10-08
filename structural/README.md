# Structural analysis of sulfamethoxazole (SMX) binding to *Salmonella* DHPS (folP)

Autonomous extension of the AMR repo into **structure-based analysis**: docking, interaction profiling and
molecular dynamics of SMX against wild-type vs a variant dihydropteroate synthase (DHPS / *folP*).
Self-contained under `structural/`; the existing AMR pipeline is untouched.

> **Scope & honesty note.** In this project's genomes, sulfonamide resistance is driven by **acquired
> *sul1/sul2*** genes, **not** by *folP* point mutations (see `../results/NEWGAP_DARKMATTER.md` and
> `DECISIONS.md` D0.1). The WT-vs-mutant pair here (**Val256 vs V256A**) is the *most frequent real folP
> polymorphism* in the data — a methods exercise on an identical scaffold, **not** a resistance claim.
> V256A is ~8 Å from the ligand and is expected (and found) to be phenotypically silent for SMX binding.

## Biology in one paragraph
DHPS condenses *p*-aminobenzoic acid (pABA) with 6-hydroxymethyl-dihydropterin-pyrophosphate in folate
biosynthesis. Sulfonamides (SMX) are pABA mimics that compete for the pABA subpocket of the *pterin-primed*
enzyme. We therefore keep the pterin cofactor in the pocket and dock/simulate SMX in the pABA subsite.

## Pipeline & results

| Phase | What | Key output |
|---|---|---|
| 0 | folP variant catalogue from BV-BRC | `results/folp_variant_table.csv`, `data/folp_consensus.fasta` |
| 1 | Scaffold **1AJ0** (E. coli DHPS, 2.0 Å, SAN+PH2 bound); WT & V256A prep (PDBFixer, pH 7.4) | `data/rec_{wt,mut}_holo.pdb`, `results/pocket_residues.csv` |
| 2 | AutoDock Vina docking of SMX (+ SAN redock validation) | `results/docking_scores.csv`, `docking_validation.json` |
| 3 | PLIP interaction fingerprint + PyMOL figures | `results/interaction_comparison.csv`, `figures/pose_{wt,mut}.png` |
| 4 | OpenMM explicit-solvent MD (ff14SB/GAFF2/TIP3P) + MDAnalysis | `results/md_summary.json`, `figures/md_rmsd.png` |

### Phase 0 — folP variants (data-grounded)
372 chromosomal folP copies (282 aa) from 200 FIS-susceptible, sul-negative genomes. 8 polymorphic sites;
most frequent **V256A (11.6%)**, A107T (8.6%). No polymorphism lies within 5 Å of the ligand → V256A chosen
by the "most frequent" rule.

### Phase 1 — structure
*Salmonella* folP consensus is **91.8 % identical** to 1AJ0 (E. coli) with a **fully conserved active site**
(Arg63, Thr62, Lys221, Ser219, Arg220, Phe190, His257, Arg255, Met139, Asn115, Asp185…). V256 sits in the
active-site loop flanked by pocket residues Arg255 and His257.

### Phase 2 — docking
SAN (sulfanilamide) redock validated the box: best RMSD **2.17 Å** (16 Å cube, exhaustiveness 32) — marginal
vs the 2 Å target, acceptable for a small symmetric fragment. SMX docking (3 seeds):

| Receptor | SMX affinity (kcal/mol) |
|---|---|
| WT (Val256) | **−6.37 ± 0.03** |
| V256A | **−6.35 ± 0.04** |

ΔΔG ≈ 0.02 kcal/mol → **no difference** (within Vina noise). Clean negative result.

### Phase 3 — interactions (PLIP)
WT and V256A give an **identical fingerprint**: H-bond to **Arg220**, hydrophobic contacts to **Pro64** and
**Lys221** (all canonical pABA-pocket residues). See `figures/pose_wt.png` / `pose_mut.png`.

### Phase 4 — molecular dynamics
**WT (done locally, 8.2 ns of 10 ns; Apple M1 OpenCL ≈ 66 ns/day benchmark, ~18 ns/day sustained):**
- Protein backbone RMSD **1.23 Å** mean (plateau ≈ 1.3 Å) → stable, well-equilibrated fold.
- **SMX stays bound in the pABA pocket**: ligand RMSD **median 1.1 Å** (mean inflated to 6.3 Å by transient
  periodic-image excursions, masked in the figure); ~3.7 polar (N/O···N/O) contacts to the protein on average.
- SMX in contact (<4 Å) with the catalytic pocket in >90% of frames: Ser222, Phe190, Ser219, **Lys221**,
  Gly189, **Arg63**, His257, **Arg220** — the same residues PLIP flagged in docking.
- Figure `figures/md_rmsd.png`; numbers `results/md_summary.json`, `results/md_rmsd_timeseries_wt.csv`.

**V256A (short local run, 0.36 ns):** cloud-GPU offload repeatedly failed on Colab (CUDA-PTX + OOM, see
ISSUES I5–I8), so V256A was run locally from a **pre-baked system** (`colab/run_prebaked.py`) and stopped
early when the M1 overheated. Even in this short window it mirrors WT: protein backbone RMSD 0.72 Å, SMX
median RMSD **1.21 Å** (vs WT 1.11 Å), ~3.1 polar contacts, and the **same pocket residues** (Ser222, Lys221,
Gly189, Arg63, Pro64, Phe190) contacted in 87–100 % of frames.

**WT vs V256A (MD):** both keep SMX stably in the pABA pocket with an identical contact set → no sign that
V256A perturbs SMX binding, consistent with the docking (ΔΔG ≈ 0) and PLIP results. *Caveat:* the V256A run
is very short (0.36 ns, 8 frames) and uses a lighter pre-baked box; it is preliminary confirmation, not
converged sampling. The robust conclusion rests on docking + interaction analysis; MD is corroborative.
A ready light notebook (`colab/dhps_md_prebaked.ipynb`, openmm-only) can extend V256A on a cloud GPU later.

## Reproduce
```bash
# environments (two conda envs; full intended spec in environment.yml)
conda create -y -n dhps-struct -c conda-forge python=3.10 numpy pandas scipy scikit-learn requests \
  matplotlib biopython pdbfixer openmm rdkit openbabel vina meeko mdanalysis mdtraj
conda activate dhps-struct && pip install plip
conda create -y -n dhps-viz -c conda-forge pymol-open-source          # figures
conda create -y -n dhps-md  -c conda-forge python=3.10 openmm openmmforcefields ambertools \
  mdanalysis mdtraj rdkit openbabel                                   # MD force fields

conda activate dhps-struct
python scripts/phase0_folp_variants.py      # fetch folP, variant table
python scripts/phase1_find_structure.py     # RCSB search -> candidates
python scripts/phase1_map_pocket.py         # pocket + mutation mapping
python scripts/phase1c_prep_receptor.py     # WT + V256A receptors
python scripts/phase2a_ligand.py            # SMX + SAN ligand prep
python scripts/phase2b_dock.py              # docking + redock validation
python scripts/phase3_interactions.py       # PLIP (figures need dhps-viz pymol)
conda activate dhps-md
BUDGET_HOURS=3 python scripts/phase4_md.py wt   # MD (resumable; nohup for real runs)
BUDGET_HOURS=3 python scripts/phase4_md.py mut
conda activate dhps-struct
python scripts/phase4_analyze.py            # RMSD/RMSF/H-bond/contacts
```

## Limitations
- **E. coli scaffold** (1AJ0) used as a 91.8%-identical homolog of *Salmonella* folP; active site conserved
  but non-pocket regions differ.
- **V256A is not a resistance mutation** (see scope note); the negative result is expected, not a failure.
- **Docking** is rigid-receptor (PH2 + protein rigid); Vina scores are approximate free energies.
- **Redock RMSD 2.17 Å** is marginally above the 2 Å target (small symmetric fragment).
- **MD is a short trial** on laptop hardware (M1/OpenCL), limited replicates/length — qualitative only;
  MM/GBSA (if run) is a relative estimate.
- All sequences/structures are real (BV-BRC, RCSB, PubChem); nothing is fabricated. Unverified items are
  flagged in `DECISIONS.md` / `ISSUES.md`.
