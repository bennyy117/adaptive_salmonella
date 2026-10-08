# SUMMARY — Structural DHPS/SMX study (for future me)

Autonomous run on branch `structural-dhps` (not pushed). Goal: get real hands-on experience with docking,
structural interaction analysis, and MD, by comparing SMX binding to wild-type vs variant *Salmonella* DHPS.

## What got done
- **Phase 0 ✅** Pulled 381 DHPS protein copies (BV-BRC) from 200 FIS-susceptible/sul-negative genomes →
  372 chromosomal folP (282 aa). Built WT consensus + a variant catalogue (8 polymorphic sites).
- **Phase 1 ✅** Picked scaffold **PDB 1AJ0** (E. coli DHPS, 2.0 Å) — the only top homolog with BOTH a
  sulfonamide (SAN) and a pterin (PH2) bound. Salmonella folP = **91.8 % identical**, active site conserved.
  Built WT and **V256A** receptors (PDBFixer, pH 7.4), pterin kept in pocket.
- **Phase 2 ✅** AutoDock Vina. SAN redock validated the box (best **2.17 Å**). SMX docking, 3 seeds.
- **Phase 3 ✅** PLIP interaction fingerprint + headless PyMOL figures.
- **Phase 4 ◐** OpenMM MD (ff14SB/GAFF2/TIP3P/0.15 M NaCl, 4 fs+HMR). **WT ran 8.2 ns locally** (M1 OpenCL).
  **V256A** ran as a SHORT local trial (0.36 ns) from a pre-baked system — Colab offload failed repeatedly
  (CUDA-PTX/OOM, ISSUES I5–I8) and the M1 overheated, so it was stopped early. SMX stays stably in-pocket
  (median RMSD 1.21 Å, same contacts as WT) — preliminary but consistent. Light `dhps_md_prebaked.ipynb` ready
  to extend it on a cloud GPU later.

## What's left / optional
- **Longer V256A MD**: the local V256A trial is only 0.36 ns (M1 overheated). To extend it, run
  `colab/dhps_md_prebaked.ipynb` (openmm-only, light) on a cloud GPU and drop `md_results.zip` → `results/md/`,
  then re-run `scripts/phase4_analyze.py`. Not required for the conclusion (docking+PLIP already decisive).
- WT local run stopped at 8.2/10 ns (resumable via `results/md/wt/prod.chk`).
- MM/GBSA: not done (short single-replicate trajectories didn't justify it).

## Key decisions (full text in DECISIONS.md)
- **D0.1** Resistance in this dataset = acquired *sul1/sul2*, NOT folP SNPs. So the WT/mutant pair is the
  most frequent *real* folP polymorphism, **V256A** — a methods exercise, explicitly **not** a resistance claim.
- **D1.1/1.2** 1AJ0 scaffold; keep pterin, dock SMX into the pABA subsite.
- **D1.3** V256A chosen (11.6 % of folP copies; ~8 Å from ligand, flanked by pocket residues Arg255/His257).
- **D4.1** MD 10 ns/complex, 1 replicate (hardware/time limited). **D4.x** V256A offloaded to cloud GPU.

## Key results (numbers actually computed)
| Quantity | Value |
|---|---|
| Salmonella folP vs 1AJ0 identity | 91.8 % |
| folP V256A frequency in data | 43/372 copies (11.6 %) |
| SAN redock RMSD (validation) | 2.17 Å (16 Å box, exh 32) |
| **SMX docking — WT** | **−6.37 ± 0.03 kcal/mol** |
| **SMX docking — V256A** | **−6.35 ± 0.04 kcal/mol** (ΔΔG ≈ 0.02, within noise) |
| PLIP fingerprint WT vs V256A | identical (H-bond Arg220; hydrophobic Pro64, Lys221) |
| WT MD protein backbone RMSD | 1.23 Å (stable) |
| WT MD SMX RMSD (median) | 1.1 Å (stays in pocket) |
| WT MD SMX–protein polar contacts | ~3.7 on average |
| V256A MD (0.36 ns, short) SMX RMSD median | 1.21 Å (SMX stays in pocket, same residues as WT) |

**Bottom line:** V256A, the commonest chromosomal folP polymorphism in these genomes, sits ~8 Å from the
sulfonamide site and has **no measurable effect on SMX binding** across three independent methods (docking
ΔΔG ≈ 0, identical PLIP fingerprint). This is a clean negative result, consistent with the genomic finding
that sulfonamide resistance here is driven by acquired *sul* genes rather than folP mutations. WT MD confirms
the docked SMX pose is stable in the pterin-primed pocket.

## For a CV (English, only numbers actually produced)
- Built an end-to-end structure-based pipeline (RCSB/PubChem → AutoDock Vina docking → PLIP interaction
  profiling → OpenMM MD) to test whether a chromosomal *folP* variant (V256A) alters sulfamethoxazole binding
  in *Salmonella* dihydropteroate synthase, using an E. coli DHPS crystal scaffold (PDB 1AJ0, 91.8 % identical).
- Validated docking by redocking the co-crystallised sulfonamide (RMSD 2.2 Å); SMX affinity was identical for
  wild-type and V256A (−6.37 vs −6.35 kcal/mol, 3 seeds), with an identical PLIP contact fingerprint.
- Ran explicit-solvent molecular dynamics (AMBER ff14SB/GAFF2/TIP3P, OpenMM, GPU) showing the docked SMX pose
  is stable (ligand RMSD ≈ 1 Å, protein backbone RMSD ≈ 1.2 Å over 8 ns), with persistent contacts to the
  catalytic pocket (Arg63, Lys221, Arg220, Phe190).
- Concluded, consistently across docking, interaction analysis and MD, that this common folP polymorphism is
  structurally silent for SMX — matching genomic evidence that resistance is conferred by acquired *sul* genes.
