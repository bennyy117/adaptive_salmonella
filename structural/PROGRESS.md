# PROGRESS — Structural DHPS/SMX study

Autonomous run. Branch `structural-dhps`. Started 2026-10-07.
Hardware: Apple M1, 8 cores, 8 GB RAM (no CUDA GPU → MD will be short, see DECISIONS).

| Phase | Status | Notes | Wall-time |
|---|---|---|---|
| 0 Read repo + mutation stats | DONE | 200 genomes→381 DHPS copies; 372 folP(282aa); 8 polymorphic sites | ~2 min |
| 1 Structure prep | DONE | 1AJ0 (E.coli DHPS, 2.0Å, SAN+PH2); 91.8% id to Salmonella; WT vs V256A built | ~10 min |
| 2 Docking (Vina) | DONE | SAN redock best 2.17Å; SMX WT −6.37±0.03 vs V256A −6.35±0.04 kcal/mol (ns) | ~25 min |
| 3 Interaction (PLIP/PyMOL) | DONE | identical fingerprint WT=MUT: Hbond Arg220, hydrophobic Pro64/Lys221 | ~5 min |
| 4 MD (OpenMM) | DONE (WT 8.2ns; V256A 0.36ns short) | both SMX stable in pocket (RMSD 1.11 vs 1.21Å, same residues) | WT ~2h |
| 5 Synthesis | DONE | README + SUMMARY written; colab/ package for V256A MD | ~15 min |

## Log
- 2026-10-07: created branch `structural-dhps`, `structural/` tree, `environment.yml`.
- 2026-10-07: launched `conda env create` (env `dhps-struct`) in background → `logs/env_create.log`.
- 2026-10-07: confirmed internet OK (BV-BRC API 200, RCSB 200). Old scratchpad seq caches gone → must re-fetch.
- 2026-10-07: PHASE 0 done. folP consensus (282 aa) = WT target. Top folP polymorphisms: V256A (11.6%),
  A107T (8.6%), A109T (1.3%), P186L (0.5%). These are natural polymorphisms; none known to confer resistance
  (resistance in this dataset = acquired sul, see DECISIONS D0.1). Binding-pocket proximity decided in Phase 1.

- 2026-10-08: PHASE 4 WT MD 8.2 ns done (M1 OpenCL). Machine overheated on sustained GPU → stopped before
  V256A; built self-contained Colab notebook (colab/) to run both 10 ns on CUDA. PBC-fixed analysis:
  protein RMSD 1.23 Å, SMX median RMSD 1.1 Å, ~3.7 polar contacts, pocket contacts >90% frames.
- 2026-10-08: PHASE 5 done — README.md + SUMMARY.md. Pending: user runs colab notebook for V256A MD, then
  re-run phase4_analyze.py for the full WT-vs-V256A MD comparison.
