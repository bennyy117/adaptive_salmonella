# UniMIC-ESM2: Drug-Catalog-Free Protein Language Model Homology Graphs with Self-Decoupled Core Filtering, Threshold-Geometry Regularization, and Covariate-Shift Conformal MIC Prediction

[![Verification Audit](https://img.shields.io/badge/Automated%20Audit-104%2F104%20PASS-00867D)](#reproducing-the-full-audit)
[![Preregistered Rounds](https://img.shields.io/badge/Preregistered%20Rounds-HAV--HBE%20(96%20tests)-153866)](#preregistered-experimental-progression)

Repository accompanying Manuscript 3: **"UniMIC-ESM2: Drug-Catalog-Free Protein Language Model Homology Graphs with Self-Decoupled Core Filtering, Threshold-Geometry Regularization, and Covariate-Shift Conformal MIC Prediction Across Bacterial Genera, Orders, and Continents."**

---

## Key Highlights

- **Drug-mapping catalog-free representation (`ESM-2 150M HomGraph`):** Eliminates manual gene-to-drug mapping tables and allele rules (using standard RefSeq/NDARO ORF protein annotation only), achieving **46/2,172 VME (2.12%; 97.88% resistant sensitivity, 83.05% confident clearance of susceptible isolates)**, **0.9847 S/R AUROC**, **91.51% coverage**, and **−0.9606 LL** across 10 unseen *Salmonella* serovars (14,683 MICs), while transferring **4/5 strictly held-out resistance gene families** (0/5 for 3-mer and discrete baselines).
- **Source-free unsupervised `SelfCoreDecouple`:** Achieves **225/225 (100.0%) biological precision** on intrinsic chromosomal core loci across **four target genera and three bacterial orders** (*E. coli* `blaEC`, *K. pneumoniae* `SHV/OKP/LEN/FosA/RND`, *A. baumannii* `ADC/OXA-51`, *P. aeruginosa* `PDC/OXA-50/APH/FosA/CatB7`) with **0 acquired plasmid or carbapenemase false positives**.
- **Source-free `SelfTau` + `w_prog_ess`:** Cures narrow commercial AST panel cutpoint collapse across four real cross-continent deployments (**−2.289 → −1.355 nats**, `+11.85` nats on EU → NA nalidixic acid; causally confirmed across 6/6 drugs under synthetic Vitek censoring) and restores collapsed unweighted coverage from **76.48% to 90.50%**, sitting on broad flat sensitivity plateaus.
- **Multi-order generalization & modular `QRDR/Porin` extension:** Validated blindly across **26,780 unique external broth-dilution MICs** spanning **4,503 genomes, 5 bacterial genera, 3 bacterial orders** (*Enterobacterales*, *Moraxellales*, *Pseudomonadales*), and **669 RefSeq proteins**. Appending 8 unsupervised `gyrA`/`parC`/porin features adds **+0.404 nats LL** and **+4.34 pp EA** on prospective 2013–2022 *E. coli* shift while driving *E. coli* ciprofloxacin VME to **0.00%**.

---

## Manuscript & Submission Package

All publication-ready deliverables reside in [`results/ban_thao_3_unimic/`](results/ban_thao_3_unimic/):

| Artifact | Path |
|---|---|
| Main Manuscript (Word, 7,355 body words, 40 sequential refs, 8 tables, 7 figures) | `results/ban_thao_3_unimic/MANUSCRIPT_3_UNIMIC_Q1.docx` |
| Supplementary Information (Tables S1–S7, per-drug breakdowns, DOME-ML/TRIPOD+AI, 96-test ledger) | `results/ban_thao_3_unimic/SUPPLEMENTARY_INFO_UNIMIC_Q1.docx` |
| Cover Letter & Reviewer Response Preparation | `results/ban_thao_3_unimic/COVER_LETTER_ENGINEERING_EN.md`, `REVIEWER_RESPONSE_PREP_EN.md` |
| Publication Figures 1–7 (300 DPI PNG + Vector PDF + Source CSVs) | `results/ban_thao_3_unimic/hinh_1_*.png` .. `hinh_7_*.png` |
| Cumulative 96-Test Preregistration Ledger (`HAV–HBE`) | `results/ban_thao_3_unimic/so_cai_tong_hop_HAV_HBE.csv` |

---

## Installation & Reproducing the Full Audit

Tested on Python 3.13 (CPU-only laptop; no GPU required):

```bash
pip install -r requirements_unimic.txt
```

### One-Command Full Repository Verification (~20 seconds)
Independently verifies all 104 manuscript checks (tables, figure CSVs, statistical tests, editorial/typography gates, 96-test ledger) AND runs all **12 independent verification suites** (`verify_hbe` .. `verify_hau` + Manuscript 2 `soat_ban_thao_2.py` 218/218):

```bash
python code/gr1_mic/soat_ban_thao_3.py
```

Expected final lines:
```text
so cai tu chu HAV..HBE: 96 phep thu that, 64 dat, 32 truot (du bao truot 23.55)
so phep kiem ban thao 3: 104 (dat 104, lech 0)
TAT CA KHOP
```

### Rebuilding Figures & Word Documents from Verified CSVs
```bash
python code/gr1_mic/ve_ban_thao_3.py
python code/gr1_mic/dong_goi_docx_bt3.py
```

---

## Preregistered Experimental Progression (`HAV` → `HBE`)

Every round locked an immutable `PREREGISTRATION_<ROUND>.md` file prior to model fitting:

| Round | Focus | Results Folder | Verifier |
|---|---|---|---|
| `HAV` | Frozen ESM-2 35M Homology Graph + ChemBERTa-2 Cross-Attention | `results/mic_esm2_homgraph_20270225/` | `verify_hav.py` (78/78) |
| `HAW` | ESM-2 150M Scaling, `w_prog_ess` Conformal & Strict LOFO (4/5 families) | `results/mic_prog_scale_20270226/` | `verify_haw.py` (31/31) |
| `HAX` | Blind Cross-Genus Validation (*E. coli* & *K. pneumoniae*; 183 new proteins) | `results/mic_cross_genus_20270227/` | `verify_hax.py` (49/49) |
| `HAY` | Unsupervised Core Masking & Few-Shot Curves (`n_lab = 0 → 200`) | `results/mic_coremask_fewshot_20270228/` | `verify_hay.py` (18/18) |
| `HAZ` | Source-Free `SelfCoreDecouple`, Nested-CV `AdaptiveTransfer` & 4-Continent Shift | `results/mic_unified_adaptive_20270301/` | `verify_haz.py` (19/19) |
| `HBA` | Source-Free `SelfTau` Spacing Prior & Causal Vitek-Card Censoring Ablation | `results/mic_tauprior_panel_20270302/` | `verify_hba.py` (18/18) |
| `HBB` | Unified `UniMIC-ESM2` Champion Curves (`n = 0 → 200` + 6-Regime Coverage) | `results/mic_unimic_final_20270303/` | `verify_hbb.py` (15/15) |
| `HBC` | Community ML Baselines, Cross-Order *A. baumannii* & Prospective Temporal Shift | `results/mic_q1_reviewer_proof_20270304/` | `verify_hbc.py` (17/17) |
| `HBD` | Fair Unweighted ML (`class_weight=None`), `GBDT_on_ESM2` & Sensitivity Plateaus | `results/mic_q1_fair_sensitivity_20270305/` | `verify_hbd.py` (13/13) |
| `HBE` | Modular `QRDR/Porin`, 6-Drug CRAB *A. baumannii* & 3rd-Order *P. aeruginosa* | `results/mic_q1_hbe_extensions_20270306/` | `verify_hbe.py` (21/21) |

*(Note: Large `>40 MB` intermediate per-residue ESM-2 `.npz` caches are excluded from git via `.gitignore` and can be regenerated deterministically via `code/gr1_mic/hav_trich_esm2.py` and `code/gr1_mic/hax_lay_du_lieu.py`; all mean embeddings `*.npy` and cleaned MIC/protein tables are included directly.)*
