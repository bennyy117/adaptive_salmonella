# UniMIC-ESM2: Drug-Catalog-Free Conformal MIC Prediction Across Bacterial Orders and Continents

[![Automated Audit](https://img.shields.io/badge/Automated%20Audit-104%2F104%20PASS-00867D)](#reproducing-the-full-audit)
[![Preregistered Rounds](https://img.shields.io/badge/Preregistered%20Rounds-HAV--HBE%20(96%20tests)-003366)](RESEARCH_HISTORY_README.md)
[![Blind External MICs](https://img.shields.io/badge/Blind%20External-26%2C780%20MICs%20%7C%203%20Orders-B81D24)](#key-highlights)

Official repository for **`UniMIC-ESM2`** — a drug-mapping catalog-free, CPU-efficient censored ordinal Minimum Inhibitory Concentration (MIC) prediction framework with distribution-free covariate-shift conformal guarantees across bacterial genera, orders, continents, and collection years.

> **Full Experiment History, Failed Attempts & Consolidated Archive:** All prior project phases (Adaptive Feature Fusion, STRING GCN collapse diagnostics, 3D DHPS molecular dynamics, Manuscript 2, and all 96 preregistered tests across `HAV–HBE` including every failed experiment and negative result) are consolidated in **[RESEARCH_HISTORY_README.md](RESEARCH_HISTORY_README.md)**.

---

## Key Highlights

- **Drug-mapping catalog-free protein homology graph (`ESM-2 150M HomGraph`):** Eliminates manual gene-to-drug mapping tables (using standard automated RefSeq/NDARO ORF protein annotation only), achieving **2.12% VME** (`46/2,172`; `97.88%` resistant sensitivity, `83.05%` confident susceptible clearance), **0.9847 S/R AUROC**, **91.51% two-sided coverage**, and **−0.9606 nats LL** across 10 unseen *Salmonella* serovars (`14,683` MICs), while transferring **4/5** strictly held-out resistance gene families (`LOFO`, vs. `0/5` for 3-mer and discrete baselines) and cutting VME **20–23×** relative to fair unweighted tree ensembles.
- **Source-free unsupervised `SelfCoreDecouple`:** Achieves **225/225 (100.0%) biological precision** on intrinsic chromosomal core loci across **four target genera and three bacterial orders** (*E. coli* `blaEC`, *K. pneumoniae* `SHV/OKP/LEN/FosA/RND`, *A. baumannii* `ADC/OXA-51`, *P. aeruginosa* `PDC/OXA-50/APH/FosA/CatB7`) with **zero acquired carbapenemase false positives** and zero phenotypic labels.
- **Domain-robust ordinal MIC & conformal calibration (`AdaptiveTransfer` + `SelfTau` + `w_prog_ess`):** Prevents cross-species negative transfer via nested 3-fold CV, eliminates narrow commercial AST panel cutpoint explosion across four continents (`−2.289 → −1.355` nats; `+11.85` nats on EU → NA nalidixic acid; `6/6` drugs under synthetic Vitek causal ablation), and restores collapsed four-continent conformal coverage from **76.48% to 90.50%** on wide, flat sensitivity plateaus.
- **Multi-order generalization & modular `QRDR/Porin` extension:** Blindly validated across **26,780 unique external laboratory broth-dilution MICs** spanning **4,503 deduplicated genomes, 5 bacterial genera, 3 bacterial orders** (*Enterobacterales*, *Moraxellales*, *Pseudomonadales*), and **669 RefSeq proteins**. Appending 8 label-blind `gyrA`/`parC`/porin features adds **+0.404 nats LL** and **+4.34 pp EA** on prospective 2013–2022 *E. coli* temporal shift while driving *E. coli* ciprofloxacin VME to **0.00%**.

---

## Repository Structure

```text
adaptive_salmonella/
├── README.md                          # Project overview (this page)
├── RESEARCH_HISTORY_README.md         # Single consolidated history of all phases, merged READMEs & failed experiments
├── requirements_unimic.txt            # Python dependencies
├── data/                              # External metadata
├── code/
│   ├── gr1_mic/                       # 59 core UniMIC-ESM2 scripts (cleaned: 1 lowercase Vietnamese comment/function)
│   └── seqgraph_pipeline/canon.py     # Gene-name canonicalizer used by hag_dac_trung.py
├── results/
│   ├── ban_thao_3_unimic/             # Q1 Manuscript 3 DOCX, Supplementary Info, 7 figures, tables, study guide
│   ├── ban_thao_2_mic/                # Manuscript 2 artifacts (verified by soat_ban_thao_2.py)
│   ├── du_doan_tat_ca.csv             # Immutable Manuscript 2 ledger [993, 311]
│   └── mic_* / gr1_* / seqgraph_data  # Clean cohorts, preregistrations & 11 independent verify_ha*.py suites
└── submission_final_unimic/           # Final HUST SoICT GR2 report (PDF + LaTeX) & slides (PPTX + PDF)
```

---

## Reproducing the Full Audit

Install dependencies (`pip install -r requirements_unimic.txt`) and run the single-command automated audit (~20 seconds on a standard laptop CPU):

```bash
python code/gr1_mic/soat_ban_thao_3.py
```

Expected output:
```text
so cai tu chu HAV..HBE: 96 phep thu that, 64 dat, 32 truot (du bao truot 23.55)
so phep kiem ban thao 3: 104 (dat 104, lech 0)
TAT CA KHOP
```
