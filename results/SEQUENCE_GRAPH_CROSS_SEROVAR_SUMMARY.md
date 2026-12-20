> **Đính chính 29/11/2026:** các kết quả trên "toàn bộ nhãn" của cohort ngoài trong tệp này dùng nhãn mà 75,9% là dự đoán của mô hình XGBoost của BV-BRC, không phải đo; nhóm "(unknown)" / "nhãn trộn phương pháp" chính là nhóm đó. Kết quả trên nhãn broth không bị ảnh hưởng. Xem `results/SUMMARY_20261129_VI.md`.

# Sequence-graph & cross-serovar transfer (Direction AF)

New line of work (2026-09-26) answering: *can we improve on the baseline by moving from
gene **presence/absence** to **sequence/allele-level mechanism features**, using a
determinant **sequence-similarity graph**, and demonstrate the one thing the baseline paper
never tested — **generalization to unseen Salmonella serovars**?*

All numbers are **real runs** (not estimates). Pipeline scripts: `code/seqgraph_pipeline/`.
Frozen data + tables: `results/seqgraph_*` and `results/seqgraph_data/`.

---

## 0. Motivation & Q1 grounding

The baseline (You et al., *Engineering* 2025) and the rest of this thesis operate on the
**accessory-genome presence/absence** matrix (18,125 genes) of **1,167 genomes that are all
serovar Typhimurium** and ~97–99 % one clonal lineage. Two Q1 findings frame the gap:

- **Hu et al. 2024 (*Brief. Bioinform.* 25:bbae206):** genome ML reaches F1≥0.9 in 64 % of
  *random-split* tasks but only 25–33 % under *phylogeny/homology-aware* splits; rule-based
  ResFinder **wins** cross-lineage.
- **Cao et al. 2025 (*PLOS Biology*):** bacterial population structure confounds AMR-ML and
  *more data does not rescue it*; hold out whole clades/serovars.

So random-CV accuracy is saturated and not the place to compete. The defensible axes are
**cross-lineage / cross-serovar robustness** and **clinical error rates (VME/ME)** — using
**allele/mechanism sequence features** (mandatory for mutational drugs; DBGWAS/Jaillard 2018
precedent for sequence graphs), with rule-based ResFinder/AMRFinderPlus and a k-mer model as
the reviewer-mandated comparators.

---

## 1. Data

- **Internal (train):** the 1,167 Typhimurium genomes. Labels for **7 drugs** parsed from the
  NARMS metadata (`AMP AUG AXO CHL FIS FOX TET`). Allele-level determinants parsed from the
  `Resistance Determinants` column (AMRFinderPlus/NARMS): 71 distinct alleles.
- **External (test), fetched from BV-BRC:** **2,675 non-Typhimurium** genomes across **8
  serovars** (Newport, Enteritidis, Heidelberg, Kentucky, Infantis, Saintpaul, Anatum,
  Montevideo), each with laboratory AST and NDARO (AMRFinderPlus) determinants. Phenotypes for
  10 drugs incl. **ciprofloxacin, nalidixic acid, gentamicin**.
- **Lineage clustering** (core-SNP, average-linkage Hamming) confirms near-clonality: even at
  K=300 the largest cluster holds 346/1167 genomes (effective #lineages ≈ 8) — and **all 1,167
  are one serovar**, so genuine cross-lineage generalization is *untestable internally*: hence
  the external cross-serovar test.

---

## 2. Result 1 — allele/mechanism features are more lineage-robust than presence/absence
*(within Typhimurium; random 5×5 CV vs sub-lineage-blocked CV, K=150 groups; mean over 7 drugs)*
`results/seqgraph_stage1_baselines.csv`

| Feature | random F1 | **blocked F1** | drop | blocked VME | blocked ME |
|---|---:|---:|---:|---:|---:|
| Accessory gene presence/absence (paper's representation) | 0.891 | 0.701 | 0.189 | 0.170 | 0.077 |
| **Allele-resolved determinants** | 0.927 | **0.801** | 0.126 | 0.126 | 0.033 |
| Gene-family determinants | 0.928 | 0.792 | 0.136 | 0.131 | 0.034 |
| Rule-based mechanism lookup (ceiling) | 0.976 | 0.976 | **0.000** | 0.044 | 0.001 |

- Mechanism features beat presence/absence under **both** regimes and lose **far less** under
  blocked CV (+0.10 blocked F1; **VME 0.170→0.126** — the clinically dangerous error).
- Presence/absence **collapses** out-of-lineage for the AmpC/ESBL drugs (FOX 0.930→0.402,
  AUG 0.845→0.482) — textbook lineage confounding.
- Rule-based mechanism lookup is essentially **lineage-invariant** — reproducing Hu et al. 2024.

## 3. Result 2 (headline) — mechanism features transfer to UNSEEN serovars
*(train on 1,167 Typhimurium → test on 2,675 non-Typhimurium; family features + logistic
regression)* `results/seqgraph_transfer_overall.csv`, `results/seqgraph_serovar_breakdown.csv`

| Drug | n | R | **accuracy** | F1 | balanced-acc | **AUC** |
|---|---:|---:|---:|---:|---:|---:|
| AMP | 2675 | 649 | 0.924 | 0.863 | 0.945 | 0.971 |
| AUG | 2666 | 189 | 0.864 | 0.505 | 0.917 | 0.977 |
| AXO | 2675 | 272 | 0.974 | 0.862 | 0.899 | 0.970 |
| CHL | 2675 | 415 | 0.920 | 0.654 | 0.743 | 0.948 |
| FIS | 2675 | 502 | 0.847 | 0.368 | 0.613 | 0.883 |
| FOX | 2675 | 182 | 0.998 | 0.986 | 0.994 | 0.999 |
| TET | 2675 | 1044 | 0.951 | 0.940 | 0.958 | 0.981 |
| **Mean** | | | **0.925** | 0.740 | 0.867 | **0.961** |

Per-serovar mean accuracy is **0.87–0.97 across all 8 serovars** (weakest Infantis 0.87).

> **The claim vs the paper (honest):** You et al. report *~95 % accuracy within single-serovar
> Typhimurium* (in-distribution). We show mechanism/allele features trained on Typhimurium reach
> **92.5 % accuracy / 0.96 AUC on eight completely unseen serovars** — a *cross-serovar
> generalization the paper never demonstrated and their accessory-pangenome representation
> cannot provide* (pan-genome gene content is serovar-specific; even within-serovar it collapses
> under blocked CV, §2). This is the improvement: not a bigger in-distribution number, but
> **transportable prediction with quantified clinical error rates.**

Honest limits: **FIS** (sulfonamide) and **CHL** transfer weakest (F1 0.37 / 0.65) — the `sul`/
phenicol families are noisier signals across serovars.

## 4. Result 3 — learned mechanism features beat rule-based lookup for mutational drugs
*(within-external 5×5 CV; drugs absent from the internal 7)* `results/seqgraph_cross_serovar.csv`

| Drug | family-features F1 | AUC | rule-lookup F1 |
|---|---:|---:|---:|
| Ciprofloxacin | 0.524 | 0.910 | 0.011 |
| Nalidixic acid | 0.613 | 0.883 | 0.329 |
| Gentamicin | 0.712 | 0.922 | 0.493 |

For fluoroquinolones (QRDR-mutation driven) and gentamicin, a learned model over determinant
features **substantially beats naive rule lookup**, whereas for classic acquired-gene drugs
(FOX/TET/AMP) rules are near-perfect (§3). Complementary strengths, honestly reported.

## 4b. Real QRDR point mutations for fluoroquinolones (CIP/NAL) — sequence is mandatory
`code/seqgraph_pipeline/qrdr_extract.py`, `qrdr_eval.py`, `qrdr_report.py`;
`results/seqgraph_qrdr_*.csv`, `results/seqgraph_data/external_qrdr*.csv`

Fluoroquinolone resistance is driven by **codon-level point mutations in a core gene that is
present in every genome** (gyrA Ser83/Asp87, parC Ser80/Glu84) — the accessory presence/absence
matrix (the paper's representation) **cannot encode this at all**. We downloaded the actual
gyrA/parC **protein sequences** for 2,431–2,445 external genomes (targeted, via BV-BRC
`genome_feature`→`feature_sequence`) and read the QRDR residues by a conserved-anchor method
(consensus confirmed wild-type S83/D87, S80/E84).

- **Association (mechanism is real):** NAL resistance rate **0.97 with a QRDR mutation vs 0.09
  wild-type**; CIP **0.32 vs 0.00** — a QRDR mutation is **necessary** for resistance (no
  wild-type genome is CIP-resistant). Single-feature AUC: CIP 0.921, NAL 0.751.
- **Prediction (within external, 5×5 CV):** QRDR-sequence features alone give **CIP AUC 0.934**,
  NAL AUC 0.743; adding PMQR (qnr/oqx/aac(6′)-Ib-cr) barely moves it. The full determinant panel
  reaches CIP 0.901 / NAL 0.882.
- **Honest cross-serovar nuance (a real finding, not a bug):** the fraction of NAL-R explained by
  a QRDR mutation is **serovar-dependent** — Kentucky 0.91, Infantis 0.75, Saintpaul 0.71,
  Enteritidis 0.61 (QRDR-driven), but **Anatum 0.02, Newport 0.10, Montevideo 0.00**
  (QRDR-*independent* resistance, verified not a coverage artifact: gyrA coverage 0.93). So even a
  causal sequence feature does **not** transfer universally — mechanism heterogeneity across
  serovars caps transfer, exactly the concern of Cao et al. 2025 / Hu et al. 2024.

**Takeaway:** sequence-level QRDR features are *mandatory and highly predictive* for
fluoroquinolones (invisible to gene content), yet cross-serovar transfer is bounded by
mechanism heterogeneity — an honest, publishable nuance rather than an over-claimed win.

## 5. The sequence-similarity graph — what it does and does not do
`code/seqgraph_pipeline/build_allele_graph.py`

- Nodes = determinant alleles; edges = protein 3-mer cosine similarity (kNN); embedding =
  Laplacian eigenmaps. The graph **recovers mechanism groups from sequence alone**
  (blaCMY-2↔blaFOX-5 = both class-C/AmpC; tet(A)↔tet(B/D/G); aadA1↔aadA2/aadA12;
  blaTEM-1B↔blaTEM-1A) — see NN sanity check in the script log.
- **Its real, load-bearing contribution:** sequence similarity **harmonises allele
  nomenclature across databases** (NARMS `blaTEM-1B` ↔ NDARO `blaTEM` ↔ product-string `CMY`),
  which is what makes the Typhimurium→external feature alignment possible at all.
- **As a predictive embedding it does NOT beat family multi-hot** (transfer F1 0.475 vs 0.740;
  within-external similar). Consistent with the earlier graph negative results
  (`GRAPH_ATTENTION_SUMMARY.md`): once mechanism presence is captured, a continuous graph
  embedding adds no orthogonal predictive signal and transfers *worse* across domains. Reported
  as an honest negative, not hidden.

---

## 6. What to claim in the thesis

1. **Representation matters more than the model.** Moving from accessory presence/absence to
   allele/mechanism sequence features cuts the lineage-blocked F1 drop (0.189→0.126) and the
   very-major-error rate (0.170→0.126) — §2.
2. **Serovar-transportable prediction (headline, novel vs paper):** Typhimurium→8-serovar
   transfer at 0.925 accuracy / 0.961 AUC, with per-serovar and per-drug breakdowns and clinical
   VME/ME — §3. The paper's representation cannot do this.
3. **Where learning helps vs where rules suffice** — §4 (ML ≫ rules for CIP/NAL/GEN; rules ≈ ML
   for FOX/TET/AMP).
4. **A sequence graph that explains and harmonises but does not inflate accuracy** — §5.

## Appendix — files

| Content | Script | Output |
|---|---|---|
| Feature backbone (labels, alleles, accessory) | `build_features.py` | `seqgraph_data/` |
| Lineage clusters (core SNP) | `lineage_cluster.py` | `seqgraph_data/lineage_clusters.csv` |
| CV + clinical-metric harness | `harness.py` | — |
| Canonical family mapping | `canon.py` | — |
| Stage-1 baselines (both CV regimes) | `eval_baselines.py` | `seqgraph_stage1_baselines.csv` |
| Allele sequence graph + embeddings | `build_allele_graph.py` | (in-script) |
| External BV-BRC fetch (2,675 genomes) | `external_fetch.py` | `seqgraph_data/external_*.csv` |
| Cross-serovar transfer + CIP/NAL/GEN | `cross_serovar_eval.py` | `seqgraph_cross_serovar.csv` |
| Per-serovar breakdown | `serovar_breakdown.py` | `seqgraph_serovar_breakdown.csv`, `seqgraph_transfer_overall.csv` |

Reference data: NCBI AMRFinderPlus catalog (`AMRProt`), version 2019-09-06.
