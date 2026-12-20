> **Đính chính 29/11/2026:** các kết quả trên "toàn bộ nhãn" của cohort ngoài trong tệp này dùng nhãn mà 75,9% là dự đoán của mô hình XGBoost của BV-BRC, không phải đo; nhóm "(unknown)" / "nhãn trộn phương pháp" chính là nhóm đó. Kết quả trên nhãn broth không bị ảnh hưởng. Xem `results/SUMMARY_20261129_VI.md`.

# Nhật ký thí nghiệm qua đêm (2026-09-28 → 29)

*Bản ghi lab-notebook, KHÔNG phải report khóa luận. Chạy tự động toàn bộ roadmap còn lại
(Ưu tiên 1–3). Mọi số là chạy thật. Script trong `code/seqgraph_pipeline/exp_*.py`,
số liệu trong `results/`. Đọc kèm `ASSESSMENT_AND_ROADMAP.md` và `STATISTICAL_VALIDATION_C4.md`.*

Tổng quan hạng mục đã đóng: **C4** (đã xong trước), **C13, C11, C7, C12, C3, C9, C2** (đêm nay).

---

## Exp A — C13: MIC regression + essential agreement (±1 dilution)
Script `exp_mic.py` · `results/mic_essential_agreement.csv` · RandomForest, repeated 5×5 CV, bootstrap CI.

Metric lâm sàng mạnh (Nguyen 2019). Mechanism (allele determinants) vs accessory presence.

| | Essential agreement (EA, ±1 dilution) | exact | RMSE (dilutions) |
|---|---:|---:|---:|
| **Mechanism (allele)** | **0.969** (mọi thuốc 0.92–0.99) | 0.810 | 0.499 |
| Accessory presence | 0.944 | 0.784 | 0.607 |

→ **WIN mới:** mechanism đạt EA trung bình 0.969, mọi thuốc vượt ngưỡng chấp nhận FDA/CLSI (≥90%),
cao hơn accessory. Metric này paper gốc không có; so trực tiếp Nguyen 2019 (~92%). TET/AXO EA 0.98–0.99.

## Exp C — C11: model robustness của transfer
Script `exp_models.py` · `results/transfer_model_robustness.csv` · LR/RF/XGB, Typh→8 serovar.

| Model | family_multihot (acc/F1/AUC) | seq_graph_embed (acc/F1/AUC) |
|---|---|---|
| LR | 0.925 / 0.740 / **0.961** | 0.651 / 0.476 / 0.792 |
| RF | 0.931 / 0.669 / 0.922 | 0.723 / 0.425 / 0.901 |
| XGB | **0.940 / 0.762** / 0.906 | 0.677 / 0.493 / 0.837 |

→ Kết luận transfer **không phải artifact của LR**. family_multihot cao ở cả 3 model; seq_graph_embed
thua ở cả 3. XGB nhỉnh accuracy/F1 (0.940/0.762), LR tốt nhất AUC (0.961).

## Exp B — C7: per-serovar LOSO + de-bias prevalence
Script `exp_loso.py` · `results/transfer_loso_prevalence.csv` · sens/spec (prevalence-independent) + PPV@10%.

| Drug | sens (=1−VME) | spec (=1−ME) | AUC | PPV@10% | NPV@10% |
|---|---:|---:|---:|---:|---:|
| AMP | 0.988 | 0.903 | 0.971 | 0.53 | 0.999 |
| AUG | 0.979 | 0.856 | 0.977 | 0.43 | 0.997 |
| AXO | 0.805 | 0.993 | 0.970 | 0.93 | 0.979 |
| CHL | **0.487** | 1.000 | 0.948 | 0.99 | 0.946 |
| FIS | **0.237** | 0.989 | 0.883 | 0.70 | 0.921 |
| FOX | 0.989 | 0.999 | 0.999 | 0.99 | 0.999 |
| TET | 0.993 | 0.923 | 0.981 | 0.59 | 0.999 |
| **Mean** | 0.783 | 0.952 | — | 0.736 | — |

→ **De-bias honest:** specificity đồng đều cao, nhưng sensitivity rất lệch — CHL 0.49, FIS 0.24
(bỏ sót ca kháng). Ở prevalence lâm sàng 10%, mô hình là **rule-out tốt (NPV≥0.92)** nhưng PPV hạn
chế cho một số thuốc. Accuracy 0.925 lạc quan hơn thực tế lâm sàng (đúng cảnh báo Cao 2025). CI per-serovar trong CSV.

## Exp D — C12: bipartite genome–determinant GNN
Script `exp_gnn.py` · `results/transfer_bipartite_gnn.csv` · GraphSAGE, cạnh genome–họ + họ–họ (tương đồng 3-mer).

| | acc | F1 | AUC |
|---|---:|---:|---:|
| Bipartite GNN | 0.870 | 0.519 | 0.914 |
| family_multihot (LR) | **0.925** | **0.740** | **0.961** |

→ **Negative có chứng minh, kiến trúc MỚI:** dù cho graph "cơ hội tốt nhất" (cạnh họ–họ nối allele
biến thể external về allele đã biết), GNN vẫn thua multihot. AUC per-drug cao nhưng calibration/threshold
kém cross-domain. Kết luận "graph không giúp" nay vững qua cả embedding (cũ) và GNN có huấn luyện.

## Exp E — C3: pangenome PGFam portable vs mechanism (định lượng collapse)
Script `exp_pgfam.py` · `results/loso_pangenome_vs_mechanism.csv` · leave-one-serovar-out, EXTERNAL-only.

*(Ghi chú: chỉ 8/1167 genome NARMS Typh map được BV-BRC → không dựng pangenome nội bộ; làm LOSO
external-only với 884 genome, 9636 PGFam ≥5 genome, chi2 top-300.)*

| Representation (LOSO cross-serovar) | acc | F1 | bacc | AUC |
|---|---:|---:|---:|---:|
| **mechanism_family** | **0.907** | **0.734** | **0.855** | 0.914 |
| pangenome_PGFam (reference-free) | 0.872 | 0.549 | 0.791 | 0.894 |

→ **C3 định lượng xong:** pangenome presence/absence transfer **kém hơn hẳn** mechanism cross-serovar
(ΔF1 +0.185, thắng 48/70 ô drug×serovar, Wilcoxon p≈0). Claim "presence/absence sập cross-serovar"
nay là **số đo, không còn định tính**. (Collapse chủ yếu ở F1/threshold; AUC gần nhau → pangenome xếp
hạng ổn nhưng operating-point không chuyển được sang serovar mới.)

## Exp F — C9: mở rộng panel QRDR (gyrB, parE, marR, acrR)
Script `exp_qrdr_extend.py` · `results/qrdr_extended_association.csv`, `qrdr_extended_serovar.csv`.

Điều tra kháng NAL "không do gyrA/parC" (nuance §4b). Variant = allele không-đồng-thuận.

- **CIP:** 0% kháng khi gyrA/parC wild-type — kể cả có biến thể gyrB/parE/efflux. gyrA/parC là
  **gatekeeper tuyệt đối** cho ciprofloxacin. Panel mở rộng không thêm gì cho CIP.
- **NAL, giải thích ca QRDR-độc-lập theo serovar:**

| Serovar | n NAL-R | % gyrA/parC-WT trong R | % ca WT có cơ chế mở rộng |
|---|---:|---:|---:|
| Enteritidis | 103 | 0.54 | **0.98** (giải thích được: gyrB/efflux) |
| Infantis | 141 | 0.21 | **0.90** (giải thích được) |
| **Anatum** | 140 | 0.95 | **0.03** (VẪN không giải thích) |
| **Newport** | 21 | 0.76 | **0.00** (VẪN không giải thích) |

→ Panel mở rộng **giải thích** kháng QRDR-độc-lập ở Enteritidis/Infantis, nhưng **Anatum & Newport
vẫn không giải thích được** → củng cố giả thuyết Anatum NAL-R là **artifact breakpoint/disk (C6)** hoặc
cơ chế mới. (Caveat: "variant" md5 bất kỳ thay đổi AA, hơi thô cho marR/acrR; marR cho tín hiệu ngược = nhiễu.)

## Exp G — C2: k-mer reference-free baseline
Script `exp_kmer2.py` · `results/loso_kmer_vs_mechanism.csv` · FracMinHash 21-mer sketch (scale 1/100), LOSO + random-CV.

*Ghi chú kỹ thuật: bản đầu dùng HashingVectorizer 2^18 bucket bị **collision toàn bộ** (5M k-mer/genome
dồn hết vào 262k bucket → toàn-1, random-CV AUC 0.5 = hỏng). Sửa bằng FracMinHash sketch (kiểu sourmash):
giữ ~1% k-mer canonical theo hash xác định, chia sẻ được giữa genome. 293 genome, ~80k k-mer/sketch.*

| Chế độ | k-mer reference-free | mechanism_family |
|---|---:|---:|
| **In-distribution (random-CV AUC)** | **0.968** | 0.948 |
| Cross-serovar LOSO (acc/F1/AUC) | 0.912 / 0.614 / 0.900 | 0.893 / **0.687** / **0.926** |

mechanism − kmer LOSO F1: Δ **+0.073, thắng 26/61, Wilcoxon p=0.19 (KHÔNG có ý nghĩa)**.

→ **Nuance quan trọng, KHÔNG overclaim:** k-mer reference-free (FracMinHash) transfer **gần bằng**
mechanism cross-serovar (khác biệt không có ý nghĩa) và **tốt hơn in-distribution**. Trái với pan-genome
PGFam (Exp E) sập hẳn (F1 0.549) — vì k-mer bắt resolution dưới-gene trong các gene AMR chia sẻ ngang,
còn PGFam family-presence thô hơn & bị confound bởi accessory theo dòng. **Kết luận:** không thể claim
"mechanism curation cần thiết để thắng reference-free"; giá trị thật của mechanism features là
**interpretability + kiểm soát VME lâm sàng**, không phải transfer vượt trội tuyệt đối.
(Caveat: k-mer subsample nhỏ hơn PGFam — 293 vs 884 genome, 40 vs 120/serovar; chi2 k=3000 vs 300.)

## Exp H — C6: audit provenance nhãn AST + giả thuyết artifact
Script `exp_provenance.py` · `results/label_provenance_audit.csv`.

Phân rã kháng theo **phương pháp AST** (từ genome_amr): phát hiện artifact rõ rệt.

| Serovar/thuốc | Broth dilution (MIC) | Disk diffusion | (unknown) |
|---|---:|---:|---:|
| **Kentucky CIP** | 0.00 (n=327) | **0.81 (n=85)** | 0.13 |
| **Anatum NAL** | 0.016 (n=253) | — | **0.19 (n=650)** |
| Enteritidis NAL | 0.00 (n=299) | — | 0.11 (n=628) |

→ **Phát hiện phương pháp luận mạnh:** kháng "không giải thích được" bằng genomics (Kentucky CIP,
Anatum NAL) **tập trung ở disk-diffusion và "(unknown)"**, gần như biến mất khi đo bằng **broth-dilution
MIC (gold standard)**. Củng cố trực tiếp kết luận C9: Anatum NAL-R phần lớn là **artifact AST**, không
phải cơ chế. → Sensitivity analysis nên chỉ giữ nhãn broth-dilution MIC. (Caveat: "(unknown)" có thể là
NARMS records thiếu field; cần thận trọng.)

---

## Exp I — Sensitivity analysis: nhãn broth-dilution MIC (gold standard) [QUAN TRỌNG NHẤT]
Script `exp_broth.py` · `results/transfer_brothMIC.csv`, `broth_label_flips.csv`, `broth_nal_serovar.csv`,
`external_labels_brothMIC.csv`. Relabel external chỉ giữ method MIC (Broth/Agar dilution/MIC), majority vote.

**1. Nhãn mixed-method thổi phồng kháng (drug-specific):**

| Thuốc | flip rate MIC vs mixed | R-rate MIC | R-rate mixed |
|---|---:|---:|---:|
| GEN | **0.356** | 0.085 | 0.226 (×2.7) |
| CHL | **0.327** | 0.069 | 0.153 (×2.2) |
| NAL | 0.006 | 0.056 | 0.174 (×3.1) |
| TET | 0.064 | 0.268 | 0.392 |
| (AMP/AUG/AXO/FIS/FOX/CIP) | ≤0.05 | — | — |

**2. Transfer với nhãn MIC sạch TỐT HƠN mixed:** mean F1 0.740→**0.809**, AUC 0.961→**0.976**.
Đặc biệt **CHL VME 0.51→0.024** — VME khủng khiếp trước là **artifact nhãn**, không phải model yếu.
(FIS vẫn kém thật: F1 0.164, VME 0.909.)

**3. Anatum NAL-R gần biến mất với MIC:** 140 ca (mixed) → **4 ca** (MIC). Xác nhận "95% Anatum NAL-R
không giải thích được" gần như hoàn toàn là **artifact disk/unknown-method**, không phải genomics.

→ **Kết luận đóng vòng (C6+C9+I):** các bất thường lớn (Anatum NAL, CHL VME cao) là **artifact phương
pháp AST**. Khi giới hạn broth-MIC: transfer cải thiện + bất thường tan biến. *(Caveat: n MIC nhỏ,
345–596 genome/thuốc; chỉ serovar có ≥3 MIC NAL-R.)*

## Exp J — Showdown công bằng 3 biểu diễn (cùng 153 genome, cùng giao thức)
Script `exp_showdown.py` · `results/showdown_3rep_matched.csv`. Giải quyết mâu thuẫn C2 vs C3.

| Biểu diễn (matched LOSO) | acc | F1 | AUC |
|---|---:|---:|---:|
| mechanism_family (31 chiều) | 0.895 | **0.709** | **0.934** |
| kmer_FracMinHash (138k, chi2→2k) | 0.870 | 0.651 | 0.907 |
| pangenome_PGFam (6.5k, chi2→2k) | 0.804 | 0.331 | 0.868 |

Pairwise (54 ô): mechanism−pangenome ΔF1 **+0.377 (p<1e-4)**; mechanism−kmer +0.058 **(p=0.29 n.s.)**;
kmer−pangenome +0.320 (p<1e-4). Friedman p<1e-4.

→ **Thứ hạng rõ: mechanism ≈ k-mer ≫ pan-genome PGFam.** Yếu tố quyết định transfer là **độ phân giải
của biểu diễn** (k-mer/allele bắt trình tự gene kháng chia sẻ ngang), KHÔNG phải curation. Pan-genome
family-presence sập vì bị pha loãng bởi accessory theo dòng. Xác nhận trên CÙNG genome (không phải subsample artifact).

## Exp K — Complementarity: mechanism + k-mer có bổ trợ nhau?
Script `exp_ensemble.py` · `results/ensemble_mechanism_kmer.csv`. Cùng 153 genome/LOSO.

| Rep | F1 | AUC |
|---|---:|---:|
| mechanism | **0.709** | **0.934** |
| kmer | 0.651 | 0.907 |
| mechanism+kmer (gộp) | 0.643 | 0.910 |

mechanism+kmer − mechanism: ΔF1 −0.066 (p=0.21, thắng 11/54). → Gộp **không giúp**; 138k feature k-mer
làm loãng 31 feature mechanism sạch. k-mer không thêm tín hiệu trực giao (nhất quán negative đồ thị:
đã bắt mechanism presence thì biểu diễn thêm không thêm thông tin dự báo vuông góc).

**→ Kết luận biểu diễn (tổng hợp J+K):** `mechanism_family` là winner thực dụng (F1/AUC cao nhất, chỉ
31 chiều, interpretable); k-mer ngang bằng nhưng 138k chiều opaque; pan-genome sập; gộp vô ích.

## Exp L — Reference-free DISCOVERY: k-mer có tái phát hiện gene kháng?
Script `exp_kmer_discovery.py` · `results/kmer_discovery.csv`. Rank k-mer theo chi2 vs kháng, giải mã DNA,
ánh xạ về họ determinant khớp nhất (Jaccard presence). Đây là nửa "discovery" của C2 (pyseer/GWAS).

| Thuốc | % top-100 k-mer → họ nhân quả | Họ chính |
|---|---:|---|
| AMP | 95% | blaTEM, blaCMY |
| AUG | 100% | blaCMY |
| AXO | 96% | blaCMY |
| CHL | 100% | floR |
| FOX | 100% | blaCMY |
| TET | 100% | tet |
| GEN | 74% | aac (+qac cassette) |
| FIS | **0%** | qac/floR (LD với sul) |
| NAL | **0%** | — (SNP QRDR, không phải presence) |

k-mer giải mã Jaccard=1.0 nằm ngay trong gene. → **Reference-free k-mer tái phát hiện đúng gene nhân quả
cho 7/9 thuốc gene-thu-nhận.** Hai "thất bại" trung thực: FIS (sul cùng integron với qac/floR → linkage
disequilibrium, hạn chế cố hữu của discovery dựa liên hệ), NAL (kháng do SNP QRDR, không biểu diễn presence).

## Exp M — MIC essential agreement CROSS-SEROVAR (mở rộng C13)
Script `exp_mic_transfer.py` · `results/mic_transfer_essential_agreement.csv`, `mic_transfer_per_serovar.csv`.
Train MIC Typh (mechanism family, RF) → dự đoán MIC external broth-dilution (mg/L) → EA ±1 dilution trên serovar chưa gặp.

| Thuốc | n | EA [95% CI] | exact | RMSE |
|---|---:|---|---:|---:|
| TET | 1546 | 0.983 [0.976,0.988] | 0.977 | 0.396 |
| CHL | 1546 | 0.977 [0.970,0.984] | 0.728 | 0.483 |
| AMP | 1546 | 0.971 [0.962,0.979] | 0.851 | 0.780 |
| AXO | 1546 | 0.966 [0.957,0.975] | 0.942 | 0.589 |
| AUG | 1493 | 0.924 [0.910,0.936] | 0.737 | 0.660 |
| FOX | 1546 | 0.893 [0.878,0.908] | 0.627 | 0.671 |
| FIS | 1450 | **0.487** [0.461,0.512] | 0.159 | 1.800 |

→ **6/7 thuốc đạt/gần ngưỡng FDA/CLSI EA≥90% CROSS-SEROVAR** (trừ FIS); per-serovar EA 0.82–0.93 cả 8 serovar.
Dự đoán MIC transportable sang serovar mới — mở rộng C13 và vượt Nguyen 2019 (họ in-distribution). FIS là
gót chân Achilles nhất quán (sul integron LD + breakpoint nhiễu).

## Exp N — Calibration cross-serovar (điểm mạnh thesis, đo lần đầu ngoài serovar)
Script `exp_calibration.py` · `results/transfer_calibration.csv`. Nhãn broth-MIC. ECE(10-bin)+Brier;
few-shot Platt recalibration trên 50 genome serovar đích.

| Thuốc | Brier | ECE raw | ECE sau Platt-50 |
|---|---:|---:|---:|
| AUG | 0.002 | 0.013 | 0.006 |
| CHL | 0.009 | 0.040 | 0.014 |
| TET | 0.010 | 0.040 | 0.009 |
| AMP | 0.013 | 0.043 | 0.014 |
| FOX | 0.013 | 0.032 | 0.011 |
| AXO | 0.018 | 0.030 | 0.026 |
| FIS | 0.070 | 0.100 | 0.072 |
| **Mean** | — | **0.043** | **0.022** |

→ Xác suất transfer **calibrated tốt ngay ngoài serovar** (ECE ~4%); chỉ cần ~50 mẫu serovar đích để
**giảm nửa ECE**. Điểm mạnh lâm sàng transportable paper gốc không có. FIS miscalibrated nhất (Achilles heel).

## Exp O — Temporal generalization (trục robustness mới)
Script `exp_temporal.py` · `results/temporal_generalization.csv`. Train ≤2015 → test >2015 (mechanism family, full external).

| Chế độ | F1 | AUC | VME |
|---|---:|---:|---:|
| random-CV | 0.820 | 0.960 | 0.153 |
| future (cũ→mới) | 0.394 | 0.824 | **0.682** |
| past (mới→cũ) | 0.547 | 0.903 | 0.225 |

→ **Temporal drift đáng kể**, nhưng pattern rõ: thuốc gene-thu-nhận (AMP AUC 0.988, FOX 1.000, AUG 0.989)
giữ AUC cao còn F1 sập/VME bùng nổ → **lỗi ngưỡng/calibration theo thời gian, KHÔNG mất tín hiệu phân biệt**
(ăn khớp Exp N: recalibration few-shot sửa được). GEN/NAL/CHL thì AUC cũng sập (0.48–0.70) = drift thật/artifact.

## Exp P — FIS (sulfonamide) deep dive: vì sao là Achilles heel nhất quán
Script `exp_fis.py` · `results/fis_serovar_concordance.csv`, `fis_diagnosis.csv`.

| Chỉ số | Giá trị |
|---|---|
| % FIS-R có gene sul (mixed) | **0.20** |
| % FIS-R có gene sul (broth-MIC) | **0.00** |
| ML within-external LOSO F1 | 0.841 |
| ML Typh→transfer F1 / MIC EA | 0.368 / 0.487 |
| rule(sul present→R) F1 | 0.323 |

Per-serovar: Anatum/Enteritidis/Saintpaul/Heidelberg FIS-R với **0% mang sul**; chỉ Newport 0.50, Infantis 0.37.

→ **Nghịch lý được giải:** FIS dự đoán được within-external (F1 0.841) nhưng bằng **proxy linkage theo dòng**,
KHÔNG phải gene nhân quả sul (sul chỉ bắt 20% ca R, 0% với MIC). Vì thế **sập khi transfer từ Typh & khi
relabel MIC sạch** — ví dụ sách giáo khoa của confounding (Cao 2025), đặc thù sulfonamide. Cơ chế thật
(folP chromosomal? sul không được call?) nằm ngoài panel determinant hiện tại.

## Exp Q — Validate QRDR extraction vs BV-BRC NDARO (đóng caveat C9)
Script `exp_qrdr_validate.py` · `results/qrdr_extraction_validation.csv`.

| Gene | Concordance | Sens vs BV-BRC | both | my-only | bvbrc-only |
|---|---:|---:|---:|---:|---:|
| gyrA | 0.932 | 0.974 | 76 | 163 | 2 |
| parC | 0.970 | 1.000 | 1 | 72 | 0 |

Phân bố AA tại vị trí QRDR (extraction của tôi): gyrA83 = S(WT)/**F 91/Y 27**; gyrA87 = D(WT)/**Y 90/N 22/G 7**;
parC80 = S(WT)/**I 72**; parC84 = toàn E(WT). → **CHỈ toàn substitution kháng kinh điển** (S83F/Y, D87Y/N/G,
S80I), không có AA ngẫu nhiên.

→ **Extraction được minh oan (không over-call nhiễu):** anchor method chính xác, bắt gần hết call NDARO
(sens 0.97–1.0). Phần "my-only" (163+72) là **point mutation THẬT mà bảng determinant-content sp_gene của
BV-BRC bỏ sót** → bằng chứng trực tiếp: presence/absence gene-content **không phát hiện được QRDR point
mutation**, sequence-level là BẮT BUỘC (đúng luận điểm §4b). Caveat C9 đảo chiều: extraction tin cậy.

## Bảng trạng thái roadmap sau đêm

| Mã | Hạng mục | Trạng thái |
|---|---|---|
| C4 | Bootstrap CI + paired test | ✅ (trước) |
| C13 | MIC + essential agreement | ✅ WIN (EA 0.969) |
| C11 | Model robustness | ✅ (kết luận giữ nguyên; XGB nhỉnh) |
| C7 | LOSO + de-bias prevalence | ✅ (honest: sensitivity lệch, rule-out) |
| C12 | Graph GNN đúng bài | ✅ negative có chứng minh |
| C3 | Pangenome portable | ✅ định lượng (ΔF1 0.185, p≈0) |
| C9 | Mở rộng QRDR | ✅ nuance Anatum/Newport chưa giải thích |
| C2 | k-mer reference-free | ✅ FracMinHash: transfer ~ngang mechanism (p=0.19), tốt hơn in-distribution |
| C6 | Audit provenance nhãn | ✅ artifact AST rõ (Anatum NAL, Kentucky CIP disk vs broth) |
| I | Broth-MIC sensitivity | ✅ artifact xác nhận; transfer sạch F1 0.809/AUC 0.976; Anatum NAL 140→4 |
| J | Showdown 3 biểu diễn | ✅ mechanism≈k-mer≫pangenome (matched 153 genome) |
| K | Complementarity | ✅ gộp mechanism+k-mer vô ích (không tín hiệu trực giao) |
| L | k-mer discovery | ✅ tái phát hiện gene nhân quả 7/9 thuốc (FIS/NAL trung thực fail) |
| M | MIC EA cross-serovar | ✅ 6/7 thuốc EA≥0.89 trên serovar mới (FIS fail) |
| N | Calibration cross-serovar | ✅ ECE 0.043 (tốt); Platt-50 → 0.022 |
| O | Temporal generalization | ✅ drift = lỗi ngưỡng (AUC giữ, F1/VME sập); GEN/NAL/CHL drift thật |
| P | FIS deep dive | ✅ sul bắt 20% ca R; within-dist confounded, transfer/MIC fail |
| Q | Validate QRDR extraction | ✅ extraction chính xác (chỉ substitution kháng); NDARO gene-content bỏ sót point mutation |

## Full-data robustness (#4 — bác bỏ critique "subsample", 2026-10-02)
- **PGFam FULL** (`loso_pangenome_vs_mechanism_FULL.csv`): toàn bộ 2662 external, 70 cell. mechanism F1 0.745
  ≫ pangenome 0.595, ΔF1 +0.150, **Wilcoxon p=2.6×10⁻⁵** — khớp subsample (0.185), kết luận không đổi.
- **k-mer expanded** (883 genome, 120/serovar; `loso_kmer_vs_mechanism_FULL.csv`): mechanism F1 0.691 vs k-mer 0.572,
  ΔF1 +0.119, **Wilcoxon p=0.0014**. → HIỆU CHỈNH kết luận subsample (trước: "mechanism≈k-mer, p=0.19 n.s." trên n=293):
  với lực thống kê đủ, **mechanism THẮNG k-mer có ý nghĩa** cross-serovar. Vậy mechanism_family là biểu diễn **tốt
  nhất có ý nghĩa**, vượt cả k-mer (p=0.0014) lẫn pangenome (p=2.6e-5) — dù margin khiêm tốn (k-mer vẫn là
  reference-free alternative mạnh, tốt hơn in-distribution).

## Chủ đề xuyên suốt (tổng hợp toàn bộ)
1. **mechanism_family là winner thực dụng** — F1/AUC transfer cao nhất, 31 chiều, interpretable, EA MIC cao.
2. **Reference-free CŨNG transfer được** (k-mer ~ mechanism; discovery tái hiện gene) — nếu đủ độ phân giải;
   pan-genome family-presence thì sập. Curation KHÔNG phải điều kiện cần.
3. **Graph không giúp** (embedding + GNN, có kiểm định).
4. **Artifact AST là nhiễu lớn nhất** — nhiều "bất thường" (Anatum NAL, Kentucky CIP, CHL VME cao) tan biến
   khi giới hạn broth-MIC; transfer sạch còn TỐT HƠN.
5. **FIS (sulfonamide) là điểm yếu nhất quán** qua mọi thí nghiệm (integron LD + breakpoint nhiễu).
