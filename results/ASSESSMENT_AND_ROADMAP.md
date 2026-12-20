> **Đính chính 29/11/2026:** các kết quả trên "toàn bộ nhãn" của cohort ngoài trong tệp này dùng nhãn mà 75,9% là dự đoán của mô hình XGBoost của BV-BRC, không phải đo; nhóm "(unknown)" / "nhãn trộn phương pháp" chính là nhóm đó. Kết quả trên nhãn broth không bị ảnh hưởng. Xem `results/SUMMARY_20261129_VI.md`.

# Đánh giá hiện trạng & lộ trình — hướng Sequence-graph / Cross-serovar (Direction AF)

*Cập nhật 2026-09-27. Bản tự phản biện thẳng thắn về đợt thí nghiệm mới (tải trình tự gen +
đồ thị + transfer cross-serovar). Đọc kèm `SEQUENCE_GRAPH_CROSS_SEROVAR_SUMMARY.md`.*

---

## A. Kết luận tổng (verdict)

**Mức độ:** kết quả **thật, trung thực, và có một đóng góp mới có giá trị** (transfer cross-serovar
mà paper gốc chưa từng chứng minh). Đủ mạnh cho **một chương khóa luận / workshop paper**.
**CHƯA đủ chuẩn Q1 journal** nếu thiếu 3–4 hạng mục ở mục D (baseline k-mer, đối chứng
presence/absence định lượng, kiểm định thống kê, audit nhãn/sampling bias).

**Điểm mạnh cốt lõi (giữ nguyên, dùng được ngay):**
1. Train Typhimurium → test **2.662 genome / 8 serovar khác**: acc 0.926, AUC 0.962, per-serovar
   0.87–0.97. Đây là năng lực generalize paper không có.
2. Mechanism/allele features robust hơn presence/absence dưới blocked-CV (VME 0.126 vs 0.170).
3. QRDR point-mutation thật (tải trình tự) → CIP/NAL, mà presence/absence không biểu diễn được.
4. Mọi thứ trung thực: graph embedding không thắng → báo cáo negative; nuance mechanism
   heterogeneity (Anatum) → báo cáo thẳng.

---

## B. Những gì đã vững

| Hạng mục | Trạng thái |
|---|---|
| Dữ liệu thật, tái lập (đông cứng `seqgraph_data/`) | ✅ |
| Blocked-CV + random-CV, metric lâm sàng VME/ME | ✅ |
| Comparator rule-based (ResFinder/AMRFinder-style) | ✅ |
| Bám literature Q1 (Hu 2024, Cao 2025, DBGWAS, ResFinder) | ✅ |
| Trung thực về negative/nuance | ✅ |

---

## C. Vấn đề hiện tại (threats to validity) — xếp theo mức nghiêm trọng

### 🔴 Nghiêm trọng (reviewer Q1 sẽ chất vấn ngay)

**C1. Feature có tính "vòng" (curation circularity).** Determinant features lấy từ AMRFinderPlus
(NARMS cho Typh, NDARO cho external). Dự đoán kiểu hình AST bằng chính các gene-call vốn được
thiết kế để suy ra kháng → mô hình `family_multihot` gần như một **ResFinder học lại**. Transfer
cross-serovar tốt một phần vì "biology gene→drug đã được nhúng sẵn". → *Cần* một representation
KHÔNG pre-curated (k-mer/pan-genome) để chứng minh ML thêm giá trị.

**C2. Thiếu baseline reference-free (k-mer/unitig) — comparator Q1 bắt buộc.** Literature scan
nói rõ phải có pyseer/Nguyen-style k-mer model. Hiện **chưa có**. Không có nó thì không thể khẳng
định mechanism-features hơn ML reference-free, cũng không có khả năng *discovery* determinant mới.

**C3. Đối chứng presence/absence cross-serovar chỉ là ĐỊNH TÍNH.** Tôi *nói* pangenome presence
"không transfer được" nhưng **chưa đo**. Cần dựng representation portable (BV-BRC **PGFam/pgfam_id**
— cross-genome được) rồi so head-to-head con số. Hiện là khẳng định, chưa phải bằng chứng.

**C4. Không có kiểm định thống kê trên kết quả transfer.** acc 0.926 / AUC 0.962 là point-estimate,
thiếu **bootstrap CI** và **so sánh cặp** (mechanism vs baseline). Chưa thể nói "hơn có ý nghĩa".

### 🟠 Trung bình (ảnh hưởng độ tin cậy)

**C5. Sai lệch độ phân giải allele giữa 2 nguồn.** Typh = allele-level (NARMS); external =
family-level (NDARO thường chỉ "gyrA","aadA"). Tôi collapse cả hai về **family** để align → mất độ
phân giải allele. Vậy claim "allele-resolved" chỉ đúng *trong Typhimurium*, còn transfer là
family-level. Trung thực nhưng giới hạn khung "allele".

**C6. Chất lượng & tính không đồng nhất của nhãn external.** AST trên BV-BRC từ nhiều lab, chuẩn
(CLSI/EUCAST), năm, phương pháp (MIC/disk). Định nghĩa "Resistant" dao động; nhiều dòng "(none)"
bị bỏ. → nhiễu nhãn, nhất là NAL/FIS. Anatum "NAL-R không do QRDR" **có thể** một phần là artifact
breakpoint/disk, chưa audit provenance.

**C7. Sampling bias của tập external (đúng cảnh báo Cao 2025 — áp cho chính tôi).** Genome trên
BV-BRC là convenience sample (giàu outbreak, lệch địa lý/thời gian; isolate kháng bị over-represent).
8 serovar do tôi chọn, cap 350/serovar. → R-rate ≠ prevalence lâm sàng thật → accuracy/PPV lạc quan.

**C8. Blocked-CV nội bộ yếu về mặt thống kê.** Quần thể near-clonal, effective lineages ≈ 8 → chia
sub-lineage cho blocked-CV có ít nhóm độc lập → ước lượng "drop F1" (Stage 1) phương sai cao, cần CI.

### 🟡 Nhẹ (cần ghi chú / hoàn thiện)

**C9. Trích QRDR chưa đầy đủ.** Anchor 8-mer có thể trượt ở biến thể; ~8% genome thiếu trình tự bị
coi wild-type (false-negative tiềm ẩn). Mới đọc 4 vị trí; chưa gyrB/parE, marR/ramR/acrR (efflux),
PMQR chưa đủ; `parC_84` = 0% (cần kiểm anchor). Chưa validate chéo với call của BV-BRC.

**C10. Catalog AMRFinderPlus phiên bản 2019** — allele sau 2019 có thể map sai/thiếu trong graph.

**C11. Một model duy nhất (logistic regression).** Chưa kiểm XGBoost/RF có đổi kết luận transfer.

**C12. Đóng góp "đồ thị" mỏng.** Graph embedding không thắng features; giá trị thật chỉ là
harmonization nomenclature + diễn giải. Với một hướng lấy "graph" làm nhãn, phần này cần reframe
hoặc thử graph khác (bipartite genome–determinant GNN / unitig de Bruijn) — dù prior cho thấy
GNN khó thắng.

**C13. Chưa dùng MIC (đang có sẵn).** Metadata có giá trị MIC (cột *Rslt*). Chưa làm **MIC
regression + essential agreement (±1 dilution)** — metric lâm sàng mạnh, so trực tiếp Nguyen 2019.

---

## D. Việc sẽ làm (roadmap, ưu tiên + effort)

### Ưu tiên 1 — Bịt lỗ hổng validity lớn nhất (cần cho Q1)
- ~~**[C2] Baseline k-mer/unitig reference-free**~~ ✅ **XONG (2026-09-29)** — FracMinHash 21-mer sketch
  (`exp_kmer.py`, `loso_kmer_vs_mechanism.csv`). **Kết quả ngược kỳ vọng, trung thực:** k-mer reference-free
  transfer ~ngang mechanism cross-serovar (ΔF1 +0.073, p=0.19 n.s.) và **tốt hơn in-distribution**
  (AUC 0.968 vs 0.948). → KHÔNG được claim "mechanism > reference-free"; giá trị mechanism là
  interpretability + VME control. (Bản HashingVectorizer đầu bị collision, đã sửa.)
- ~~**[C3] Representation pangenome portable (PGFam)**~~ ✅ **XONG (2026-09-29)** — `exp_pgfam.py`,
  `loso_pangenome_vs_mechanism.csv`. LOSO external-only (chỉ 8/1167 Typh NARMS map được BV-BRC).
  Pangenome PGFam F1 0.549 < mechanism 0.734 cross-serovar (ΔF1 +0.185, thắng 48/70, Wilcoxon p≈0)
  → "presence/absence family-level sập cross-serovar" nay là **số đo**. (Lưu ý mâu thuẫn thú vị với C2:
  pan-genome family-presence sập, nhưng k-mer sub-gene thì không → collapse là do độ thô của biểu diễn.)
- ~~**[C4] Bootstrap CI + paired test** cho mọi bảng transfer/robustness.~~ ✅ **XONG (2026-09-28)** —
  `STATISTICAL_VALIDATION_C4.md`, `stats_ci.py`. Phát hiện: gain F1 lineage-robust *có* ý nghĩa
  (p=0.031) nhưng gain VME tổng thể *không* (p=0.47); family thắng graph embedding có ý nghĩa ở cả
  7 thuốc; QRDR Fisher p<10⁻⁷⁴.

### Ưu tiên 2 — Củng cố khoa học
- ~~**[C13] MIC regression + essential agreement**~~ ✅ **XONG** — `exp_mic.py`. Mechanism EA **0.969**
  (mọi thuốc ≥0.92 > FDA/CLSI 90%) > accessory 0.944. WIN lâm sàng so Nguyen 2019.
- ~~**[C6] Audit provenance nhãn**~~ ✅ **XONG** — `exp_provenance.py`. Kháng "bất thường" là **artifact AST**:
  Anatum NAL broth-MIC 0.016 vs (unknown) 0.19; Kentucky CIP disk 0.81 vs broth 0.00. → sensitivity nên chỉ giữ broth-MIC.
- ~~**[C7] De-bias external set**~~ ✅ **XONG (một phần)** — `exp_loso.py`. Sens/spec + PPV@10% prevalence:
  rule-out tốt (NPV≥0.92), sensitivity lệch (CHL 0.49/FIS 0.24), accuracy 0.925 lạc quan hơn lâm sàng.
  *(Chưa thêm serovar mới ngoài 8.)*

### Ưu tiên 3 — Góc đồ thị (trung thực)
- ~~**[C12] bipartite genome–determinant GNN**~~ ✅ **XONG** — `exp_gnn.py`. GraphSAGE (cạnh genome–họ +
  họ–họ tương đồng 3-mer) acc 0.870/F1 0.519 < family_multihot 0.925/0.740. **Negative có chứng minh**,
  giờ vững qua cả embedding lẫn GNN huấn luyện. (Vẫn nên reframe graph = harmonization + interpretation.)
- ~~**[C9] Mở rộng QRDR** (gyrB, parE, efflux)~~ ✅ **XONG** — `exp_qrdr_extend.py`. CIP = gatekeeper tuyệt
  đối gyrA/parC; NAL QRDR-độc-lập giải thích được Enteritidis/Infantis (gyrB/efflux) nhưng Anatum/Newport
  KHÔNG (→ artifact, khớp C6). *(Chưa: mọi vị trí gyrA/parC, PMQR đầy đủ, validate chéo BV-BRC.)*

### Ưu tiên 4 — Viết & tích hợp
- Viết LaTeX (Chapter 4 methods + Chapter 5 RQ mới có bảng), thêm `reference.bib`, notebook
  `code/28_cross_serovar.ipynb`.
- Sửa mâu thuẫn Jaccard cũ (0.76 vs 0.069) trong `ROBUSTNESS_SUMMARY.md`.

---

## E. Ranh giới claim (được nói gì / KHÔNG được nói gì)

**ĐƯỢC nói (đã có bằng chứng):**
- "Mechanism/determinant features trained on Typhimurium generalize to 8 unseen serovars
  (acc 0.926 / AUC 0.962), a capability the accessory-genome baseline lacks."
- "Allele/mechanism features are more lineage-robust than gene presence/absence (VME 0.170→0.126)."
- "QRDR point mutations, extractable only from sequence, are necessary for fluoroquinolone
  resistance; cross-serovar transfer is bounded by mechanism heterogeneity."

**ĐƯỢC nói THÊM sau C4 (2026-09-28, đã có CI/test):**
- ✅ "Family features vượt graph embedding **có ý nghĩa** ở cả 7 thuốc (paired bootstrap)."
- ✅ "Allele robust hơn presence về **F1** blocked-CV, **có ý nghĩa** (paired Wilcoxon p=0.031)."
- ✅ "Liên hệ QRDR→kháng FQ: risk-diff CI tách 0, Fisher p<10⁻⁷⁴."

**CHƯA được nói (thiếu bằng chứng — đến khi làm xong Ưu tiên 1 còn lại):**
- ❌ "Hơn baseline reference-free / k-mer." (C2 chưa có k-mer baseline)
- ❌ "Presence/absence transfer kém hơn X điểm **cross-serovar**." (C3/PGFam chưa đo; Stage-1 chỉ within-Typh)
- ❌ "Giảm VME **có ý nghĩa tổng thể**." (C4: chỉ đúng per-drug FIS/TET/AUG; toàn cục p=0.47)
- ❌ "Đồ thị nâng accuracy." (embedding thua có ý nghĩa — giữ như negative)
- ❌ "Generalize sang serovar/quần thể ngoài 8 serovar đã test." (sampling bias)
