# Kiểm định thống kê (C4) — Bootstrap CI + paired test cho cross-serovar / robustness

*Chạy thật 2026-09-28. Script: `code/seqgraph_pipeline/stats_ci.py`. Bịt lỗ hổng **C4** trong
`ASSESSMENT_AND_ROADMAP.md`: các con số transfer (acc 0.925 / AUC 0.961) trước đây là
point-estimate, thiếu khoảng tin cậy và so sánh cặp. Nay mọi bảng có **95% bootstrap CI** và
**paired significance test**. Tất cả seed cố định (12345), 2000 bootstrap.*

---

## Phương pháp (ngắn)

- **Bootstrap CI (transfer):** mô hình huấn luyện 1 lần trên 1167 Typhimurium (cố định), sau đó
  **resample tập test external có hoàn lại** (N=2675 genome) 2000 lần → percentile 2.5/97.5 cho
  acc, F1, balanced-acc, AUC, VME, ME. Đây là bất định do **lấy mẫu test** — đúng câu hỏi "0.925
  chính xác đến đâu trên 8 serovar này".
- **Paired bootstrap (so representation):** cùng chỉ số resample dùng cho **cả hai** representation
  (dự đoán cố định theo genome) → phân phối Δ = metric_A − metric_B → CI + p hai phía. Loại bỏ
  phương sai chung, chỉ đo hiệu **khác biệt**.
- **QRDR → CIP/NAL:** bảng 2×2 (đột biến QRDR vs wild-type × R/S), tỉ lệ kháng + **Wilson CI**,
  **risk difference** + bootstrap CI, **Fisher exact** p, odds ratio.
- **Stage-1 allele vs presence/absence (blocked-CV):** cùng phân chia fold theo lineage
  (`cluster_K150`, khớp `eval_baselines.py`) cho **cả hai** feature-set → per-repeat F1/VME (20
  repeat) → **paired Wilcoxon** *qua 7 thuốc* (test chính, các thuốc độc lập) và per-drug (phụ,
  có caveat repeat tương quan).

---

## 1. Bảng transfer 7 thuốc + 95% CI  (`seqgraph_transfer_ci.csv`)

Typhimurium → 2675 genome / 8 serovar khác (family features + logistic regression).

| Thuốc | n_R | Accuracy [95% CI] | AUC [95% CI] | VME [95% CI] | ME [95% CI] |
|---|---:|---|---|---|---|
| AMP | 649 | 0.924 [0.914, 0.934] | 0.971 [0.963, 0.979] | 0.012 [0.005, 0.021] | 0.097 [0.084, 0.110] |
| AUG | 189 | 0.864 [0.851, 0.877] | 0.977 [0.965, 0.986] | 0.021 [0.005, 0.043] | 0.145 [0.131, 0.158] |
| AXO | 272 | 0.974 [0.968, 0.980] | 0.970 [0.954, 0.982] | 0.195 [0.148, 0.244] | 0.007 [0.004, 0.011] |
| CHL | 415 | 0.920 [0.910, 0.930] | 0.948 [0.940, 0.955] | **0.513 [0.464, 0.564]** | 0.000 [0.000, 0.001] |
| FIS | 502 | 0.847 [0.834, 0.861] | 0.883 [0.862, 0.902] | **0.763 [0.725, 0.800]** | 0.012 [0.007, 0.016] |
| FOX | 182 | 0.998 [0.996, 1.000] | 0.999 [0.997, 1.000] | 0.011 [0.000, 0.029] | 0.001 [0.000, 0.003] |
| TET | 1044 | 0.951 [0.942, 0.959] | 0.981 [0.974, 0.987] | 0.007 [0.002, 0.012] | 0.077 [0.064, 0.089] |

**Đọc trung thực:** accuracy/AUC cao với CI hẹp cho 5/7 thuốc. Nhưng CI **phơi bày** điểm yếu bị
accuracy che: **CHL VME 0.51, FIS VME 0.76** — với hai thuốc này mô hình bỏ sót phần lớn ca kháng
(very-major error), dù accuracy vẫn 0.85–0.92 vì kháng là thiểu số. → *Chỉ được* claim transfer
mạnh cho AMP/AUG/AXO/FOX/TET; CHL/FIS phải nói rõ là **kém về VME**, không núp sau accuracy.

## 2. So sánh representation — paired bootstrap  (`seqgraph_paired_reps.csv`)

Δ dương = family_multihot tốt hơn. sig = CI 95% không chứa 0.

**family_multihot vs seq_graph_embed (ΔF1):** dương và **có ý nghĩa ở CẢ 7 thuốc**
(AMP +0.44, AXO +0.58, TET +0.24, FIS +0.26, AUG +0.18, CHL +0.10, FOX +0.05; mọi CI > 0).
→ **Bằng chứng thống kê** cho kết luận negative §5: graph embedding **không** vượt family multihot —
không còn là "nhìn thì thua" mà là thua có ý nghĩa trên toàn bộ thuốc.

**family_multihot vs rule_lookup:** hỗn hợp, đúng như kỳ vọng cơ chế:
- Rule tốt hơn (ΔF1<0, sig) cho thuốc gene-thu-nhận kinh điển: **AMP, AUG (−0.47), TET**.
- Family tốt hơn (ΔF1>0, sig) cho **AXO, FIS**; ΔAUC>0 có ý nghĩa cho **AXO (+0.06), CHL (+0.20),
  FIS (+0.29)** — mô hình học thêm giá trị xếp hạng ngoài rule cứng.
→ Củng cố §4: rule ≈ ML cho FOX/TET/AMP; ML bổ sung cho thuốc nhiễu/đa cơ chế.

## 3. QRDR → fluoroquinolone: liên hệ có ý nghĩa cực mạnh  (`seqgraph_qrdr_association_ci.csv`)

| Thuốc | R\|QRDR-mut [95% CI] | R\|wild-type [95% CI] | Risk diff [95% CI] | OR | Fisher p |
|---|---|---|---|---:|---|
| CIP | 0.317 [0.261, 0.378] | 0.003 [0.002, 0.006] | 0.313 [0.257, 0.372] | 141 | 3.2×10⁻⁷⁵ |
| NAL | 0.975 [0.946, 0.988] | 0.098 [0.087, 0.111] | 0.877 [0.852, 0.899] | 358 | 9.8×10⁻¹⁹² |

Đột biến QRDR là **cần** cho kháng FQ: wild-type gần như không kháng CIP (0.3%). Risk-difference CI
tách hẳn 0, Fisher p thiên văn. → Claim "QRDR point mutation (chỉ đọc được từ trình tự) là cần cho
kháng fluoroquinolone" nay có **hậu thuẫn thống kê định lượng**.

## 4. Stage-1: allele vs presence/absence dưới blocked-CV  (`seqgraph_stage1_paired.csv`)

Paired qua 7 thuốc (test chính):

| Metric | Allele | Presence/absence | Δ | Wilcoxon p (n=7) |
|---|---:|---:|---:|---:|
| **blocked F1** | 0.761 | 0.701 | **+0.060** | **0.031** ✅ |
| blocked VME | 0.149 | 0.173 | −0.023 | 0.469 ❌ |

**Ranh giới claim quan trọng (mới):**
- Allele/mechanism features **lineage-robust hơn** presence/absence về **F1** — **có ý nghĩa**
  (paired Wilcoxon 7 thuốc, p=0.031). Giữ được claim này.
- Nhưng **giảm VME tổng hợp KHÔNG có ý nghĩa** qua 7 thuốc (p=0.47): lợi ích VME **phụ thuộc thuốc**
  — mạnh ở FIS/TET/AUG (per-drug sig), nhưng AXO/CHL lại tăng nhẹ. → **Không được** nói chung chung
  "allele giảm VME có ý nghĩa"; phải nói "giảm F1-drop có ý nghĩa; giảm VME chỉ ở một số thuốc".

*(Caveat: p per-drug tính trên 20 repeat tương quan → anti-conservative; test qua-7-thuốc là bản
defensible và được dùng làm kết luận.)*

---

## 5. Cập nhật ranh giới claim (so với mục E của roadmap)

**Nay ĐƯỢC nói (đã có CI/test):**
- ✅ "Transfer đạt acc 0.85–0.998 / AUC 0.88–0.999 theo thuốc, **CI hẹp**; nhưng VME cao cho CHL/FIS
  (0.51 / 0.76) — báo cáo minh bạch."
- ✅ "Family features vượt graph embedding **có ý nghĩa ở cả 7 thuốc** (paired bootstrap)."
- ✅ "Allele features robust hơn presence/absence về **F1** blocked-CV, **có ý nghĩa** (p=0.031)."
- ✅ "Đột biến QRDR liên hệ kháng FQ, risk-difference CI tách 0, Fisher p<10⁻⁷⁴."

**VẪN CHƯA được nói (chưa đủ bằng chứng — cần C2/C3):**
- ❌ "Giảm VME có ý nghĩa **tổng thể**." (chỉ đúng theo từng thuốc; toàn cục p=0.47)
- ❌ "Hơn baseline reference-free / k-mer." (C2 chưa làm)
- ❌ "Presence/absence transfer kém hơn X điểm **cross-serovar**." (C3/PGFam chưa đo — Stage-1 chỉ
  within-Typhimurium)

## Phụ lục — file

| Nội dung | Output |
|---|---|
| Transfer 7 thuốc + 95% CI | `results/seqgraph_transfer_ci.csv` |
| Paired bootstrap so representation | `results/seqgraph_paired_reps.csv` |
| QRDR→CIP/NAL: rate/RD CI + Fisher | `results/seqgraph_qrdr_association_ci.csv` |
| Allele vs presence blocked-CV paired | `results/seqgraph_stage1_paired.csv` |
| Script tái lập | `code/seqgraph_pipeline/stats_ci.py` |
