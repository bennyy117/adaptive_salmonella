> **Đính chính 29/11/2026:** các kết quả trên "toàn bộ nhãn" của cohort ngoài trong tệp này dùng nhãn mà 75,9% là dự đoán của mô hình XGBoost của BV-BRC, không phải đo; nhóm "(unknown)" / "nhãn trộn phương pháp" chính là nhóm đó. Kết quả trên nhãn broth không bị ảnh hưởng. Xem `results/SUMMARY_20261129_VI.md`.

# Research gap MỚI: Cấu trúc co-resistance (kháng chéo) cho dự đoán transportable

*2026-09-29. Hướng mới, khác biệt với toàn bộ đã làm: cả You et al. 2025 lẫn khóa luận đều dự đoán
**mỗi thuốc độc lập**. Nhưng determinant kháng đi cùng nhau (integron/plasmid/cassette) → kháng chéo
là cấu trúc chưa khai thác. Script `code/seqgraph_pipeline/exp_coresistance.py`, số `results/coresistance_*.csv`.*

## Câu hỏi
1. Cấu trúc kháng chéo drug×drug thế nào? Có ổn định cross-serovar (transfer được) không?
2. Khai thác nó (classifier chain) có cải thiện dự đoán transportable, đặc biệt cho thuốc "khó" không?

## Kết quả

### 1. Ma trận co-resistance (phi) — có cấu trúc khối rõ
- **Khối β-lactam (AmpC) rất chặt:** AUG–FOX **φ=0.97**, AUG–AXO 0.79, FOX–AXO 0.79, AMP–AUG 0.48.
- **Khối fluoroquinolone/MDR:** NAL–CHL 0.56, NAL–GEN 0.45, CIP–NAL 0.39, CHL–GEN 0.36.
- **FIS = hub integron:** tương quan vừa với AMP 0.43, AXO 0.40, TET 0.38, GEN 0.37.
`results/coresistance_phi.csv`

### 2. Cấu trúc bán-bảo tồn cross-serovar
Tương quan ma trận phi per-serovar vs tổng thể: **0.52–0.85 (mean ~0.75)**. Kháng chéo phần lớn được
bảo tồn qua serovar (nên transfer được), nhưng Infantis (0.52) & Kentucky (0.66) có **MDR architecture
riêng** → một phát hiện mới: "wiring" kháng chéo vừa bảo tồn vừa serovar-specific.

### 3. Classifier chain (khai thác co-resistance) — CỨU các thuốc khó
Cross-serovar LOSO, feature = mechanism family + xác suất kháng OOF của các thuốc khác (không leak).
`results/coresistance_chain_vs_indep.csv`

| Thuốc | indep F1 | chain F1 | ΔF1 | ΔAUC |
|---|---:|---:|---:|---:|
| **CHL** | 0.585 | **0.774** | **+0.189** | −0.018 |
| **NAL** | 0.293 | **0.481** | **+0.188** | −0.006 |
| **AUG** | 0.783 | **0.913** | **+0.130** | +0.005 |
| FIS | 0.841 | 0.870 | +0.030 | 0.000 |
| GEN | 0.556 | 0.579 | +0.023 | −0.016 |
| AMP/AXO/FOX/TET | ~0.92 | ~0.92 | ~0 (đã bão hòa) | — |

Chain vs indep: mean ΔF1 **+0.059**, thắng 6/9 (Wilcoxon p=0.13 tổng thể, nhưng gain tập trung ở thuốc khó).

## Diễn giải & đóng góp mới
- **Lever mới:** trạng thái kháng của các thuốc khác là **proxy cho mobile element/MDR context** chung,
  cải thiện mạnh cross-serovar cho đúng các thuốc **tín hiệu yếu/đột biến** (CHL, NAL, AUG) — nơi
  determinant trực tiếp bắt kém.
- **Cơ chế của gain = sửa ngưỡng, không phải discrimination:** ΔAUC ~0 nhưng ΔF1 lớn → co-resistance
  giúp **operating-point transfer** (đúng phần dễ vỡ nhất đã xác định ở Exp N calibration & Exp O temporal).
  → Hội tụ: threshold/calibration là nút thắt, và co-resistance là một cách gỡ nó cho thuốc khó.
- Cả paper gốc lẫn khóa luận đều dự đoán độc lập → đây là **đóng góp phương pháp mới, publishable**.

## ⚠️ Củng cố với nhãn broth-MIC + kiểm định (2026-09-30) — GAIN KHÔNG SỐNG SÓT
`code/seqgraph_pipeline/exp_coresistance_ci.py`, `results/coresistance_chain_ci.csv`. Cross-serovar LOSO,
target = broth-MIC (7 core drug), helper co-resistance proba từ panel đầy đủ. 33 (serovar,drug) cell.

| | indep | chain | Δ | Wilcoxon p |
|---|---:|---:|---:|---:|
| F1 (33 cell) | 0.868 | 0.857 | **−0.011** | **0.82 (ns)** |
| VME (33 cell) | 0.123 | 0.121 | −0.002 | 1.0 (ns) |

Per drug: CHL +0.132 (n=3), AUG +0.056, FOX +0.027, AMP +0.014 CÒN dương; nhưng **FIS −0.137, TET −0.071**
(chain HẠI). Net **không có ý nghĩa**.

→ **Hạ claim (honest):** gain co-resistance chain với nhãn **mixed** (CHL/NAL/AUG +0.13–0.19) **phần lớn là
artifact của nhãn nhiễu** — co-resistance trong nhãn mixed một phần phản ánh **shared testing/reporting
artifact** (cùng lab/method/đợt), không thuần sinh học. Dưới nhãn broth-MIC sạch + kiểm định, chain
**KHÔNG cải thiện có ý nghĩa** và làm hại vài thuốc. Đây là **null result** cho phần *prediction*.

**Vẫn giữ (descriptive, đúng):** cấu trúc co-resistance (ma trận phi, khối β-lactam/FQ) và độ bán-bảo tồn
cross-serovar là quan sát thật. Chỉ phần "khai thác để cải thiện dự đoán" là không vững.

**Bài học hội tụ:** cùng với threshold-transfer (chỉ FIS sống sót) — **hai "win" biểu kiến đều bị nhãn sạch +
thống kê bào mòn; chỉ few-shot threshold cho FIS trụ được.** Kỷ luật chống winner's curse (như [[main-result-validity-lineage]]).

## Caveat trung thực
- Dùng nhãn mixed-method (n lớn); nên lặp lại với broth-MIC (n nhỏ) để xác nhận.
- CIP không đủ ca R broth trong đủ serovar → nan.
- Gain có thể một phần do co-resistance mã hóa lineage (confounder) — nhưng vì nó CẢI THIỆN transfer
  ra serovar mới (không phải in-distribution), lo ngại confounder giảm nhẹ.
- Co-occurrence determinant ở mức HỌ không mạnh (r<0.6); linkage rõ hơn ở mức allele/cassette (chưa đo).
