> **Đính chính 29/11/2026:** các kết quả trên "toàn bộ nhãn" của cohort ngoài trong tệp này dùng nhãn mà 75,9% là dự đoán của mô hình XGBoost của BV-BRC, không phải đo; nhóm "(unknown)" / "nhãn trộn phương pháp" chính là nhóm đó. Kết quả trên nhãn broth không bị ảnh hưởng. Xem `results/SUMMARY_20261129_VI.md`.

# Research gap MỚI (novelty mạnh, gap ĐƯỢC LẤP): Cross-serovar AMR là bài toán chuyển NGƯỠNG, không phải discrimination

*2026-09-29. Script `code/seqgraph_pipeline/exp_threshold_transfer.py`, số `results/threshold_transfer.csv`.
Nhãn broth-MIC (gold standard). Hội tụ mọi phát hiện trước (calibration Exp N, temporal Exp O, co-resistance).*

## Vấn đề (gap)
Dự đoán AMR ra serovar/quần thể mới thất bại ở **VME (very major error)** — rào cản triển khai lâm sàng.
Giới AMR-ML thường quy cho "population structure/confounding" (Cao 2025, Hu 2024) và coi như bế tắc.
**Đóng khung mới:** qua nhiều thí nghiệm, AUC/ranking vẫn cao cross-serovar (0.88–0.999) trong khi F1/VME
sập → thất bại là do **NGƯỠNG quyết định không chuyển được**, KHÔNG phải mất khả năng phân biệt. Nếu đúng,
gap có thể lấp bằng chuyển-ngưỡng, không cần train lại.

## Phương pháp
Train mechanism-family trên 1167 Typhimurium → test 2675 external (8 serovar chưa gặp). So 6 chiến lược
đặt ngưỡng, đo VME/ME/F1, đối chiếu **trần in-distribution** (external random-CV):
- **(0) Ngưỡng nguồn** (tuned trên Typh) — baseline hiện tại.
- **(1) Label-free prevalence-match:** ước lượng prior đích π̂ = mean xác suất dự đoán (model calibrated,
  ECE~0.04), đặt ngưỡng sao cho tỉ lệ dương = π̂. **Không cần nhãn đích.**
- **(2) Label-free source-posrate-match:** giữ tỉ lệ dương bằng nguồn.
- **(3)/(4) Few-shot k=20/50:** tune ngưỡng trên 20/50 nhãn đích (stratified, trung bình 20 lần).

## Kết quả — gap được lấp

| Chiến lược | F1 | ME | VME |
|---|---:|---:|---:|
| 0. Ngưỡng nguồn (baseline) | 0.788 | 0.029 | 0.146 |
| 1. Label-free prevalence-match | 0.683 | 0.247 | **0.032** |
| 2. Label-free source-posrate | 0.761 | 0.016 | 0.280 |
| **3. Few-shot k=20** | 0.894 | 0.029 | 0.057 |
| **4. Few-shot k=50** | **0.907** | 0.018 | 0.062 |
| 5. Trần in-distribution | 0.928 | 0.009 | 0.074 |

Per-drug nổi bật: **FIS VME 0.91 → 0.15 (label-free) / 0.24–0.28 (few-shot)**; các thuốc khác giữ VME thấp.

## Kết luận (gap LẤP + novelty)
1. **Chẩn đoán mới:** thất bại transfer AMR cross-serovar là **lỗi chuyển-ngưỡng/calibration**, chứng minh
   bằng việc chỉ chỉnh ngưỡng (không train lại) đã đưa F1 0.788→**0.907** ≈ trần 0.928 (**lấp ~85% gap**).
2. **Giải pháp actionable:** **20–50 nhãn AST của serovar đích** đủ đưa hiệu năng về trần in-distribution —
   khả thi cho triển khai (một lô nhỏ isolate mới). Label-free giảm VME mạnh nhưng đánh đổi ME (partial fix,
   dùng khi hoàn toàn không có nhãn).
3. **Novelty:** cả You et al. 2025 lẫn khóa luận (và phần lớn AMR-ML) dùng một ngưỡng cố định và quy thất
   bại cho confounding. Đóng khung lại thành threshold-transfer + chứng minh lấp được là đóng góp mới.
4. **Hội tụ:** cùng thông điệp với co-resistance chain (`NEWGAP_CORESISTANCE.md`, cũng sửa operating-point)
   và calibration few-shot (Exp N) & temporal drift (Exp O) → **operating-point là nút thắt trung tâm của
   transportable AMR, và có nhiều đòn bẩy rẻ để gỡ.**

## Củng cố thống kê (2026-09-30) — hiệu chỉnh claim, chống winner's curse
`code/seqgraph_pipeline/exp_threshold_ci.py`, `results/threshold_transfer_ci.csv`, `threshold_transfer_cells.csv`.
Hold-out 50 nhãn đích cho few-shot, paired bootstrap 2000× trên eval set; per-(serovar,drug) Wilcoxon.

| Thuốc | VME src→fs | p(VME) | F1 src→fs | p(F1) |
|---|---|---:|---|---:|
| **FIS** | 0.90→**0.26** | **<0.001** | 0.18→0.77 | <0.001 |
| AUG | 0.00→0.00 | ns | 0.68→1.00 | <0.001 |
| AMP | 0.03→0.03 | ns | 0.89→0.97 | <0.001 |
| TET | 0.01→0.01 | ns | 0.93→0.99 | <0.001 |
| **AXO** | 0.04→0.04 | ns | 0.94→**0.69** | <0.001 ⚠️ hại |
| CHL/FOX | ~0 | ns | ổn định | — |

**Hiệu chỉnh claim (honest):**
- **VME giảm CÓ Ý NGHĨA chỉ ở FIS** (1/7). Với nhãn broth-MIC sạch, các thuốc khác đã VME~0 → không có
  "gap phổ quát để lấp" (khủng hoảng VME trước là artifact nhãn — Exp I).
- Few-shot cải thiện F1 có ý nghĩa cho AMP/AUG/TET/FIS **nhưng HẠI AXO −0.25** (overfit ngưỡng khi nguồn đã tốt)
  → không phải win phổ quát; cần bảo vệ (chỉ recalibrate khi source-threshold kém, vd VME cao).
- Per-(serovar,drug) 30 cell: mean VME 0.151→0.055 nhưng thắng 4/30 (đa số tie ở 0), **Wilcoxon p=0.068 (ns)**.
- → Point-estimate "lấp 85% gap" (bảng trên) **lạc quan**; bản có kiểm định: win **thật & mạnh cho thuốc khó
  (FIS: VME 0.90→0.26, F1 0.18→0.77)** và F1 vài thuốc, KHÔNG phải hiệu ứng phổ quát có ý nghĩa.
- **Framing cốt lõi vẫn đứng vững:** discrimination còn nguyên (AUC cao); nơi có VME cao (FIS, và mọi trường
  hợp nhãn mixed) thì đó là lỗi ngưỡng và few-shot lấp được — chỉ là với nhãn sạch, phần lớn thuốc không có
  gap ngưỡng để lấp.

## Caveat trung thực
- Với nhãn broth-MIC, VME baseline lớn chủ yếu ở FIS (các VME cao khác trước đây là artifact nhãn — đã xử ở Exp I).
  Nên "win" rõ nhất ở FIS + F1 tổng thể; cần lặp lại per-(serovar,drug) LOSO với CI để củng cố.
- Label-free prevalence-match phụ thuộc model calibrated (đúng ở đây, ECE~0.04) — không phổ quát.
- Few-shot giả định có ≥ vài ca R & S trong lô nhãn đích (đã guard).
