# Chốt trước đợt HBD: Vá toàn diện 2 lỗ hổng kỹ thuật phản biện Q1 — Đối chứng ML hiệu chuẩn công bằng (`GBDT/RF/MLP` không méo `class_weight` + `GBDT_on_ESM2_HomGraph`) và Phân tích độ nhạy toàn bộ siêu tham số (`SelfCoreDecouple`, `SelfTau`, `w_prog_ess`)

Viết ngày 29/12/2026 (TRƯỚC mọi lần khớp hay đánh giá mô hình của đợt này). Không sửa tệp này sau khi chạy.

## Mục tiêu

Xử lý dứt điểm hai điểm yếu kỹ thuật quan trọng nhất vừa tự phát hiện trong quá trình kiểm duyệt phản biện trước khi nộp:
1. **Phần 1 — Đối chứng ML hiệu chuẩn công bằng (Fair Unweighted Calibration) + Tách bạch Biểu diễn vs Bộ phân loại:**
   - Trong đợt `HBC`, `GBDT_Ordinal` và `RF_Ordinal` dùng `class_weight="balanced"` trên từng ngưỡng nhị phân $P(Y > m)$, gây méo xác suất tới `50×` ở các ngưỡng cực biên và phạt oan log-likelihood.
   - Đợt `HBD` bỏ hoàn toàn `class_weight="balanced"` (huấn luyện theo đúng phân bố thực không bóp méo `class_weight=None` — cho phép GBDT/RF đạt hiệu chuẩn xác suất tốt nhất có thể cho `LL`!), và bổ sung thêm đối chứng **`GBDT_on_ESM2_HomGraph`** (cấp đúng đặc trưng đồ thị tương đồng ESM-2 150M đã qua `SelfCoreDecouple` cho `HistGradientBoostingClassifier`) để tách bạch công bằng đóng góp của *biểu diễn ESM-2* vs *hồi quy thứ tự `SelfTau`*.
   - Đánh giá trên đủ 3 mặt trận: (a) 10 serovar *Salmonella* mới (`14.683` MIC), (b) thích nghi ít nhãn xuyên chi (*E. coli* 6 thuốc & *K. pneumoniae* 4 thuốc, `n = 50, 100`, 5 split), và (c) xuyên bộ *Acinetobacter baumannii* (`n = 0` GEN + `n = 100` GEN+CIP, 5 split), kèm 95% Bootstrap CI & kiểm định Wilcoxon hai phía.
2. **Phần 2 — Phân tích độ nhạy siêu tham số trên dải rộng (Hyperparameter Sensitivity Plateaus):**
   - **Độ nhạy `SelfCoreDecouple`:** 5 cấu hình `(tau_tight, p_core) ∈ {(0,95; 0,80), (0,97; 0,70), (0,97; 0,80) [mặc định], (0,97; 0,90), (0,98; 0,80)}` trên *Salmonella* 10 sv (`n=0`), *E. coli* (`n=0`), và *E. coli* `Scratch@100` (`AUG/FOX`).
   - **Độ nhạy `SelfTau`:** 6 giá trị `λ_δ ∈ {0,0 [NoTau], 0,5, 1,0, 2,0 [mặc định], 4,0, 8,0}` trên **4 hướng xuyên lục địa thực tế** (TB 5 hạt giống) VÀ **cực ít nhãn `n = 20`** (*E. coli* & *K. pneumoniae*, 5 split).
   - **Độ nhạy sàn ESS `w_prog_ess`:** 5 giá trị `ρ_min ∈ {0,05, 0,10, 0,15 [mặc định], 0,25, 0,35}` trên **4 hướng xuyên lục địa thực tế** và *Salmonella* 10 sv.

## Cổng kiểm kỹ thuật (G0)
- **G0a:** Tái lập `0` sai khác `UniMIC_ZeroShot_SelfTau` (*Salmonella* `46` bỏ sót, `LL = -0,9606`) và `SelfTau` mặc định (`λ_δ = 2,0`, `ρ_min = 0,15`) trên 4 hướng xuyên lục địa (`LL = -1,3551`, phủ `0,9050`).
- **G0b:** Mọi phân phối `P` từ `GBDT_Fair / RF_Fair / MLP_Fair / GBDT_on_ESM2` thỏa `sum(P)=1`, `P >= 1e-6`, không `NaN`.
- **G0c:** 0% rò rỉ tập test trên mọi nhánh.

## Tám dự đoán chốt trước (`HBD1`–`HBD8`)

- **HBD1** (tin 85) **Vượt cả 4 đối chứng ML công bằng trên 10 serovar *Salmonella* mới (`14.683` MIC):** `UniMIC-ESM2 ZeroShot` (`46` bỏ sót, `LL -0,9606`, `AUROC 0,9847`) đạt bỏ sót thấp hơn, `LL` cao hơn VÀ `S/R AUROC` cao hơn CẢ 4 đối chứng không méo trọng số `GBDT_Fair`, `RF_Fair`, `MLP_Fair`, `GBDT_Kmer3_Fair`.
- **HBD2** (tin 75) **Tách bạch Biểu diễn vs Bộ phân loại trên *Salmonella* 10 serovar:** `GBDT_on_ESM2_HomGraph` cải thiện CẢ `LL` lẫn số ca bỏ sót so với `GBDT_Fair` trên protein thô, VÀ `UniMIC-ESM2` vẫn vượt `GBDT_on_ESM2_HomGraph` về cả `LL` lẫn số ca bỏ sót.
- **HBD3** (tin 80) **Thắng áp đảo đối chứng ML công bằng trên thích nghi ít nhãn xuyên chi (`n = 50, 100`):** `UniMIC_SelfTau` vượt cả `GBDT_Fair`, `RF_Fair`, `MLP_Fair` (`12/12` phép so sánh `LL`) VÀ vượt `GBDT_on_ESM2_HomGraph` (`4/4` phép so sánh `LL`) trên CẢ *E. coli* lẫn *K. pneumoniae* tại `n = 50, 100`, với Wilcoxon `p < 1e-6`.
- **HBD4** (tin 75) **Thắng đối chứng ML công bằng xuyên bộ trên *A. baumannii*:** Zero-shot `GEN` (`n=0`): `UniMIC` vượt `GBDT_Fair` về cả `AUROC` lẫn `LL`; Few-shot `@100` (`GEN+CIP`): `UniMIC_SelfTau` vượt `GBDT_Fair`, `RF_Fair`, và `GBDT_on_ESM2_HomGraph` về `LL` (`p < 0,01`).
- **HBD5** (tin 85) **Cao nguyên bền vững của `SelfCoreDecouple`:** Trên cả 5 tổ hợp `(tau_tight, p_core)`, bỏ sót *Salmonella* 10 sv luôn `<= 47` VÀ trên *E. coli* (`n=0`), `FOX chac >= 0,70` và `LL > -1,70` ở 5/5 điểm lưới.
- **HBD6** (tin 85) **Cao nguyên bền vững của `SelfTau` xuyên lục địa:** Trên cả 5 mức `λ_δ ∈ {0,5, 1,0, 2,0, 4,0, 8,0}`, `LL` trung bình 4 hướng xuyên lục địa vượt `NoTau` (`-2,2885`) ít nhất **`+0,75` nats** (`>= -1,5385`) VÀ giữ phủ `w_prog_ess >= 0,88`.
- **HBD7** (tin 85) **Cao nguyên bền vững của `SelfTau` ở cực ít nhãn (`n = 20`):** Trên cả 5 mức `λ_δ ∈ {0,5, 1,0, 2,0, 4,0, 8,0}`, `AdaptiveTransfer_SelfTau` vượt `NoTau` ít nhất **`+0,60` nats** trên *E. coli* (`>= -1,521`) VÀ **`+1,20` nats** trên *K. pneumoniae* (`>= -1,309`).
- **HBD8** (tin 80) **Cao nguyên bền vững của sàn ESS `w_prog_ess`:** Trên cả 4 mức `ρ_min ∈ {0,10, 0,15, 0,25, 0,35}`, phủ trung bình 4 hướng xuyên lục địa nằm trong `[0,87; 0,94]` với `VME <= 0,08`, VÀ *Salmonella* 10 sv giữ phủ `>= 0,91` với `sot <= 47`.

Dự báo số lần trượt: `0,15 + 0,25 + 0,20 + 0,25 + 0,15 + 0,15 + 0,15 + 0,20 = 1,50` trên 8 phép thử thật (độ tin trung bình `81,25%`).
