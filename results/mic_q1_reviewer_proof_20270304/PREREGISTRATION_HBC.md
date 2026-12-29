# Chốt trước đợt HBC: Đẩy Bản thảo 3 lên chuẩn Q1 Top 10% — Đối chứng ML chuẩn cộng đồng (`GBDT / RF / MLP / 3-mer GBDT`), Kiểm định xuyên bộ ngoài *Enterobacterales* (*Acinetobacter baumannii*), Trượt thời gian thực tế (`2001–2012 → 2013–2022`), và Kiểm định thống kê Bootstrap/Wilcoxon

Viết ngày 29/12/2026 (TRƯỚC mọi lần khớp hay đánh giá mô hình của đợt này). Không sửa tệp này sau khi chạy.

## Mục tiêu

Giải quyết dứt điểm 3 yêu cầu phản biện cốt lõi của nhóm tạp chí Q1 Top 10% (*Engineering*, *Briefings in Bioinformatics*, *Genome Medicine*, *Nature Communications*):
1. **Phần 1 — Đối chứng trực diện với 4 mô hình ML phi tuyến chuẩn cộng đồng (0% rò rỉ):**
   Trên **10 serovar *Salmonella* mới (`14.683` MIC)** và **thích nghi ít nhãn xuyên chi (*E. coli* 6 thuốc, *K. pneumoniae* 4 thuốc tại `n_lab = 50, 100`, đúng 5 split phân tầng)**, so sánh `UniMIC-ESM2` với 4 đối chứng học máy chuẩn triển khai dưới dạng tổ hợp thứ tự tích lũy có kiểm duyệt ($K-1$ bộ phân loại nhị phân ước lượng $P(Y > k)$ trên đúng tập quan sát tương thích với kiểm duyệt trái/phải tại ngưỡng $k$, ép đơn điệu tích lũy + chuẩn hóa mượt `eps = 1e-6` + hiệu chuẩn conformal giống hệt `UniMIC-ESM2`), đồng thời đo thêm **AUROC & F1 nhị phân S/R**:
   - `GBDT_Ordinal` (`HistGradientBoostingClassifier`, họ LightGBM/XGBoost trên protein thô)
   - `RF_Ordinal` (`RandomForestClassifier` cân bằng lớp trên protein thô)
   - `MLP_Ordinal` (Mạng nơ-ron 2 tầng ẩn `64–32`, phạt L2 trên protein thô)
   - `GBDT_Kmer3` (`HistGradientBoostingClassifier` trên đặc trưng 3-mer chuỗi protein nén SVD `64d`)
2. **Phần 2 — Kiểm định xuyên bộ ngoài *Enterobacterales* (WHO Critical Priority-1 *Acinetobacter baumannii*, bộ *Moraxellales*, `500` bộ gen BioSample duy nhất, `1.000` MIC pha loãng `gentamicin` + `ciprofloxacin`, `91%` kiểm duyệt, `130` protein RefSeq mới hoàn toàn):**
   - Kiểm định mù `n_lab = 0` trên `gentamicin` (ngưỡng CLSI M100 `S <= 4, R >= 16` trùng khớp với *Enterobacterales*): `UniMIC-ESM2 ZeroShot` vs `Lin179_Raw` vs `GBDT_Ordinal` huấn luyện thuần trên *Salmonella*.
   - Đường cong thích nghi `n_lab ∈ {20, 50, 100}` (5 split phân tầng, tập test 50%) trên cả `gentamicin` lẫn `ciprofloxacin` (ngưỡng CLSI M100 *Acinetobacter* `S <= 1, R >= 4`): so `Scratch_LinRaw`, `GBDT_Ordinal`, `RF_Ordinal`, `AdaptiveTransfer_NoTau`, và **`UniMIC-ESM2 (AdaptiveTransfer_SelfTau + SelfCoreDecouple + w_prog_ess)`**.
3. **Phần 3 — Kiểm định trượt thời gian thực tế (Prospective Temporal Shift, 0% trộn lẫn năm):**
   - *Salmonella* (`>= 2013` trên 10 serovar mới): đồng thời serovar mới + năm tương lai.
   - *E. coli* (`<= 2012` → `2013–2022`, 5 thuốc `FOX, CHL, CIP, GEN, NAL`, `661` MIC tương lai, `n_lab <= 100`, 5 hạt giống).
   - *K. pneumoniae* (`<= 2010` → `2011–2016`, 4 thuốc `AUG, FOX, CIP, GEN`, `539` MIC tương lai, `n_lab <= 100`, 5 hạt giống).
4. **Phần 4 — Khoảng tin cậy `95%` Bootstrap (`B = 2.000`) & Kiểm định ghép cặp Wilcoxon hai phía:**
   Tính đầy đủ `p`-value và CI 95% cho toàn bộ các so sánh trụ cột trong Bản thảo 3.

## Cổng kiểm kỹ thuật (G0)

- **G0a:** Tái lập `0` sai khác `UniMIC_ZeroShot_SelfTau` trên *Salmonella* 10 serovar (`46` bỏ sót, `LL = -0,9606`) và `AdaptiveTransfer_SelfTau` trên *E. coli* / *K. pneumoniae* (`HBB`).
- **G0b:** Mọi phân phối xác suất `P` từ `GBDT/RF/MLP_Ordinal` thỏa `sum(P, axis=1) == 1`, `P >= 1e-6`, không `NaN`.
- **G0c:** SVD 3-mer, chọn lọc `SelfCoreDecouple`, inner-CV, và hiệu chuẩn OOF chỉ khớp trên tập huấn luyện, 0% rò rỉ tập test.

## Mười dự đoán chốt trước (`HBC1`–`HBC10`)

- **HBC1** (tin 85) **Trên 10 serovar *Salmonella* mới (`14.683` obs), `UniMIC-ESM2 ZeroShot` vượt cả 4 đối chứng ML cộng đồng:** Đạt số ca bỏ sót thấp hơn (`46`) VÀ `LL` cao hơn (`-0,9606`) cả `GBDT_Ordinal`, `RF_Ordinal`, `MLP_Ordinal`, và `GBDT_Kmer3`, ĐỒNG THỜI có **S/R AUROC** cao hơn `GBDT_Ordinal` và `RF_Ordinal`.
- **HBC2** (tin 80) **Ý nghĩa thống kê trên 10 serovar *Salmonella* mới:** Chênh lệch `LL` của `UniMIC-ESM2` so với `GBDT_Ordinal`, `RF_Ordinal`, và `MLP_Ordinal` qua các ô serovar×thuốc đạt **`p < 0,01`** (kiểm định ghép cặp Wilcoxon hai phía) cho cả 3 so sánh.
- **HBC3** (tin 80) **Trên thích nghi ít nhãn xuyên chi (`n_lab = 50, 100`), `UniMIC-ESM2` thắng `12/12` so với `GBDT/RF/MLP_Ordinal`:** `UniMIC-ESM2` (`AdaptiveTransfer_SelfTau`) đạt `LL` cao hơn cả `GBDT_Ordinal`, `RF_Ordinal`, và `MLP_Ordinal` trên CẢ *E. coli* lẫn *K. pneumoniae* tại CẢ `n = 50` lẫn `n = 100`, với Wilcoxon `p < 0,01` so với `GBDT_Ordinal` và `RF_Ordinal`.
- **HBC4** (tin 75) **Phân loại nhị phân S/R (`n_lab = 100`):** `UniMIC-ESM2` đạt **S/R AUROC** trung bình theo thuốc cao hơn cả `GBDT_Ordinal` lẫn `RF_Ordinal` trên CẢ *E. coli* lẫn *K. pneumoniae*.
- **HBC5** (tin 75) **Chuyển giao mù xuyên bộ (*Salmonella* → *Acinetobacter baumannii* `gentamicin`, `0%` nhãn đích):** `UniMIC-ESM2 ZeroShot` đạt **`S/R AUROC >= 0,72`**, VÀ đạt cả `LL` lẫn `AUROC` cao hơn `Lin179_Raw` và `GBDT_Ordinal` huấn luyện trên *Salmonella*.
- **HBC6** (tin 80) **Thích nghi ít nhãn xuyên bộ trên *A. baumannii* (`91%` kiểm duyệt, `n = 50, 100`):** `UniMIC-ESM2` (`AdaptiveTransfer_SelfTau`) đạt `LL` cao hơn `Scratch_LinRaw`, `GBDT_Ordinal`, `RF_Ordinal`, VÀ `AdaptiveTransfer_NoTau` tại CẢ `n = 50` lẫn `n = 100`, đồng thời giữ **`VME <= 0,05`** tại `n = 100`.
- **HBC7** (tin 75) **Hiệu năng phân biệt xuyên bộ trên *A. baumannii* (`n = 100`):** `UniMIC-ESM2` đạt **`S/R AUROC >= 0,85`** trên `gentamicin` VÀ **`>= 0,80`** trung bình 2 thuốc (`GEN + CIP`), đồng thời cải thiện `LL` so với `AdaptiveTransfer_NoTau`.
- **HBC8** (tin 80) **Trượt thời gian thực tế trên *E. coli* (`<= 2012 → 2013–2022`, 5 thuốc, `661` MIC tương lai):** `UniMIC-ESM2 (SelfTau + w_prog_ess)` vượt `ZeroShot`, `Scratch_LinRaw`, `GBDT_Ordinal`, và `AdaptiveTransfer_NoTau_ProgESS` về `LL` tương lai, đồng thời giữ **`cov >= 0,88`** và **`VME <= 0,08`**.
- **HBC9** (tin 80) **Trượt thời gian thực tế trên *K. pneumoniae* (`<= 2010 → 2011–2016`, 4 thuốc, `539` MIC tương lai):** `UniMIC-ESM2 (SelfTau + w_prog_ess)` vượt `ZeroShot`, `Scratch_LinRaw`, `GBDT_Ordinal`, và `AdaptiveTransfer_NoTau_ProgESS` về `LL` tương lai, đồng thời giữ **`cov >= 0,88`** và **`VME <= 0,05`**.
- **HBC10** (tin 85) **Serovar mới + năm tương lai trên *Salmonella* (`>= 2013`):** `UniMIC-ESM2 ZeroShot` duy trì **`VME <= 0,03`** và **`cov >= 0,90`** trên nhóm *Salmonella* `>= 2013` chưa thấy serovar, đồng thời vượt `GBDT_Ordinal` và `RF_Ordinal` về cả `LL` lẫn `VME`.

Dự báo số lần trượt: `0,15 + 0,20 + 0,20 + 0,25 + 0,25 + 0,20 + 0,25 + 0,20 + 0,20 + 0,15 = 2,05` trên 10 phép thử thật (độ tin trung bình `79,5%`).
