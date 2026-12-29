# Chốt trước đợt HAW: Hiệu chuẩn Conformal trên không gian tiên lượng & ổn định Kish ESS (100% không danh mục), Định luật tỷ lệ ESM-2 (`8M → 35M → 150M`), Chuyển giao chéo họ (LOFO) và Kiểm toán đa hạt giống túi xúc tác `blaCMY-2`

Viết ngày 29/12/2026 (TRƯỚC mọi lần khớp mô hình của đợt này). Không sửa tệp này sau khi chạy.

## Bối cảnh và bốn câu hỏi khoa học kế thừa trực tiếp từ `HAT` và `HAV`

Đợt `HAV` vừa chứng minh đồ thị tương đồng trình tự ESM-2 (`ESM2_HomGraph_w30`) cắt bỏ sót trên 10 serovar mới xuống `48/2.172` (vượt `A = 70` và quy tắc thủ công `49`) và `ESM2_ResCrossAttn` đạt `0,9431` zero-shot trên 48 protein mới. Tuy nhiên bốn câu hỏi lớn còn mở đòi hỏi kiểm chứng nghiêm ngặt:

1. **Phần 1 — Giải bài toán sụp Kish ESS bằng Trọng số Conformal không gian tiên lượng (`w_prog`) & Điều tiết sàn ESS không giám sát (`w_ess`), hướng tới đường ống 100% không danh mục từ đầu tới cuối:**
   - Trong `HAV`, `ESM2_HomGraph_w30` vẫn mượn ma trận 30 họ thủ công `P1a` cho bước tính trọng số tỉ số mật độ conformal (`w30`), còn thay bằng `PCA-16` (`w_esm_pca`) làm Kish ESS sụp xuống `0,0214` (`0,0018` ở Typhimurium → bỏ sót vọt `48 → 168`). Tương tự trong `HAT`, nhánh `B` (67 allele) sụp Kish `0,0747` và mất `22,2` điểm gọi chắc (`0,683 → 0,460`); ngay cả nền `A` (`w30`) cũng tụt gọi chắc Typhimurium còn `0,508` vì trọng số tách dòng theo các gene nền không liên quan (`tet`, `sul`, `fosA`) khi dự đoán thuốc khác.
   - **Giải pháp thống kê đề xuất (100% không dùng nhãn test, 100% không cần `P1a` hay `alB`):**
     - `w_prog` (**Prognostic-Score Weighted Conformal**): ước lượng tỉ số mật độ `ti_so_mat_do` ngay trên biểu diễn tiên lượng riêng từng thuốc do chính mô hình thứ tự đã khớp sinh ra: $\phi_d(x) = [\hat{\eta}_d(x),\, \hat{P}_d(x)] \in \mathbb{R}^{K+1}$ (cùng ánh xạ tất định áp lên cả `X_hc` và `X_te`, hoàn toàn loại bỏ nhiễu từ gene dòng không liên quan tới thuốc `d`).
     - `w_ess` (**Unsupervised ESS-Floor Tempering**, $\rho_{\min} = 0,15$): với bất kỳ vector trọng số không nhãn $(w_{\text{hc}}, w_{\text{te}})$, nếu $\text{Kish}(w_{\text{hc}})/n_{\text{hc}} < 0,15$, tìm nghiệm duy nhất $\beta \in (0, 1)$ bằng chia đôi chính xác sao cho $\text{Kish}(w_{\text{hc}}^\beta)/n_{\text{hc}} = 0,15$ rồi dùng $(w_{\text{hc}}^\beta, w_{\text{te}}^\beta)$.
   - So sánh 5 chế độ trọng số (`w_unweighted`, `w_raw`, `w_raw_ess`, `w_prog`, `w_prog_ess`) trên 3 mô hình (`HAT_A` 30 họ, `HAT_B` 67 allele, và `ESM2_HomGraph_179` 35M) trên toàn bộ 10 serovar mới (`14.683` quan sát, `2.172` R, `62` ô phủ), 3 serovar đối chứng (`6.001` quan sát) và LOSO 8 serovar (`11.563` quan sát).
   - Đồng thời thử phép **ghép giao 100% không danh mục** (`ESM2_HomGraph_179 ∩ ESM2_ResCrossAttn`, chỉ gọi nhạy khi cả hai mô hình ESM-2 cùng gọi chắc nhạy) dưới cả `w30` và `w_prog_ess`.

2. **Phần 2 — Định luật tỷ lệ mô hình nền tảng protein (`ESM-2 8M → 35M → 150M`) & Ngưỡng hiệu chuẩn tự động theo phân bố rỗng xáo trộn (`τ_null`):**
   - Phân bố không giám sát trên 99 protein huấn luyện đã cho thấy tỉ số cạnh thật/xáo tăng đơn điệu theo quy mô: `4,9×` (`8M`) → `12,5×` (`35M`) → `16,8×` (`150M`) tại `0,85` (và `9,6× → 40,0× → 56,5×` tại `0,90`).
   - So sánh `ESM-2 8M` (`320d`), `ESM-2 35M` (`480d`), `ESM-2 150M` (`640d`) cùng 3 đối chứng xáo AA tương ứng trên:
     - (a) `ESM2_HomGraph_179` (`w30` và `w_prog_ess`) ở cả ngưỡng cố định `τ = 0,85` lẫn **ngưỡng tự động `τ_null` = phân vị `99,5%` của cosine chuỗi xáo AA trên tập huấn luyện của từng fold** (loại bỏ siêu tham số ngưỡng thủ công duy nhất!).
     - (b) `ESM2_Mean_ChemBERTa` zero-shot 48 protein mới (`all48`, `homolog`, `novel_fold`) & định vị 179 protein.

3. **Phần 3 — Phép thử chuyển giao chéo họ nghiêm ngặt (`Leave-One-Family-Out`, LOFO) loại trừ hoàn toàn đồng dạng gần:**
   - Trong `HAV`, `ESM2_ResCrossAttn_ShufSeq` vẫn đạt `0,893` trên 48 protein mới vì `19/24` cặp dương là biến thể gần cùng thành phần AA.
   - Đợt `HAW` ẩn **trọn vẹn cả một họ protein kháng** khỏi tập huấn luyện, lần lượt với 5 họ độc lập: (1) toàn bộ `cmlA` (kiểm chloramphenicol từ `floR`), (2) `aac(3)-IVa` (gentamicin từ `aac(3)-IId/VIa`), (3) `aac(3)-IId` (gentamicin từ `aac(3)-IVa/VIa`), (4) `sul3` (sulfisoxazole từ `sul1/sul2`), (5) `blaFOX` (cefoxitin từ `blaCMY`). Đo trực tiếp logit truyền sang protein của họ bị ẩn (`Δη`) so sánh `Lin179_Raw`, `Kmer3_HomGraph`, `ESM2_8M/35M/150M_HomGraph` và `ShufESM2_35M_HomGraph`.

4. **Phần 4 — Kiểm toán đa hạt giống (`seeds = {42, 7, 123}`) cho độ tập trung túi xúc tác `blaCMY-2` của `ESM2_ResCrossAttn`:**
   - Khớp lại `ESM2_ResCrossAttn` full-cohort với 2 hạt giống độc lập mới (`seed = 7`, `seed = 123`) bên cạnh `seed = 42` của `HAV`, kiểm độ bền của `ZS_all48` và kiểm xem độ giàu chú ý `3,172×` ở `amoxicillin/clavulanic acid × blaCMY-2` (`SVSK`/`YAN`/`KTG` ± 5aa) có lặp lại qua các hạt giống hay chỉ là biến thiên khởi tạo.

## Cổng kiểm kỹ thuật (G0)

- **G0a (tái lập chính xác mốc HAT/HAV):** Nhánh `w_raw` của `HAT_A`, `HAT_B` và `ESM2_HomGraph_w30` phải khớp kết quả đã lưu của `HAT` và `HAV` (sai khác số ca bỏ sót = `0`, độ phủ 62 ô `< 1e-12`).
- **G0b (tính chính xác chia đôi sàn Kish ESS):** Hàm `dieu_tiet_ess(w_hc, w_te, rho_min=0.15)` phải đạt `|Kish(w_hc^beta)/n - 0.15| < 1e-6` trên mọi trường hợp bị sụp dưới `0,15` và giữ nguyên `beta = 1,0` khi đã `>= 0,15`.
- **G0c (không rò rỉ):** Mọi vector tâm hoá, ngưỡng `τ_null`, PCA và mô hình đều fit thuần trong từng fold huấn luyện; trọng số `w_prog` và `w_ess` hoàn toàn không nhìn nhãn test.

## Mười dự đoán chốt trước (mỗi cái một độ tin %)

- **HAW1** (tin 80) **Đường ống 100% không danh mục từ đầu tới cuối (`ESM2_HomGraph_179` + `w_prog_ess`, KHÔNG `P1a`, KHÔNG `alB`) chữa sạch sụp Kish và đánh bại nền `A` (`70` bỏ sót):** Trên 10 serovar mới, `ESM2_HomGraph_179 (w_prog_ess)` đạt trung vị Kish **`>= 0,15`**, độ phủ 62 ô **`>= 0,90`**, gọi chắc **`>= 0,65`**, VÀ bỏ sót **`<= 60`** / `2.172`.
- **HAW2** (tin 75) **`w_prog_ess` giải phóng nút thắt gọi chắc trên Typhimurium cho chính mô hình chuẩn `HAT_A`:** Trên `HAT_A`, chuyển từ `w_raw` sang `w_prog_ess` tăng gọi chắc trên Typhimurium ít nhất **`+0,10`** (`>= 0,608` so với `0,5083`) ĐỒNG THỜI giữ độ phủ Typhimurium **`>= 0,90`** VÀ độ phủ chung 62 ô **`>= 0,90`**.
- **HAW3** (tin 80) **Cả `w_raw_ess` và `w_prog_ess` đều chữa được bẫy chiều cao 67 allele của `HAT_B`:** Trên `HAT_B`, cả hai đều tăng gọi chắc trên 10 serovar mới ít nhất **`+0,15`** so với `B` gốc (`>= 0,610` vs `0,4603`), nâng trung vị Kish lên **`>= 0,15`**, và giữ độ phủ 62 ô **`>= 0,90`**.
- **HAW4** (tin 65) **Trọng số tiên lượng `w_prog_ess` thắng đối chứng không trọng số (`w_unweighted`) trên serovar dịch chuyển mạnh nhất:** Trên `ESM2_HomGraph_179`, `w_prog_ess` đạt độ phủ hai phía trên **Typhimurium** cao hơn `w_unweighted` VÀ giữ độ phủ 62 ô **`>= 0,90`**.
- **HAW5** (tin 65) **Ghép giao 100% không danh mục (`ESM2_HomGraph ∩ ESM2_ResCrossAttn`, `w30`) đẩy bỏ sót xuống dưới `48`:** Trên 10 serovar mới, bỏ sót **`<= 45`** / `2.172` với mức giảm gọi chắc **`<= 0,08`** so với `ESM2_HomGraph_w30`.
- **HAW6** (tin 65) **Định luật tỷ lệ ESM-2 (`8M → 150M`) trên `ESM2_HomGraph_179` (`w30`, `τ = 0,85`):** Trên 10 serovar mới, `ESM-2 150M` đạt drug-mean log-likelihood cao hơn `ESM-2 8M`, bỏ sót **`<= 55`**, và ít hơn đối chứng xáo AA `ShufESM2_150M` ít nhất **`80`** ca bỏ sót.
- **HAW7** (tin 70) **Ngưỡng tự động theo phân bố rỗng xáo trộn (`τ_null`, 0 siêu tham số chỉnh tay) hoạt động vững trên `ESM-2 150M`:** Trên 10 serovar mới (`w30`), `ESM2_150M_HomGraph (τ_null)` bỏ sót **`<= 55`**, độ phủ 62 ô **`>= 0,90`**, và giữ đơn gene không pha loãng (`floR > +3,0`, `sul2 > +2,5`).
- **HAW8** (tin 60) **Định luật tỷ lệ ESM-2 (`8M → 150M`) trên Zero-Shot 48 protein mới (`ESM2_Mean_ChemBERTa`):** `ESM-2 150M` đạt `ZS_all48_AUROC >= 0,88`, cao hơn `ESM-2 8M`, và cao hơn đối chứng xáo AA `ShufESM2_150M` ít nhất **`+0,10`**.
- **HAW9** (tin 75) **Chuyển giao chéo họ nghiêm ngặt (LOFO — 5 họ kháng bị ẩn hoàn toàn khỏi tập huấn luyện):** `ESM2_35M_HomGraph (τ = 0,85)` truyền được logit dương rõ (`Δη > +1,0`) sang ít nhất **`3/5`** họ bị ẩn VÀ nhiều họ hơn cả `Kmer3_HomGraph (τ = 0,30)` lẫn `ShufESM2_35M_HomGraph`.
- **HAW10** (tin 55) **Kiểm toán đa hạt giống `ESM2_ResCrossAttn` (`seeds = {42, 7, 123}`):** `ZS_all48` bền vững ở cả 3 hạt giống (`min ZS_all48 >= 0,90`), nhưng đỉnh giàu chú ý `3,17×` vào túi xúc tác `blaCMY-2` ở `amoxicillin/clavulanic acid` không lặp lại đồng nhất ở cả 3 hạt giống (`min enrichment < 2,0×`).

Dự báo số lần trượt: `0,20 + 0,25 + 0,20 + 0,35 + 0,35 + 0,35 + 0,30 + 0,40 + 0,25 + 0,45 = 3,10` trên 10 phép thử thật (độ tin trung bình `69,0%`).

## Quy tắc rỗng và quy tắc đọc

- Nếu bất kỳ mô hình nào sinh `NaN` hoặc không hội tụ, gắn `khong_phai_phep_thu` cho các dự đoán liên quan.
- **Đọc Phần 1 (`HAW1`–`HAW4`):** Nếu `HAW1`–`HAW3` cùng đạt, ta có một **phương pháp hiệu chuẩn conformal mới cho dịch chuyển dòng vi khuẩn (Prognostic-Score + ESS-Floor Weighted Conformal)** giải quyết triệt để bẫy chiều cao của `HAT` (`B`) lẫn `HAV` (`w_esm_pca`), nâng hẳn gọi chắc trên Typhimurium mà giữ vững bảo đảm độ phủ `>= 0,90`, đồng thời biến toàn bộ đường ống **`ESM2_HomGraph_179` thành 100% không danh mục từ đầu tới cuối**.
- **Đọc Phần 2–4 (`HAW6`–`HAW10`):** Ghi nhận trung thực định luật tỷ lệ `8M → 35M → 150M`, hiệu quả thực sự của `ESM-2` so với `3-mer` trên chuyển giao chéo họ LOFO, và kết quả kiểm toán đa hạt giống túi xúc tác (nếu `HAW10` trượt theo chiều dương vì cả 3 hạt giống đều `>= 2,0×`, đó là phát hiện định vị túi gắn tái lập thật sự!).
