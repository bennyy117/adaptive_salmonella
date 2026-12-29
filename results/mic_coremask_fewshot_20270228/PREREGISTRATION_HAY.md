# Chốt trước đợt HAY: Lọc gene lõi tiến hoá không giám sát (`EvoCoreMask`) chữa chuyển giao xuyên chi `blaEC` và Đường cong thích nghi ít nhãn (`n_lab = 0 → 200`: Hiệu chuẩn lại vs Dịch ngưỡng vs Tinh chỉnh neo tiên nghiệm ESM-2 vs Huấn luyện từ đầu)

Viết ngày 29/12/2026 (TRƯỚC mọi lần khớp hay đánh giá mô hình của đợt này). Không sửa tệp này sau khi chạy.

## Bối cảnh và hai câu hỏi khoa học nảy sinh trực tiếp từ `HAX`

Đợt `HAX` chỉ ra chính xác hai ranh giới sinh học khi nhảy xuyên chi từ *Salmonella* sang *E. coli* và *K. pneumoniae* (`0%` huấn luyện lại):
1. **Rào cản điều hoà biểu hiện trên bản sao lõi nhiễm sắc thể (`blaEC` ở *E. coli*):** `blaEC` hiện diện ở `95,5%` chủng *E. coli* không gắn nhãn (`cos = 0,94–0,96` với `blaCMY-2` của *Salmonella*), làm gọi chắc nhạy cefoxitin sụp còn `5,2%` và độ phủ còn `36,9%` dù 4 thuốc không bị `blaEC` đạt độ phủ `81%–100%` và VME `1,1%–8,5%`.
2. **Rào cản cơ chế đặc thù loài ở *K. pneumoniae* bệnh viện MDR (`97,3%` ngoài Mỹ):** Mất porin `OmpK35/36`, carbapenemase và nếp gấp mới `catB` làm vỡ cả độ phủ (`67,2%`) lẫn VME (`40,1%`). Trong khi Bản thảo 2 (`HAC4`) khuyến nghị thu thập "một ít nhãn từ dòng/nguồn mới", dự án chưa đo **chính xác cần bao nhiêu nhãn (`n_lab`)** và **cách dùng nhãn nào tối ưu** (hiệu chuẩn lại đơn thuần vs dịch ngưỡng vs tinh chỉnh neo tiên nghiệm ESM-2 vs huấn luyện từ đầu).

## Phương pháp chốt trước

### Phần 1 — Lọc gene lõi tiến hoá không giám sát (`EvoCoreMask`, 0% nhãn đích, 0% tên gene)

Từ kiểm tra không giám sát thuần trên tập bộ gen đích chưa gắn nhãn (không chạm nhãn MIC):
- Xét mọi protein $u \notin \mathcal{V}_{\text{train}}$ (chưa từng thấy ở tập huấn luyện *Salmonella*) trong tập bộ gen đích không nhãn.
- Tách hai nhóm tiến hoá theo khoảng cách tới tập huấn luyện:
  - **Chuyển ngang plasmid gần đây** ($\max_{v \in \mathcal{V}_{\text{train}}} c_{uv} \ge \tau_{\text{horiz}} = 0,985$, ví dụ `blaCMY-2` `0,999`, `floR` `0,9998`, `aac(3)-II` `0,9915`, `qnrB` `0,997`): **KHÔNG BAO GIỜ che**.
  - **Bản sao lõi phân kỳ theo loài** ($\max_{v \in \mathcal{V}_{\text{train}}} c_{uv} < 0,985$): gom cụm tương đồng ESM-2 ($\ge 0,85$) giữa các protein phân kỳ này; nếu tỉ lệ hiện diện cụm trong tập bộ gen đích không nhãn **`>= p_core = 0,80`**, coi là gene lõi nội tại của loài đích (như `blaEC` `95,5%` ở *E. coli*; `OKP/SHV` `99,7%`, `FosA` `99,7%`, `RND efflux` `97,0%` ở *K. pneumoniae*) và **che cạnh truyền tương đồng (`A_hom[u, :] = 0`)**.
- Kiểm chứng mù (`n_lab = 0`, `w_prog_ess`) trên cả **3 tập**: (i) 10 serovar *Salmonella* mới (`14.683` obs — cổng an toàn không gây hồi quy), (ii) *E. coli* (`2.944` obs, 7 thuốc), (iii) *K. pneumoniae* (`2.400` obs, 5 thuốc).

### Phần 2 — Đường cong thích nghi ít nhãn (`n_lab ∈ {0, 20, 50, 100, 200}`, 5 lần chia ngẫu nhiên phân tầng)

Trên 6 thuốc đủ điều kiện của *E. coli* (`AUG, FOX, CHL, CIP, GEN, NAL`, mỗi thuốc `>= 137` đọc chính xác) và 4 thuốc đủ điều kiện của *K. pneumoniae* (`AUG, FOX, CIP, GEN`, mỗi thuốc `>= 223` đọc chính xác), với `5` hạt giống chia ngẫu nhiên phân tầng (`seed = 0..4`): giữ nguyên `50%` bộ gen (`300` bộ gen/loài) làm **tập kiểm thử cố định**, rút lồng nhau `n_lab ∈ {20, 50, 100, 200}` bộ gen có nhãn từ nửa còn lại để so sánh 6 phương án (mọi nhánh `n_lab > 0` đều dùng điểm lệch ngoài gấp 5-fold CV trong chính `n_lab` để không lãng phí mẫu hiệu chuẩn, `alpha = 0,10`):
1. **`ZeroShot_CoreMask` (`n_lab = 0`)**: *Salmonella* `ESM2_150M_HomGraph + EvoCoreMask + w_prog_ess`.
2. **`Recalib_Only`**: Đóng băng mô hình *Salmonella* `ESM2_150M_HomGraph + EvoCoreMask`, chỉ dùng các quan sát đo chính xác trong `n_lab` để tính lại ngưỡng conformal (lùi về *Salmonella* nếu `< 10` đọc chính xác).
3. **`Thresh_Shift`**: Đóng băng trọng số gene *Salmonella* $\beta_{\text{Sal}}$, chỉ khớp lại hệ số tỷ lệ $s$ và $K-1$ ngưỡng thứ tự $\tau_d$ (`7–8` tham số) trên `n_lab` + hiệu chuẩn ngoài gấp 5-fold.
4. **`Transfer_FineTune`**: Tinh chỉnh neo tiên nghiệm *Salmonella* trên không gian mở rộng gồm cả đặc trưng tương đồng *Salmonella* (đã qua `EvoCoreMask`) lẫn các nút protein mới xuất hiện trong `n_lab` (tổng hợp bằng đồ thị tương đồng ESM-2 150M `τ = 0,85`), phạt Gaussian $\frac{\lambda_0}{2}\|\beta_{\text{Sal}} - \beta_{\text{Sal}}^{\text{prior}}\|_2^2 + \frac{\lambda_{\text{new}}}{2}\|\beta_{\text{new}}\|_2^2$ (`λ_0 = 2,0`, `λ_new = 1,0`, kiểm đạo hàm giải tích G0b `< 1e-6`) + hiệu chuẩn ngoài gấp 5-fold.
5. **`Scratch_ESM2_HomGraph`** (**đối chứng 1**): Huấn luyện `ESM2_150M_HomGraph` **từ đầu** thuần trên `n_lab` bộ gen đích (`β_prior = 0`, `λ = 1,0`) + hiệu chuẩn ngoài gấp 5-fold.
6. **`Scratch_LinRaw`** (**đối chứng 2**): Huấn luyện mô hình tuyến tính rời rạc trên các cột protein xuất hiện trong `n_lab` (không ESM-2, không tiên nghiệm *Salmonella*) + hiệu chuẩn ngoài gấp 5-fold.

## Cổng kiểm kỹ thuật (G0)

- **G0a (tái lập tuyệt đối `HAW` và `HAX`):** Không bật `EvoCoreMask`, `ESM2_150M_t85 (w_prog_ess)` phải khớp `0` sai khác với `HAW` (*Salmonella* 10 serovar: `46` bỏ sót) và `HAX` (*E. coli*: `23` bỏ sót, *K. pneumoniae*: `634` bỏ sót).
- **G0b (đạo hàm giải tích `< 1e-6`):** Kiểm khớp đạo hàm sai phân hữu hạn trung tâm cho cả `Thresh_Shift` và `Transfer_FineTune` trước khi chạy.
- **G0c (0% rò rỉ tập test):** Tập test 50% không bao giờ chạm tới trong chọn `EvoCoreMask` của Phần 2 (nếu chạy trên tập thích nghi), khớp mô hình hay tính ngưỡng hiệu chuẩn.

## Mười dự đoán chốt trước (mỗi cái một độ tin %)

- **HAY1** (tin 85) **An toàn tuyệt đối trên *Salmonella*:** Trên 10 serovar *Salmonella* mới (`14.683` obs), `EvoCoreMask` che đúng **`0`** protein và giữ nguyên kết quả `ESM2_150M_t85 (w_prog_ess)` (`sot = 46`, `chac = 0,7214`, `cov62 = 0,9218`).
- **HAY2** (tin 85) **`EvoCoreMask` chữa dứt điểm khủng hoảng `blaEC` trên *E. coli* với `0` nhãn *E. coli*:** Trên *E. coli* (`n_lab = 0`, `w_prog_ess`), `EvoCoreMask` nâng gọi chắc **cefoxitin** từ `0,0517` lên **`>= 0,60`** VÀ độ phủ cefoxitin từ `0,369` lên **`>= 0,80`**, ĐỒNG THỜI nâng gọi chắc **amox-clav** từ `0,003` lên **`>= 0,35`** VÀ độ phủ amox-clav từ `0,252` lên **`>= 0,70`**.
- **HAY3** (tin 80) **`EvoCoreMask` nâng nhảy vọt toàn cục *E. coli* không cần huấn luyện lại:** Trên *E. coli* (`n_lab = 0`, `w_prog_ess`), `EvoCoreMask` nâng độ phủ trung bình 6 thuốc từ `0,6682` lên **`>= 0,85`**, nâng gọi chắc tổng từ `0,3410` lên **`>= 0,55`**, cải thiện log-likelihood (`> -2,3616`), ĐỒNG THỜI giữ tổng VME *E. coli* **`<= 0,08`** và gentamicin VME **`< 0,05`**.
- **HAY4** (tin 75) **Hiệu chuẩn lại thuần (`Recalib_Only`) phục hồi độ phủ danh nghĩa trên CẢ hai chi chỉ với `n_lab = 50` nhãn:** Trung bình 5 split tại `n_lab = 50`, `Recalib_Only` đạt độ phủ hai phía **`>= 0,88`** trên *E. coli* (6 thuốc) VÀ **`>= 0,88`** trên *K. pneumoniae* (4 thuốc).
- **HAY5** (tin 75) **Định luật trung tâm Bản thảo 2 đứng vững XUYÊN CHI trên *K. pneumoniae* (`n_lab = 100`):** Tại `n_lab = 100` trên *K. pneumoniae* (TB 5 split), `Transfer_FineTune` vượt `Recalib_Only` trên **cả ba trục**: VME thấp hơn, bề rộng tập hẹp hơn, VÀ log-likelihood giữ lại cao hơn (`VME_FT < VME_Rec`, `width_FT < width_Rec`, `LL_FT > LL_Rec`).
- **HAY6** (tin 80) **Thắng lợi tiết kiệm nhãn của chuyển giao *Salmonella* ở chế độ ít nhãn (`n_lab = 20`) trên *E. coli*:** Tại `n_lab = 20` (TB 5 split, 6 thuốc *E. coli*), `Transfer_FineTune` vượt CẢ `Scratch_ESM2_HomGraph` lẫn `Scratch_LinRaw` về log-likelihood giữ lại VÀ có VME thấp hơn `Scratch_LinRaw`.
- **HAY7** (tin 70) **Thắng lợi tiết kiệm nhãn ở `n_lab = 20` trên cả *K. pneumoniae*:** Tại `n_lab = 20` (TB 5 split, 4 thuốc *K. pneumoniae*), `Transfer_FineTune` vượt CẢ `Scratch_ESM2_HomGraph` lẫn `Scratch_LinRaw` về log-likelihood giữ lại.
- **HAY8** (tin 70) **Hội tụ theo cỡ mẫu và phục hồi lâm sàng trên *K. pneumoniae* (`n_lab = 20 → 200`):** Trên *K. pneumoniae*, biên lợi ích log-likelihood `(LL_FT - LL_Scratch_ESM2)` tại `n_lab = 200` nhỏ hơn tại `n_lab = 20`, VÀ tại `n_lab = 200`, `Transfer_FineTune` hạ VME *K. pneumoniae* xuống **`<= 0,15`** (từ `0,401` lúc `n_lab = 0`) với độ phủ **`>= 0,88`**.
- **HAY9** (tin 65) **`Thresh_Shift` (chỉ 7–8 tham số) vượt `Recalib_Only` trên *K. pneumoniae* tại `n_lab = 50`:** Khớp lại ngưỡng + độ dốc trên `50` chủng *K. pneumoniae* cho log-likelihood cao hơn VÀ bề rộng tập hẹp hơn `Recalib_Only`, đồng thời giữ độ phủ **`>= 0,88`**.
- **HAY10** (tin 70) **Đồ thị tương đồng ESM-2 thắng mô hình rời rạc ngay cả khi huấn luyện từ đầu trong loài mới (`n_lab = 50`):** Tại `n_lab = 50` (TB 5 split), `Scratch_ESM2_HomGraph` đạt log-likelihood giữ lại cao hơn `Scratch_LinRaw` trên **CẢ** *E. coli* lẫn *K. pneumoniae*.

Dự báo số lần trượt: `0,15 + 0,15 + 0,20 + 0,25 + 0,25 + 0,20 + 0,30 + 0,30 + 0,35 + 0,30 = 2,45` trên 10 phép thử thật (độ tin trung bình `75,5%`).
