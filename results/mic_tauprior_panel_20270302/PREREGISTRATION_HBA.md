# Chốt trước đợt HBA: Neo hình học ngưỡng thứ tự (`TauPriorAnchor` & `SelfTauPrior`) chữa sập kiểm duyệt panel MIC xuyên lục địa, nghịch lý cực ít nhãn (`n_lab = 20`), và chọn mẫu chủ động

Viết ngày 29/12/2026 (TRƯỚC mọi lần khớp hay đánh giá mô hình của đợt này). Không sửa tệp này sau khi chạy.

## Phát hiện toán học nền tảng từ đợt `HAZ`

Giải phẫu thất bại `HAZ9` (`EU → NA` `nalidixic acid = -13,85` nats; `SEA → EU/Am` `amox-clav = -5,35` nats), `HAZ7`–`HAZ8` (`Active@20 = -2,66` nats), và nghịch lý `HAY`/`HAZ` tại `n_lab = 20` trên *E. coli* (thêm 20 nhãn làm `LL` tụt từ `-1,807 → -2,121` dù `EA` tăng `+13` đpt) đều dẫn về **cùng một bệnh lý toán học duy nhất** trong hồi quy logit tích lũy có kiểm duyệt:

Trong tham số hóa ngưỡng $\tau_0 = \text{tp}_0$, $\tau_k = \tau_0 + \sum_{m=1}^k \text{softplus}(\text{tp}_m)$ (`hau_cross_attn.py`), vector `tp` hiện có **hệ số phạt bằng `0`**. Khi panel pha loãng của bệnh viện nguồn hẹp/kiểm duyệt nặng (ví dụ *E. coli* `NAL` Châu Âu có `66/96` ca `<= 4 mg/L` và **`0` ca** tại `1` hoặc `2 mg/L`; *K. pneumoniae* Đông Nam Á có `300/347` ca `>= 32 mg/L`) hoặc cỡ mẫu `n_lab = 20` để trống nhiều bậc MIC, hàm hợp lý không có đạo hàm phân biệt các bậc trống nên L-BFGS-B đẩy khoảng cách ngưỡng $\text{softplus}(\text{tp}_m) \to 0$, gán xác suất $\approx 10^{-6}$ cho các bậc MIC chưa thấy — dẫn đến nổ âm log-likelihood khi triển khai sang phòng lab có panel rộng hơn (Mỹ/Châu Âu).

---

## Phương pháp chốt trước (2 biến thể neo hình học ngưỡng, 0 siêu tham số tinh chỉnh)

Bổ sung hạng điều chuẩn lồi trên vector tham số ngưỡng $\text{tp} = [\text{tp}_0, \text{tp}_1, \dots, \text{tp}_{K-2}]$ (đạo hàm giải tích kiểm G0b `< 1e-6`, khởi tạo tại tâm neo):

1. **`SalTau` (Neo hình học bậc pha loãng 2 lần theo *Salmonella*):**
   $$\mathcal{R}_\tau^{\text{Sal}}(\text{tp}) = \frac{\lambda_{\tau_0}}{2}\big(\text{tp}_0 - \text{tp}_0^{\text{Sal}}\big)^2 + \frac{\lambda_\delta}{2}\sum_{m=1}^{K-2}\big(\text{tp}_m - \text{tp}_m^{\text{Sal}}\big)^2, \quad \lambda_{\tau_0} = 0,10,\; \lambda_\delta = 2,0.$$
   Hệ số vị trí nhỏ ($\lambda_{\tau_0} = 0,10$) cho phép toàn bộ thang MIC dịch tự do theo mức cơ sở nội tại của loài/bệnh viện đích, trong khi hệ số khoảng cách ($\lambda_\delta = 2,0$) giữ ổn định hình học bậc pha loãng 2 lần cho các bậc MIC bị kiểm duyệt hoặc vắng mặt.

2. **`SelfTau` (Neo khoảng cách đều không cần loài nguồn, dùng cho cả chuyển giao lẫn huấn luyện từ đầu):**
   $$\mathcal{R}_\tau^{\text{Self}}(\text{tp}) = \frac{0,05}{2}\,\text{tp}_0^2 + \frac{2,0}{2}\sum_{m=1}^{K-2}\big(\text{tp}_m - \bar{r}\big)^2, \quad \bar{r} = \log(e^1 - 1) \approx 0,541325 \;\big(\text{softplus}(\bar{r}) = 1,0\big).$$

## Bốn phần thực nghiệm chốt trước

- **Phần 1 — Giải cứu chuyển giao xuyên lục địa thực tế (4 hướng thực địa, `n_lab <= 100`, đúng 5 hạt giống của `HAZ`):**
  So sánh `ZeroShot_SelfDecouple`, `AdaptiveTransfer_NoTau` (tái lập `HAZ`), `AdaptiveTransfer_SelfTau`, và `AdaptiveTransfer_SalTau` (cả Unweighted lẫn `w_prog_ess`) trên 4 hướng: *E. coli* `NA→EU`, `EU→NA` (6 thuốc) và *K. pneumoniae* `EUAm→SEA`, `SEA→EUAm` (4 thuốc).
- **Phần 2 — Giải cứu nghịch lý cực ít nhãn (`n_lab ∈ {20, 50, 100}`, đúng 5 split phân tầng của `HAY`/`HAZ`):**
  So sánh `AdaptiveTransfer_NoTau` vs `AdaptiveTransfer_SalTau` và `Scratch_ESM2_Decoupled_NoTau` vs `Scratch_ESM2_Decoupled_SelfTau` trên *E. coli* (6 thuốc) và *K. pneumoniae* (4 thuốc).
- **Phần 3 — Tái kiểm tra chọn mẫu chủ động không nhãn (`Active_Hybrid + SalTau + w_prog_ess`, `n_lab ∈ {20, 50}`):**
  Đánh giá xem cố định ngưỡng bậc trống bằng `SalTau` có giải cứu sụp đổ `LL` của `Active_Hybrid` ở `n = 20, 50` và giúp vượt/ngang chọn ngẫu nhiên hay không.
- **Phần 4 — Thí nghiệm cắt bỏ nhân quả có đối chứng (thu hẹp nhân tạo panel Bắc Mỹ thành thẻ lâm sàng kiểu Vitek):**
  Trên tập nguồn `NorthAmerica` *E. coli* (`n_lab = 100`, 6 thuốc, 5 hạt giống), **kiểm duyệt nhân tạo** mọi quan sát huấn luyện dưới ngưỡng nhạy CLSI thành `<= S_max` (trái) và từ ngưỡng kháng CLSI trở lên thành `>= R_min` (phải), chỉ giữ nguyên đọc chính xác ở dải trung gian — mô phỏng chính xác thẻ đo thương mại hẹp — rồi đánh giá mù trên toàn bộ tập *E. coli* Châu Âu (`Europe_Other`) nguyên vẹn! So sánh `NoTau` vs `SelfTau` vs `SalTau`.

## Cổng kiểm kỹ thuật (G0)

- **G0a (tái lập tuyệt đối `HAZ`):** Nhánh `NoTau` (`lam_tau0 = 0, lam_delta = 0`) phải khớp `0` sai khác (`< 1e-10`) với kết quả đã lưu của `HAZ` trên cả Phần 1 xuyên lục địa lẫn Phần 2 ít nhãn.
- **G0b (đạo hàm giải tích `< 1e-6`):** Kiểm khớp sai phân hữu hạn trung tâm cho cả `SalTau` và `SelfTau` trước khi chạy.
- **G0c (0% rò rỉ):** Mọi chọn lọc `SelfCoreDecouple`, inner-CV `(α_0, λ_0)`, và OOF conformal tuân thủ chặt G0c như `HAZ`.

---

## Mười dự đoán chốt trước (mỗi cái một độ tin %)

- **HBA1** (tin 90) **`SalTau` chữa triệt để cú nổ `-13,85` nats của *E. coli* `EU → NA` `nalidixic acid`:** Trên `E. coli EU → NA` `nalidixic acid`, `AdaptiveTransfer_SalTau` tăng `LL` tối thiểu **`>= +8,0` nats** so với `AdaptiveTransfer_NoTau` (`-13,85`) VÀ đạt `LL >= -3,0`.
- **HBA2** (tin 85) **`SalTau` chữa sập panel hẹp của *K. pneumoniae* `SEA → EU/Am`:** Trên `K. pneumoniae SEA → EU/Am` (4 thuốc), `AdaptiveTransfer_SalTau` tăng `LL` tối thiểu **`>= +0,80` nats** so với `AdaptiveTransfer_NoTau` (`-3,067`), vượt `ZeroShot_SelfDecouple` (`-3,047`), VÀ đạt `EA` cao hơn `AdaptiveTransfer_NoTau` (`> 0,5405`).
- **HBA3** (tin 80) **Thắng trọn 4 hướng chuyển giao xuyên lục địa thực tế (chữa dứt điểm `HAZ9`):** Trung bình 4 hướng thực địa, `AdaptiveTransfer_SalTau_ProgESS` vượt `ZeroShot_SelfDecouple` ít nhất **`+0,50` nats** (`LL >= -1,882`), vượt `AdaptiveTransfer_NoTau_ProgESS` về cả `LL` lẫn `EA`, ĐỒNG THỜI giữ độ phủ TB **`>= 0,88`** và VME TB **`<= 0,08`**.
- **HBA4** (tin 75) **Ngay cả `SelfTau` không cần loài nguồn vẫn giải cứu mạnh xuyên lục địa, và `SalTau` nhỉnh hơn `SelfTau`:** Trung bình 4 hướng, `AdaptiveTransfer_SelfTau_ProgESS` tăng `LL` ít nhất **`+0,40` nats** so với `NoTau`, VÀ `SalTau` đạt `LL` cao hơn `SelfTau`.
- **HBA5** (tin 85) **`SalTau` chữa dứt điểm nghịch lý `n_lab = 20` trên cả hai chi:** Tại `n_lab = 20` (5 split), `AdaptiveTransfer_SalTau` tăng `LL` tối thiểu **`>= +0,30` nats** trên *E. coli* và **`>= +0,40` nats** trên *K. pneumoniae* so với `NoTau`, ĐỒNG THỜI trên *E. coli* vượt luôn `ZeroShot_CoreMask` (`> -1,8074` — thêm `20` nhãn trở nên tốt hơn đơn điệu so với `0` nhãn!).
- **HBA6** (tin 80) **Vượt `NoTau` ở `n_lab = 50` và không hồi quy ở `n_lab = 100`:** Tại `n_lab = 50`, `AdaptiveTransfer_SalTau` đạt `LL` cao hơn `NoTau` trên CẢ *E. coli* lẫn *K. pneumoniae*; tại `n_lab = 100`, giữ `LL >= LL(NoTau) - 0,02` trên cả 2 loài với *E. coli* `EA >= 0,88` và *K. pneumoniae* `VME <= 0,03`.
- **HBA7** (tin 75) **`SelfTau` không loài nguồn cải thiện cả mô hình huấn luyện từ đầu (`Scratch_ESM2_Decoupled`):** Tại cả `n_lab = 20` lẫn `n_lab = 50`, `Scratch_ESM2_Decoupled_SelfTau` đạt `LL` cao hơn `Scratch_ESM2_Decoupled_NoTau` trên **CẢ** *E. coli* lẫn *K. pneumoniae* (`4/4` phép so sánh).
- **HBA8** (tin 80) **`SalTau` giải cứu mạnh sụp đổ `LL` của chọn mẫu chủ động tại `n_lab = 20`:** Tại `n_lab = 20`, `Active_SalTau` tăng `LL` tối thiểu **`>= +0,50` nats** trên *E. coli* và **`>= +0,40` nats** trên *K. pneumoniae* so với `Active_NoTau` (`HAZ`).
- **HBA9** (tin 60) **Sau khi vá ngưỡng bậc trống, `Active_SalTau_ProgESS` ở `n_lab = 50` vượt Random về `EA` trên cả 2 chi và thắng `LL` ít nhất 1 chi:** Tại `n_lab = 50`, `Active_SalTau_ProgESS` có `EA` cao hơn `AdaptiveTransfer_SalTau` (Random) trên cả 2 chi, `LL` cao hơn ít nhất 1 chi, và độ phủ **`>= 0,88`** trên cả 2 chi.
- **HBA10** (tin 85) **Khẳng định nhân quả trên thí nghiệm cắt bỏ thu hẹp panel (Bắc Mỹ hẹp nhân tạo → Châu Âu nguyên vẹn):** Trung bình 6 thuốc *E. coli* (5 hạt giống), `AdaptiveTransfer_SalTau` vượt `AdaptiveTransfer_NoTau` tối thiểu **`>= +0,50` nats** về `LL` VÀ có `EA` cao hơn, ĐỒNG THỜI `AdaptiveTransfer_SelfTau` cũng vượt `NoTau` về `LL`.

Dự báo số lần trượt: `0,10 + 0,15 + 0,20 + 0,25 + 0,15 + 0,20 + 0,25 + 0,20 + 0,40 + 0,15 = 2,05` trên 10 phép thử thật (độ tin trung bình `79,5%`).
