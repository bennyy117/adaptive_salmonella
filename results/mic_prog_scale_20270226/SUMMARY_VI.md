# Đợt HAW: Hiệu chuẩn Conformal trên không gian tiên lượng & sàn ESS (100% không danh mục), Định luật tỷ lệ ESM-2 (`8M → 35M → 150M`), Chuyển giao chéo họ (`LOFO`) và Kiểm toán đa hạt giống túi xúc tác `blaCMY-2`

Chạy ngày 29/12/2026 trên dữ liệu *Salmonella* BV-BRC thật (`1.677` bộ gen 8 serovar LOSO + `2.120` bộ gen 10 serovar mới `14.683` quan sát / `2.172` R + `3` serovar đối chứng `6.001` quan sát / `502` R; `179/179` protein NDARO; `7` thuốc CLSI, nhãn kháng khoảng `kiem_duyet`).

- **Chốt trước:** [PREREGISTRATION_HAW.md](PREREGISTRATION_HAW.md) (viết trước mọi lần khớp mô hình).
- **Mã nguồn:** `code/gr2_mic/{haw_trich_scale,haw_conformal,haw_chay,haw_cham}.py`.
- **Cổng G0a (tái lập tuyệt đối mốc HAT & HAV):** `hat_A_sot_diff = 0`, `hat_B_sot_diff = 0`, `hav_H_sot_diff = 0`, sai khác độ phủ 62 ô `<= 2,22e-16`.
- **Cổng G0b (chia đôi sàn Kish ESS):** `err = 0,00e+00`, `ratio_err = 0,00e+00`.
- **Kiểm chứng độc lập:** `verify_haw.py` → `verify_haw.txt`: **`31/31` phép kiểm khớp (`0` lệch, `TAT CA KHOP`)**.

---

## Năm phát hiện lớn của đợt HAW (`9/10` dự đoán đạt, dự báo trượt `3,10`)

1. **Đột phá 1 — Đường ống 100% không danh mục từ đầu tới cuối (`ESM2_150M_HomGraph` + `w_prog_ess`, KHÔNG `P1a` 30 họ, KHÔNG `alB` quy tắc allele) đánh bại nền `A` của Bản thảo 2 trên MỌI TRỤC đồng thời (`HAW1` ĐẠT):**
   - Với trọng số không gian tiên lượng kèm sàn Kish ESS (`w_prog_ess`, `ρ_min = 0,15`), **`ESM2_150M_HomGraph (τ = 0,85)`** đạt:
     - **Gọi chắc `72,14%`** (cao hơn `HAT_A` `68,26%`, cao hơn `A + quy tắc` `68,04%`, và cao hơn cả mô hình có danh mục `C` `71,08%`!),
     - **Bỏ sót `46 / 2.172` (`VME = 2,12%`)** — giảm **`34,3%`** bỏ sót so với `HAT_A` (`70`), vượt `B_w30` (`57`), vượt `Kmer3_HomGraph` (`53`) và vượt chính quy tắc allele thủ công (`49`),
     - **Độ phủ hai phía 62 ô `92,18%`** (hẹp hơn `A`: **`2,783`** vs `2,835` mức), trung vị **Kish `0,2617`**, và **Ext10 log-likelihood `-0,9684` tốt nhất toàn dự án**!
   - Với **ngưỡng tự động theo phân bố rỗng xáo trộn** (`τ_null = 0,7853`, 0 siêu tham số chỉnh tay, `HAW7` ĐẠT): **`ESM2_150M_tnull + w_prog_ess`** đạt **`46/2.172` bỏ sót (`2,12%`), `69,73%` gọi chắc, `92,40%` phủ 62 ô, `0,8162` EA, `0,3118` Kish, không pha loãng đơn gene (`floR = +9,10`, `sul2 = +3,96`)**.
   - **Ghép giao 100% không danh mục (`ESM2_35M_HomGraph ∩ ESM2_ResCrossAttn`, `HAW5` ĐẠT):** Chỉ gọi nhạy khi cả hai mô hình ESM-2 cùng gọi chắc nhạy kéo bỏ sót xuống **`42 / 2.172` (`VME = 1,93%`)** dưới `w_prog_ess` (`43` dưới `w30`) — **vượt mô hình có 7 cột danh mục `C` (`43`) và ngang `C + quy tắc` (`42`), chỉ cách trần bất khả quy 41 ca thiếu allele đúng 1 ca, mà hoàn toàn không dùng một dòng danh mục thủ công nào!**

2. **Đột phá 2 — Nguyên lý thống kê cốt lõi của Conformal có trọng số dưới dịch chuyển dòng vi khuẩn (`w_prog_ess` chữa bẫy Kish của cả `HAT_A`, `HAT_B` lẫn `HAV`, `HAW2`–`HAW4` ĐẠT):**
   - Trên **`HAT_A`** (30 họ): `w_prog_ess` nâng gọi chắc trên **Typhimurium từ `50,83% → 68,86%` (`+18,03` điểm phần trăm)** và tổng thể từ `68,26% → 77,50%` (`+9,24` điểm), thu hẹp tập (`2,835 → 2,625` mức), nâng Kish từ `0,162 → 0,524`, vẫn giữ độ phủ Typhimurium **`93,24%`** (so với không trọng số tụt còn `86,10%`) và độ phủ 62 ô **`92,26%`**.
   - Trên **`HAT_B`** (67 allele — nạn nhân nặng nhất của bẫy chiều cao đợt `HAT`): `w_prog_ess` kéo gọi chắc từ `46,03% → 72,32%` (**`+26,29` điểm**), thu hẹp tập `4,043 → 2,838` mức, nâng Kish `0,075 → 0,364`, phủ 62 ô `91,88%`; riêng điều tiết sàn ESS `w_raw_ess` cũng kéo `46,03% → 62,92%` (`+16,89` điểm, phủ `94,26%`).
   - **Phát hiện cảnh báo cực quan trọng về `w_prog` KHÔNG có sàn ESS:** Nếu chạy `w_prog` mà **không** kèm sàn ESS (`ρ_min = 0,15`), một lô dịch chuyển cực đoan vẫn có thể làm trọng số suy biến và đẩy bỏ sót nổ tung (`HAT_B w_prog = 583` bỏ sót → `56` khi bật `w_prog_ess`; `ESM2_Hom179 w_prog = 83 → 47`; `ESM2_Hom179 w_raw = 168 → 47` khi bật `w_raw_ess`, đồng thời đưa LOSO bỏ sót xuống **`16/868`, độ phủ `94,05%`**!). Tức **sàn ESS không giám sát là mảnh bắt buộc** để conformal có trọng số an toàn về VME.

3. **Đột phá 3 — Phép thử loại trừ đồng dạng gần (`Leave-One-Family-Out`, LOFO): ESM-2 chuyển giao chéo họ `4/5`, trong khi `3-mer` và `ShufSeq` đều `0/5` (`HAW9` ĐẠT):**
   - Khi xoá sạch toàn bộ một họ protein khỏi tập huấn luyện (5 họ độc lập): `Lin179_Raw = 0/5`, `ShufESM2_35M = 0/5`, và **`Kmer3_HomGraph (τ = 0,30) = 0/5`**, trong khi **ESM-2 ở cả 3 quy mô (`8M`, `35M`, `150M`, `τ_null`) đều chuyển giao thành công `4/5` họ**:
     - `aac(3)-IId` từ các `aac(3)` khác: `+5,06` đến `+6,30`
     - `aac(3)-IVa` từ các `aac(3)` khác: `+4,37` đến `+6,20`
     - `blaFOX` từ `blaCMY`: `+8,21` đến `+8,50`
     - `cmlA` từ `floR` (**tăng đơn điệu theo quy mô ESM-2**): `8M = +2,87` → `35M = +3,71` → **`150M = +7,06`–`+7,08`**!
     - `sul3` từ `sul1/sul2`: `0,00` (ranh giới sinh học trung thực — đồng nhất trình tự quá thấp ở ngưỡng kiểm soát dương giả 99,5%).

4. **Đột phá 4 — Định luật tỷ lệ ESM-2 (`8M → 35M → 150M`) phân tách rõ hai chế độ (`HAW6` ĐẠT, `HAW8` TRƯỢT giàu thông tin):**
   - Trên **`ESM2_HomGraph_179` (`w30`, `τ = 0,85`)**: tỷ lệ tín hiệu/nhiễu cạnh thật/xáo tăng đơn điệu `4,9× → 12,5× → 16,8×` (`9,6× → 40,0× → 56,5×` tại `0,90`); Ext10 LL cải thiện đơn điệu **`-1,2422 → -1,0253 → -0,9684`** (`+0,274` nats!), bỏ sót giảm `66 → 48 → 48` (`46` với `w_prog_ess`), `floR` tăng `3,33 → 6,68 → 9,24`, và vượt `ShufESM2_150M` tới `119` ca bỏ sót (`48` vs `167`).
   - Trên **`ESM2_Mean_ChemBERTa` (Bilinear PCA-32, `HAW8` TRƯỢT):** `ZS48` đạt đỉnh ở `35M` (`0,9079`) rồi về `0,8551` ở `150M` (dưới vạch `0,88` đúng `0,025`, nhưng vẫn thắng `8M = 0,8272` và `Shuf150M = 0,7455` tới `+0,110`) — riêng **họ mới (novel fold)** vẫn tăng đơn điệu qua cả 3 quy mô: **`0,5462` (`8M`) → `0,8250` (`35M`) → `0,8487` (`150M`)**!

5. **Phát hiện kiểm toán đa hạt giống (`HAW10` ĐẠT) — Đóng kín câu hỏi định vị túi xúc tác:**
   - Trên 3 hạt giống độc lập (`42, 7, 123`), `ESM2_ResCrossAttn` **rất bền vững về zero-shot** (`ZS48 = 0,9431 / 0,9503 / 0,9093`; `all179 = 0,9508 / 0,9533 / 0,9434`), **nhưng** độ giàu chú ý vào motif xúc tác `blaCMY-2` ở `amoxicillin/clavulanic acid` dao động mạnh **`3,172× / 0,317× / 0,932×`** (cefoxitin `0,680× / 0,821× / 0,941×`). Kết luận dứt khoát: đỉnh `3,17×` ở hạt giống 42 là biến thiên khởi tạo; giám sát MIC 7 thuốc ở mức chủng **không đủ** để định vị tái lập túi xúc tác ở mức residue, dù đã dùng ESM-2 35M.

---

## Bảng chấm 10 dự đoán chốt trước đợt HAW (`9` đạt, `1` trượt; dự báo trượt `3,10`)

| Mã | Tin | Kết quả | Chi tiết đo được |
|---|---:|---|---|
| HAW1 | 80 | **đạt** | `ESM2_Hom(w_prog_ess)`: Kish `0,3403`, phủ `0,9232`, gọi chắc `0,6777`, bỏ sót `47` (`<= 60`) |
| HAW2 | 75 | **đạt** | `HAT_A` Typh gọi chắc `0,5083 → 0,6886` (`+0,1803`), phủ Typh `0,9324`, phủ 62 ô `0,9226` |
| HAW3 | 80 | **đạt** | `HAT_B` gọi chắc `0,4603 → 0,6292` (`w_raw_ess`, Kish `0,150`, phủ `0,9426`) & `0,7232` (`w_prog_ess`, Kish `0,364`, phủ `0,9188`) |
| HAW4 | 65 | **đạt** | `ESM2_Hom` phủ Typh: `w_prog_ess = 0,9138` > `w_unweighted = 0,8847`, phủ 62 ô `0,9232` |
| HAW5 | 65 | **đạt** | Ghép giao không danh mục (`w30`): bỏ sót `43` (`<= 45`, `42` dưới `w_prog_ess`), gọi chắc `0,6072` (giảm `0,0478`) |
| HAW6 | 65 | **đạt** | `150M LL = -0,9684` > `8M = -1,2422`; bỏ sót `150M = 48` vs `Shuf150M = 167` (`-119`) |
| HAW7 | 70 | **đạt** | `150M τ_null = 0,7853`: bỏ sót `47` (`46` dưới `w_prog_ess`), phủ `0,9220`, `floR = +9,10`, `sul2 = +3,96` |
| HAW8 | 60 | **trượt** | `ZS48 150M = 0,8551` (< `0,88`), dù vẫn thắng `8M = 0,8272` & `Shuf150M = 0,7455` (`+0,110`) và dẫn đầu novel-fold (`0,8487`) |
| HAW9 | 75 | **đạt** | LOFO chéo họ (`Δη > +1,0`): `ESM2_35M = 4/5` (`8M/150M = 4/5`) vs `Kmer3 = 0/5` & `ShufESM2 = 0/5` |
| HAW10 | 55 | **đạt** | 3 hạt giống `ResCA`: `min ZS48 = 0,9093 >= 0,90`; `cmy_aug` `[3,172, 0,317, 0,932]` (`min = 0,317 < 2,0`) |
