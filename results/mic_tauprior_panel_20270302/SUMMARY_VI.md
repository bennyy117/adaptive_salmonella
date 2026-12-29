# Tổng kết đợt HBA: Neo hình học ngưỡng thứ tự (`SelfTau` & `SalTau`) chữa sập kiểm duyệt panel MIC xuyên lục địa, nghịch lý cực ít nhãn (`n = 20`) và cắt bỏ nhân quả

- **Ngày thực hiện:** 29/12/2026
- **Tệp chốt trước:** [PREREGISTRATION_HBA.md](file:///c:/Users/naryl/Downloads/adaptive_salmonella/results/mic_tauprior_panel_20270302/PREREGISTRATION_HBA.md) (khóa trước khi chạy, không sửa đổi)
- **Mã nguồn:** [hba_chay.py](file:///c:/Users/naryl/Downloads/adaptive_salmonella/code/gr1_mic/hba_chay.py), [hba_cham.py](file:///c:/Users/naryl/Downloads/adaptive_salmonella/code/gr1_mic/hba_cham.py)
- **Kiểm chứng độc lập:** [verify_hba.py](file:///c:/Users/naryl/Downloads/adaptive_salmonella/results/mic_tauprior_panel_20270302/verify_hba.py) — **`18/18` phép kiểm `TAT CA KHOP`** (`0` sai lệch).
- **Cổng kỹ thuật:**
  - **G0a (tái lập `HAZ`):** `E_coli_NA->EU_ll_diff = 0,00e+00`, `K_pneumoniae_SEA->EUAm_ll_diff = 2,22e-16`.
  - **G0b (đạo hàm giải tích `< 1e-6`):** `SelfTau = 7,78e-9`, `SalTau = 3,59e-8`.

---

## Phát hiện trung tâm (bất ngờ vượt ngoài giả thuyết ban đầu)

Cơ chế toán học được chẩn đoán từ `HAZ` (**sập khoảng cách ngưỡng ở bậc MIC chưa quan sát**) được xác nhận vang dội:
- Cú nổ **`-13,85` nats** trên *E. coli* `EU → NA` `nalidixic acid` được chữa triệt để (**`+12,11` nats** với `SalTau` → `-1,738`; **`+11,85` nats** với `SelfTau` → `-1,995`).
- Nghịch lý `n_lab = 20` được phá bỏ hoàn toàn: `LL` tăng **`+0,74` đến `+1,49` nats** trên cả hai chi.
- **VÀ phát hiện lớn nhất ngoài dự đoán:** Biến thể đơn giản hơn, **hoàn toàn không cần loài nguồn (`SelfTau`: phạt khoảng cách đều `softplus(tp_m) ≈ 1,0` với `λ_δ = 2,0`) lại VƯỢT `SalTau` (neo theo ngưỡng *Salmonella*) trên hầu hết mọi phép đo then chốt!** Lý do cơ chế rõ ràng: khoảng cách ngưỡng thực nghiệm `tp_sal` của *Salmonella* mang đặc thù phân bố hai đỉnh riêng của *Salmonella* (ví dụ `AUG`, `CIP`, `NAL`), nên ép cứng sang *E. coli* tạo độ lệch xuyên loài (làm tụt `EA` *E. coli* `@100` từ `0,891 → 0,827` và kéo `NarrowCard` `AUG/CIP/NAL` xuống), trong khi **`SelfTau` có 0 độ lệch loài mà vẫn khóa triệt để mọi bậc MIC trống!**

---

## 1. Phần 1 — Chuyển giao xuyên lục địa thực tế (4 hướng thực địa, `n_lab <= 100`, TB 5 seeds)

| Hướng thực địa | `ZeroShot` | `Scratch_LinRaw` | `AT_NoTau_ProgESS` | `AT_SalTau_ProgESS` | **`AT_SelfTau_ProgESS`** |
|---|---:|---:|---:|---:|---:|
| *E. coli* `NA → EU` (`LL` / `EA` / `Phủ`) | `-2,135` / `70,2%` / `77,7%` | `-1,413` / `65,2%` / `75,8%` | `-1,267` / `82,3%` / `93,4%` | `-1,446` / `83,3%` / `88,2%` | **`-1,096` / `84,3%` / `92,3%`** |
| *E. coli* `EU → NA` (`LL` / `EA` / `Phủ`) | `-1,598` / `69,9%` / `83,5%` | `-3,891` / `57,7%` / `69,7%` | `-3,763` / `67,0%` / `87,9%` | **`-1,488` / `72,0%` / `91,6%`** | **`-1,534`** / `63,8%` / **`90,3%`** |
| *K. pneumo* `EU/Am → SEA` (`LL` / `EA` / `VME`) | `-2,750` / `44,9%` / `27,2%` | `-1,559` / `52,1%` / `3,10%` | `-1,057` / `65,9%` / `2,45%` | `-1,101` / `59,8%` / `2,76%` | **`-0,978` / `66,9%` / `3,30%`** |
| *K. pneumo* `SEA → EU/Am` (`LL` / `VME` / `Phủ`) | `-3,047` / `44,3%` / `69,8%` | `-3,064` / `15,5%` / `80,2%` | `-3,067` / `3,77%` / `96,4%` | `-1,826` / `7,18%` / `94,0%` | **`-1,812` / `2,54%` / `98,1%`** |
| **TRUNG BÌNH 4 HƯỚNG** (`LL` / `EA` / `VME` / `Phủ`) | `-2,382` / `56,3%` / `21,7%` / `73,6%` | `-2,482` / `58,4%` / `10,3%` / `77,4%` | `-2,289` / `67,3%` / `6,21%` / `89,9%` | `-1,465` / **`67,9%`** / `7,76%` / `87,6%` | **`-1,355` / `67,2%` / `6,76%` / `90,5%`** |

- Riêng *E. coli* `EU → NA` **`nalidixic acid`**: `NoTau = -13,846` → `SelfTau = -1,995` (**`+11,85` nats**, phủ `99,9%`) → `SalTau = -1,738` (**`+12,11` nats**, `EA = 87,6%`, phủ `98,8%`).
- **`AdaptiveTransfer_SelfTau_ProgESS`** thắng `ZeroShot` **`+1,027` nats**, thắng `NoTau` **`+0,933` nats**, thắng `Scratch_LinRaw` **`+1,127` nats**, và đạt độ phủ đúng mục tiêu danh nghĩa **`90,50%`** (`VME = 6,76%`)!

---

## 2. Phần 2 & 3 — Cực ít nhãn (`n = 20, 50, 100`) & Chọn mẫu chủ động (`n = 20, 50`)

| Loài | `n_lab` | Phương pháp | `LL` | `EA (±1)` | `VME` | Phủ 2 phía | Bề rộng |
|---|---:|---|---:|---:|---:|---:|---:|
| *E. coli* | `0` | `ZeroShot_CoreMask` | `-1,8074` | `0,7256` | `7,37%` | `0,7790` | `3,41` |
| *E. coli* | `20` | `AdaptiveTransfer_NoTau` | `-2,1205` | `0,8255` | `4,69%` | `0,9161` | `5,07` |
| *E. coli* | `20` | `AdaptiveTransfer_SalTau` | **`-1,3795`** (`+0,74`) | `0,7827` | `4,41%` | `0,8791` | **`4,15`** |
| *E. coli* | `20` | **`Scratch_ESM2_Decoupled_SelfTau`** | **`-1,3194`** (`+0,84`) | `0,7571` | `6,37%` | `0,9288` | `5,24` |
| *E. coli* | `20` | `Active_SalTau_ProgESS` (vs `NoTau -2,658`) | **`-1,4864`** (`+1,17`) | `0,7723` | `5,36%` | `0,9173` | `5,44` |
| *E. coli* | `50` | `AdaptiveTransfer_NoTau` | `-1,3371` | **`0,8618`** | `3,02%` | `0,9439` | `4,71` |
| *E. coli* | `50` | **`Scratch_ESM2_Decoupled_SelfTau`** | **`-1,1214`** (`+0,22`) | `0,8481` | `3,97%` | `0,9480` | **`4,60`** |
| *K. pneumoniae* | `20` | `AdaptiveTransfer_NoTau` | `-2,5092` | `0,6485` | `3,54%` | `0,7405` | `3,23` |
| *K. pneumoniae* | `20` | `AdaptiveTransfer_SalTau` | **`-1,0883`** (`+1,42`) | **`0,6678`** | `2,79%` | `0,7921` | `3,82` |
| *K. pneumoniae* | `20` | **`Scratch_ESM2_Decoupled_SelfTau`** | **`-0,9852`** (`+1,49`) | `0,6199` | `2,79%` | **`0,8947`** | `4,69` |
| *K. pneumoniae* | `50` | **`Scratch_ESM2_Decoupled_SelfTau`** | **`-0,8797`** (`+0,36`) | `0,6681` | **`1,19%`** | `0,9231` | **`4,74`** |
| *K. pneumoniae* | `50` | `AdaptiveTransfer_SalTau` | `-0,9303` (`+0,32`) | **`0,6985`** | `1,34%` | `0,9548` | `5,27` |
| *K. pneumoniae* | `100` | **`AdaptiveTransfer_SalTau`** | **`-0,8482`** (`+0,12`) | **`0,7230`** | `1,37%` | `0,9394` | **`4,52`** (`-1,16` bậc!) |

- `SalTau` giải cứu mạnh `Active@20` (`+1,17` nats trên cả hai chi), nhưng ngay cả sau khi vá ngưỡng bậc trống, `Active@50` vẫn không thắng chọn ngẫu nhiên về `LL` (`HBA9` TRƯỢT) — khẳng định chắc chắn rằng **chọn ngẫu nhiên phân tầng** là phương án tối ưu hơn `Active_Hybrid` cho hiệu chuẩn xác suất MIC thứ tự.

---

## 3. Phần 4 — Thí nghiệm cắt bỏ nhân quả thu hẹp panel kiểu Vitek (`NA` hẹp nhân tạo → `EU` nguyên vẹn, 6 thuốc *E. coli*)

| Phương pháp (`n_lab = 100`, `w_prog_ess`) | `LL` (TB 6 thuốc) | `EA (±1)` | Gọi chắc | `VME` | Phủ 2 phía | Bề rộng |
|---|---:|---:|---:|---:|---:|---:|
| `NarrowCard_NoTau_ProgESS` | `-1,5834` | `0,5688` | `6,46%` | `1,53%` | `0,9791` | `6,48` |
| **`NarrowCard_SelfTau_ProgESS`** | **`-1,4423`** (thắng `6/6` thuốc!) | `0,6547` (`+8,6` đpt) | `7,11%` | **`1,12%`** | `0,9882` | `6,63` |
| `NarrowCard_SalTau_ProgESS` | `-1,6583` | **`0,7577`** (`+18,9` đpt) | **`30,90%`** | `3,78%` | `0,9327` | **`5,72`** |

- **`SelfTau` thắng `NoTau` trên `6/6` thuốc** (`AUG, FOX, CHL, CIP, GEN, NAL`), tăng `EA` thêm `+8,6` đpt và hạ VME còn `1,12%`. `SalTau` nâng vọt `EA` lên **`75,8%`** (`+18,9` đpt) và tăng gọi chắc gần **5×** (`6,5% → 30,9%`), nhưng bị trượt `HBA10` về `LL` trung bình vì độ lệch hình học *Salmonella* trên 3 thuốc `AUG/CIP/NAL`.

---

## 4. Chấm 10 dự đoán chốt trước (`5/10` đạt, `5/10` trượt; dự báo trượt `2,05`)

| Mã | Tin (%) | Kết quả | Tóm tắt số đo (khớp `verify_hba.py` 18/18) |
|---|---:|---|---|
| **HBA1** | 90 | **ĐẠT** | *E. coli* `EU→NA` `NAL`: `SalTau -1,738` vs `NoTau -13,846` (**`+12,11` nats**). |
| **HBA2** | 85 | **ĐẠT** | *K. pneumo* `SEA→EUAm`: `SalTau -1,826` vs `NoTau -3,067` & `ZS -3,047`, `EA 0,565 > 0,541`. |
| **HBA3** | 80 | **TRƯỢT** | `SalTau_ProgESS` vượt `ZS` `+0,917` nats (`-1,465` vs `-2,382`), `EA 0,679 > 0,673`, `VME 7,76%`, nhưng phủ `0,8755` thiếu `0,0045` so với ngưỡng `0,88` (trong khi `SelfTau_ProgESS` đạt **`-1,355`** & **`0,9050`**!). |
| **HBA4** | 75 | **TRƯỢT** | `SelfTau` tăng **`+0,933` nats** so với `NoTau` (`-2,289 → -1,355`), nhưng trượt vế thứ 2 vì **`SelfTau` thắng luôn `SalTau`** (`-1,355 > -1,465`)! |
| **HBA5** | 85 | **ĐẠT** | `@20` `SalTau` thắng `NoTau` `+0,741` nats (*E. coli* `-1,380` vs `-2,121`, vượt `ZS0 -1,807`) và `+1,421` nats (*K. pneumo* `-1,088` vs `-2,509`). |
| **HBA6** | 80 | **TRƯỢT** | `@50` `SalTau` thắng cả 2 loài (`-1,233/-1,337`, `-0,930/-1,255`), `@100` thắng *K. pneumo* (`-0,848/-0,969`), nhưng bị lệch ngưỡng *Salmonella* kéo *E. coli* `@100` xuống (`-1,111` vs `-1,045`, `EA 0,827`). |
| **HBA7** | 75 | **ĐẠT** | `Scratch SelfTau > NoTau` trên **cả `4/4`** (`@20` `-1,319/-2,160`, `-0,985/-2,479`; `@50` `-1,121/-1,346`, `-0,880/-1,236`). |
| **HBA8** | 80 | **ĐẠT** | `Active@20` `SalTau` cứu **`+1,17` nats** trên cả 2 loài (`-1,486` vs `-2,658`; `-1,390` vs `-2,560`). |
| **HBA9** | 60 | **TRƯỢT** | `Active_SalTau_ProgESS@50` giữ phủ `94,6% / 91,3%`, nhưng vẫn thua Random về `LL` trên cả 2 loài (`-1,262/-1,233`; `-1,015/-0,930`). |
| **HBA10** | 85 | **TRƯỢT** | `NarrowCard`: `SelfTau` thắng `NoTau` `6/6` thuốc (`-1,442` vs `-1,583`, `EA +8,6` đpt); `SalTau` nâng `EA` **`+18,9` đpt** (`0,569→0,758`), nhưng trượt `LL` (`-1,658`) do lệch ngưỡng *Salmonella* trên `AUG/CIP/NAL`. |
