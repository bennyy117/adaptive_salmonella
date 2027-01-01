# Tổng kết đợt HAZ: Tách lõi–phụ kiện không cần loài nguồn (`SelfCoreDecouple`), Chuyển giao thích nghi Empirical-Bayes (`AdaptiveTransfer`), Chọn mẫu chủ động (`Active_Hybrid`), và Chuyển giao xuyên lục địa thực tế

- **Ngày thực hiện:** 29/12/2026
- **Tệp chốt trước:** [PREREGISTRATION_HAZ.md](file:///c:/Users/naryl/Downloads/adaptive_salmonella/results/mic_unified_adaptive_20270301/PREREGISTRATION_HAZ.md) (khóa trước khi chạy, không sửa đổi)
- **Mã nguồn:** [haz_chay.py](file:///c:/Users/naryl/Downloads/adaptive_salmonella/code/gr2_mic/haz_chay.py), [haz_cham.py](file:///c:/Users/naryl/Downloads/adaptive_salmonella/code/gr2_mic/haz_cham.py)
- **Kiểm chứng độc lập:** [verify_haz.py](file:///c:/Users/naryl/Downloads/adaptive_salmonella/results/mic_unified_adaptive_20270301/verify_haz.py) — **`19/19` phép kiểm `TAT CA KHOP`** (`0` sai lệch).
- **Cổng kỹ thuật:**
  - **G0a (tái lập `HAW`/`HAX`/`HAY`):** `sal_sot_diff = 0` (`46`), `ec_sot_diff = 0` (`23`), `kp_sot_diff = 0` (`634`).
  - **G0b (đạo hàm giải tích `< 1e-6`):** `alpha0_0 = 2,89e-9`, `alpha0_1_l8 = 2,73e-9`.
  - **G0c (0% rò rỉ):** `SelfCoreDecouple` chỉ dùng bộ gen chưa gắn nhãn (`pool_idx` ở Phần 2–3); chọn `(\alpha_0^*, \lambda_0^*)` lồng CV hai tầng (3-fold inner CV bên trong mỗi gấp ngoài của 5-fold OOF conformal).

---

## 1. Phần 1 — `SelfCoreDecouple` không cần loài nguồn (`tau_tight = 0,97, p_core = 0,80`)

Chỉ cần cụm alen chặt (`cos >= 0,97`) có tỉ lệ hiện diện `>= 0,80` trên chính bộ gen đích không nhãn (không cần biết loài nguồn *Salmonella*, không nhãn MIC, không tên gene), cắt toàn bộ cạnh lõi–phụ kiện (`is_core[u] != is_core[v]`):
- **Zero-shot (`n_lab = 0`, `w_prog_ess`) — `HAZ1` ĐẠT:**
  - *Salmonella* 10 serovar mới (`14.683` obs): cắt đúng **`0`** cạnh, tái lập chính xác tuyệt đối `HAW` (`46` bỏ sót, `VME = 2,12%`, gọi chắc `72,14%`, phủ `92,18%`, `LL = -0,9684`).
  - *E. coli* (`2.944` obs): cắt `41` cạnh `BlaEC ↔ CMY-2`, tái tạo trọn vẹn giải cứu *E. coli* (`FOX` gọi chắc `5,2% → 77,53%`, `AUG` `0,3% → 50,79%`, `LL -2,3616 → -1,6156`, phủ 6 thuốc `77,34%`, `VME = 6,33%`).
  - *K. pneumoniae* (`2.400` obs): cắt `14` cạnh, giảm bỏ sót `634 → 523` (`VME 40,1% → 33,1%`), tăng phủ `67,2% → 69,8%`.
- **Chữa dứt điểm sụp đổ `Scratch_ESM2` trên *E. coli* (`HAY10`) — `HAZ2` & `HAZ3` ĐẠT:**
  - Tại `n_lab = 100` trên *E. coli*, `Scratch_ESM2_Decoupled` nâng `EA` **amox-clav** thêm **`+29,9` đpt** (`0,4861 → 0,7849`, vượt `Scratch_LinRaw` `0,7615`) và **cefoxitin** thêm **`+27,4` đpt** (`0,6041 → 0,8783`, vượt `Scratch_LinRaw` `0,8547`).
  - Tại `n_lab = 50`, `Scratch_ESM2_Decoupled` vượt `Scratch_LinRaw` trên **CẢ hai chi**: *E. coli* `-1,3458` vs `-1,4273` (`+0,082` nats), *K. pneumoniae* `-1,2358` vs `-1,3081` (`+0,072` nats).

---

## 2. Phần 2 — `AdaptiveTransfer` (Empirical-Bayes Inner-CV Shrinkage, `HAZ4`, `HAZ5`, `HAZ6` ĐẠT)

### 2.1. Cường độ chuyển giao hiệu dụng $\mathbb{E}[\alpha_0^* \lambda_0^*]$ tự học theo từng thuốc (`n_lab = 50, 100`)

| Loài / Nhóm thuốc | Tỉ lệ giữ tiên nghiệm (`alpha0 = 1`) | $\mathbb{E}[\alpha_0^* \lambda_0^*]$ | Giải thích sinh học |
|---|---:|---:|---|
| ***K. pneumoniae* — `gentamicin`** | `0,70` | **`5,60`** | Enzyme sửa đổi aminoglycoside dùng chung mạnh với *Salmonella* |
| ***E. coli* — TB 6 thuốc** (`AUG 3,80`, `GEN 3,35`, `FOX 2,25`) | `0,58` | **`2,24`** | Chi chị em, plasmid kháng tương đồng cao |
| ***K. pneumoniae* — `AUG / FOX / CIP`** (`AUG 0,65`, `FOX 0,80`) | `0,33` (`FOX: 0,10`) | **`1,22`** | Inner-CV tự **tắt 90%** tiên nghiệm trên `FOX` do carbapenemase mới (`blaKPC`/`blaNDM-1`) |

### 2.2. Hiệu năng đường cong `n_lab = 20 → 200` (TB 5 split phân tầng)

| Loài | `n_lab` | Phương pháp | `LL` | `EA (±1)` | `VME` | Phủ 2 phía | Bề rộng |
|---|---:|---|---:|---:|---:|---:|---:|
| ***E. coli*** | `20` | **`AdaptiveTransfer`** | **`-2,1205`** | **`0,8255`** | **`4,69%`** | **`0,9161`** | **`5,07`** |
| *E. coli* | `20` | `Scratch_ESM2_Decoupled` | `-2,1597` | `0,7504` | `7,88%` | `0,9262` | `5,74` |
| *E. coli* | `20` | `Scratch_LinRaw` | `-2,2539` | `0,7193` | `11,06%` | `0,9155` | `5,48` |
| *E. coli* | `100` | **`AdaptiveTransfer`** | **`-1,0454`** | **`0,8912`** | **`4,19%`** | **`0,9332`** | **`3,49`** |
| *E. coli* | `100` | `Scratch_ESM2_Decoupled` | `-1,0497` | `0,8699` | `4,30%` | `0,9313` | `3,91` |
| *E. coli* | `100` | `Scratch_LinRaw` | `-1,1151` | `0,8495` | `4,86%` | `0,9344` | `3,99` |
| ***K. pneumoniae*** | `50` | **`AdaptiveTransfer`** | `-1,2548` | `0,6728` | `1,50%` | `0,9585` | `5,80` |
| *K. pneumoniae* | `50` | `Transfer_FineTune` (cố định) | `-1,2788` | `0,6652` | `1,55%` | `0,9679` | `5,87` |
| *K. pneumoniae* | `100` | **`AdaptiveTransfer`** | **`-0,9686`** | **`0,7132`** | **`1,11%`** | **`0,9615`** | `5,68` |
| *K. pneumoniae* | `100` | `Scratch_ESM2_Decoupled` | `-0,9652` | `0,6982` | `1,39%` | `0,9597` | `5,61` |
| *K. pneumoniae* | `200` | **`AdaptiveTransfer`** | **`-0,8215`** | `0,7172` | `1,63%` | `0,9222` | `4,35` |
| *K. pneumoniae* | `200` | `Scratch_ESM2_Decoupled` | `-0,8199` | `0,7197` | `1,60%` | `0,9140` | `4,15` |

- `AdaptiveTransfer` vượt `Transfer_FineTune` cố định ở **mọi cỡ mẫu** trên *K. pneumoniae* (`LL` TB `50/100/200`: `-1,0150` vs `-1,0313`), đạt `EA` cao nhất tại `n = 100` (`0,7132`, `VME = 1,11%`), hội tụ cách `Scratch_ESM2_Decoupled` chỉ `0,0016` nats tại `n = 200`, đồng thời **thống trị tuyệt đối trên *E. coli*** (`EA@100 = 0,8912`).

---

## 3. Phần 3 — Chọn mẫu chủ động không nhãn (`Active_Hybrid`) — Phát hiện âm có giá trị thực hành (`HAZ7`, `HAZ8` TRƯỢT)

- **Cải thiện `EA (±1 bậc)` ở `n_lab = 50`:** `Active_Hybrid` đạt `EA` cao nhất trong mọi phương án tại `n_lab = 50` trên **cả hai chi** (*E. coli* **`0,8730`** vs Random `0,8618`; *K. pneumoniae* **`0,6919`** vs Random `0,6728`, `+1,9` đpt).
- **Nhưng làm giảm `LL` kiểm duyệt** (`E. coli@20: -2,658` vs `-2,121`; `K. pneumo@50: -1,451` vs `-1,255`) vì gom ưu tiên chủng giàu phụ kiện hiếm làm lệch phân bố biên các mức MIC, kéo sai các ngưỡng đuôi của hồi quy thứ tự.
- **Vai trò khử lệch bắt buộc của `w_prog_ess`:** Dưới dịch phân bố chọn mẫu chủ động, `Active_Unweighted` vỡ phủ ở `n = 20` (*E. coli* `86,7%`, *K. pneumoniae* `71,5%`) và bị quá bảo thủ ở `K. pneumoniae@50` (chỉ gọi chắc `0,53%`, bề rộng `5,68`). `Active_ProgESS` khôi phục phủ lên **`93,3%` / `98,7%`** (`n = 20`) và **`94,2%` / `88,6%`** (`n = 50`), đồng thời tăng gọi chắc `K. pneumoniae@50` **14×** (`0,53% → 7,37%`) và thu hẹp bề rộng `0,85` bậc (`5,68 → 4,83`).

---

## 4. Phần 4 — Chuyển giao xuyên lục địa thực tế (`HAZ10` ĐẠT đột phá; `HAZ9` lộ bất đối xứng panel MIC)

| Hướng thực địa (`n_lab <= 100` nguồn → Mù 100% đích) | Phương pháp | `LL` | `EA (±1)` | `VME` | Phủ 2 phía | Bề rộng |
|---|---|---:|---:|---:|---:|---:|
| *E. coli* **`NA → EU`** (Bắc Mỹ → Châu Âu/Phi/Á) | `ZeroShot_SelfDecouple` | `-2,135` | `0,702` | `10,62%` | `0,777` | `4,35` |
| *E. coli* **`NA → EU`** | `Scratch_LinRaw` | `-1,413` | `0,652` | `10,03%` | `0,758` | `4,20` |
| *E. coli* **`NA → EU`** | `AdaptiveTransfer_Unw` | `-1,267` | `0,823` | `7,37%` | `0,848` | `3,64` |
| *E. coli* **`NA → EU`** | **`AdaptiveTransfer_ProgESS`** | **`-1,267`** | **`0,823`** | `8,50%` | **`0,934`** | `5,24` |
| *E. coli* **`EU → NA`** (Châu Âu/Phi/Á → Bắc Mỹ) | `AdaptiveTransfer_Unw` | `-3,763` | `0,670` | `10,54%` | `0,661` | `3,50` |
| *E. coli* **`EU → NA`** | **`AdaptiveTransfer_ProgESS`** | `-3,763` | `0,670` | `10,11%` | **`0,879`** (`+21,9` đpt) | `4,87` |
| *K. pneumo* **`EU/Am → SEA`** (Âu/Mỹ → VN + Thái Lan) | `ZeroShot_SelfDecouple` | `-2,750` | `0,449` | `27,20%` | `0,636` | `4,72` |
| *K. pneumo* **`EU/Am → SEA`** | `Scratch_LinRaw` | `-1,559` | `0,521` | `3,10%` | `0,840` | `4,28` |
| *K. pneumo* **`EU/Am → SEA`** | **`AdaptiveTransfer_ProgESS`** | **`-1,057`** | **`0,659`** | **`2,45%`** | `0,820` | **`3,64`** |
| *K. pneumo* **`SEA → EU/Am`** (VN + Thái Lan → Âu/Mỹ) | `AdaptiveTransfer_Unw` | `-3,067` | `0,541` | `13,85%` | `0,751` | `4,29` |
| *K. pneumo* **`SEA → EU/Am`** | **`AdaptiveTransfer_ProgESS`** | `-3,067` | `0,541` | **`3,77%`** | **`0,964`** (`+21,4` đpt) | `6,91` |
| **TRUNG BÌNH 4 HƯỚNG** | `ZeroShot_SelfDecouple` | `-2,382` | `0,563` | `21,73%` | `0,736` (min `0,636`) | `4,18` |
| **TRUNG BÌNH 4 HƯỚNG** | `Scratch_LinRaw` | `-2,482` | `0,584` | `10,27%` | `0,774` (min `0,697`) | `4,38` |
| **TRUNG BÌNH 4 HƯỚNG** | `AdaptiveTransfer_Unw` | `-2,289` | **`0,673`** | `8,39%` | `0,765` (min `0,661`) | `3,72` |
| **TRUNG BÌNH 4 HƯỚNG** | **`AdaptiveTransfer_ProgESS`** | **`-2,289`** | **`0,673`** | **`6,21%`** | **`0,8994`** (min **`0,820`**) | `5,16` |

- **Khám phá quan trọng về bất đối xứng panel MIC xuyên lục địa (giải thích `HAZ9` & tôn vinh `HAZ10`):**
  - Chuyển từ châu lục dùng **panel pha loãng rộng** sang panel hẹp (`NA → EU` *E. coli*: `+0,87` nats, `EA 82,3%`, phủ `93,4%`; `EU/Am → VN+Thái Lan` *K. pneumoniae*: **`+1,69` nats**, `EA 65,9%` vs `52,1%` `LinRaw`, `VME 2,45%` vs `27,2%` zero-shot!) thắng lớn trên **tất cả 10/10 cặp thuốc**.
  - Chiều ngược lại (`EU → NA` *E. coli*, nơi `NAL` Châu Âu chỉ có `24` đọc chính xác nên không quan sát các bậc thấp `1–2 mg/L`, kéo `LL` riêng `NAL` xuống `-13,85` nats cho cả `Scratch_LinRaw` lẫn `AdaptiveTransfer`; và `SEA → EU/Am` *K. pneumoniae* chỉ có `23–45` đọc chính xác/thuốc) làm **conformal không trọng số sập thảm hại** (`NAL` còn **`16,3%`**, `CHL` còn **`47,9%`**, *K. pneumoniae* `FOX` còn **`50,2%`**).
  - Chính lúc đó **`w_prog_ess` tự động phát hiện dịch phân bố và cứu độ phủ nhảy vọt** (`NAL`: **`16,3% → 94,9%`**, `CHL`: **`47,9% → 98,2%`**, `FOX`: **`50,2% → 99,3%`**), kéo độ phủ trung bình 4 hướng thực địa lên đúng **`89,94%`** (so với `76,48%` không trọng số) và giảm VME `SEA → EU/Am` **3,7×** (`13,85% → 3,77%`).

---

## 5. Chấm 10 dự đoán chốt trước (`7/10` đạt, `3/10` trượt; dự báo trượt `2,45`)

| Mã | Tin (%) | Kết quả | Tóm tắt số đo (khớp `verify_haz.py` 19/19) |
|---|---:|---|---|
| **HAZ1** | 90 | **ĐẠT** | `SelfCoreDecouple` cắt `0` cạnh *Salmonella* (`sot=46`), cứu *E. coli* (`FOX chac=0,775`, `AUG=0,508`, `LL=-1,616`, `cov=0,773`, `VME=0,063`). |
| **HAZ2** | 85 | **ĐẠT** | *E. coli* `@100` `Scratch_ESM2_Decoupled`: `AUG EA +0,299` (`0,486→0,785`), `FOX EA +0,274` (`0,604→0,878`). |
| **HAZ3** | 75 | **ĐẠT** | `Scratch@50` `Decoupled > LinRaw` trên cả 2 chi (*E. coli* `-1,346` vs `-1,427`; *K. pneumo* `-1,236` vs `-1,308`). |
| **HAZ4** | 80 | **ĐẠT** | `eff_lam` chọn bởi inner-CV: *K. pneumo* `GEN 5,60` & *E. coli* `2,24` > *K. pneumo* `AUG/FOX/CIP 1,22`. |
| **HAZ5** | 75 | **ĐẠT** | *K. pneumo*: `AT` thắng `FT` cố định (`-1,015` vs `-1,031`), cách `ScrD` `0,003/0,002` nats (`@100/@200`), `VME 1,1%/1,6%`, `cov 96,2%/92,2%`. |
| **HAZ6** | 80 | **ĐẠT** | *E. coli*: `AT` thắng cả `ScrD` & `LinRaw` về `LL` & `EA` ở `@20` & `@100`, đạt `EA@100=0,8912`, `VME=4,19%`. |
| **HAZ7** | 65 | **TRƯỢT** | `Active@20` `LL` thấp hơn Random (`-2,658` vs `-2,121`; `-2,560` vs `-2,509`) do lệch phân bố biên mức MIC. |
| **HAZ8** | 65 | **TRƯỢT** | `Active@50` tăng `EA` cả 2 chi (`0,873`, `0,692`) và `Active_ProgESS` giữ phủ `94,2% / 88,6%`, nhưng `LL` vẫn kém Random (`-1,369/-1,451`). |
| **HAZ9** | 75 | **TRƯỢT** | 4 hướng xuyên lục địa: `AT_ProgESS` thắng `LinRaw` (`LL -2,289` vs `-2,482`; `EA 0,673` vs `0,584`; `VME 6,21%`), nhưng chỉ hơn `ZS` `+0,094` nats (vì `EU→NA` `NAL` chỉ có `24` đọc chính xác kéo `-13,85` nats). |
| **HAZ10** | 65 | **ĐẠT** | `ProgESS` vs `Unw` xuyên lục địa: `min_cov` **`0,8204` vs `0,6606`**, `mean_cov` **`0,8994` vs `0,7648`**, `VME 6,21%`. |
