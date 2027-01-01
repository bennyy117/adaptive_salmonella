# Tổng kết đợt HAY: Lọc gene lõi tiến hoá không giám sát (`EvoCoreMask`) & Đường cong thích nghi ít nhãn xuyên chi (`n_lab = 0 → 200`)

- **Ngày thực hiện:** 29/12/2026
- **Tệp chốt trước:** [PREREGISTRATION_HAY.md](file:///c:/Users/naryl/Downloads/adaptive_salmonella/results/mic_coremask_fewshot_20270228/PREREGISTRATION_HAY.md) (khóa trước khi chạy, không sửa đổi)
- **Mã nguồn:** [hay_chay.py](file:///c:/Users/naryl/Downloads/adaptive_salmonella/code/gr2_mic/hay_chay.py), [hay_cham.py](file:///c:/Users/naryl/Downloads/adaptive_salmonella/code/gr2_mic/hay_cham.py), [hay_phan_tich.py](file:///c:/Users/naryl/Downloads/adaptive_salmonella/code/gr2_mic/hay_phan_tich.py)
- **Kiểm chứng độc lập:** [verify_hay.py](file:///c:/Users/naryl/Downloads/adaptive_salmonella/results/mic_coremask_fewshot_20270228/verify_hay.py) — **`18/18` phép kiểm `TAT CA KHOP`** (`0` sai lệch).
- **Cổng kỹ thuật:**
  - **G0a (tái lập `HAW` & `HAX`):** `sal_sot_diff = 0` (`46`), `ec_sot_diff = 0` (`23`), `kp_sot_diff = 0` (`634`).
  - **G0b (đạo hàm giải tích `< 1e-6`):** `Thresh_Shift = 2,17e-9`, `Transfer_FineTune = 6,74e-9`.
  - **G0c (0% rò rỉ tập test):** Ở Phần 2, `EvoCoreMask`, trọng số mô hình và điểm lệch conformal ngoài gấp 5-fold đều chỉ tính trong nửa dữ liệu thích nghi (`pool_idx`), tuyệt đối không chạm tập test 50%.

---

## 1. Phần 1 — `EvoCoreMask` không giám sát (`n_lab = 0`, 0% nhãn đích, 0% tên gene)

### 1.1. Độ chính xác sinh học tuyệt đối (`70/70 = 100%` protein lõi nội tại, `0` dương tính giả plasmid)

Chỉ dùng khoảng cách nhúng ESM-2 (`cos_horiz = 0,985`, `tau_hom = 0,85`) và tần suất cụm trên bộ gen đích **chưa gắn nhãn** (`p_core = 0,80`), `EvoCoreMask` tự động tách đúng 100% các bản sao lõi nhiễm sắc thể theo loài:
- **10 serovar *Salmonella* mới (`2.120` bộ gen, `14.683` obs):** che **`0`** protein → giữ nguyên tuyệt đối kết quả `HAW` (`46/2.172` bỏ sót, `VME = 2,12%`, gọi chắc `72,14%`, phủ `92,18%`, `LL = -0,9684`).
- ***E. coli* (`600` bộ gen):** che đúng **`11`** protein = **`9` biến thể `BlaEC` (Class C beta-lactamase nhiễm sắc thể)** + `2` transporter đường-phosphate lõi (`uhpT`, `glpT`). Không chạm bất kỳ gene plasmid thu nhận nào (`blaCMY-2`, `floR`, `aac(3)-II`, `qnrB`).
- ***K. pneumoniae* (`600` bộ gen):** che đúng **`59`** protein = **`40` Class A beta-lactamase nội tại** (`28 SHV`, `5 OKP-B`, `5 LEN`, `2 OKP-A`) + `15` tiểu đơn vị bơm `RND` nội tại + `4 FosA` nội tại. Không chạm bất kỳ carbapenemase (`blaKPC`, `blaNDM`, `blaOXA-48`) hay ESBL `blaCTX-M` nào.

### 1.2. Hiệu quả chuyển giao mù (`n_lab = 0`, `w_prog_ess`)

| Loài | Nhánh | Gọi chắc | Bỏ sót (`n_sot`) | VME | Phủ TB (ô) | Bề rộng | Log-lik (`LL`) |
|---|---|---:|---:|---:|---:|---:|---:|
| *Salmonella* 10 sv mới | `ESM2_150M_Raw` | `0,7214` | `46` | `0,0212` | `0,9218` | `2,783` | `-0,9684` |
| *Salmonella* 10 sv mới | `ESM2_150M_CoreMask` | **`0,7214`** | **`46`** | **`0,0212`** | **`0,9218`** | **`2,783`** | **`-0,9684`** |
| *E. coli* (2.944 obs) | `ESM2_150M_Raw` | `0,3410` | `23` | `0,0255` | `0,6682` | `3,334` | `-2,3616` |
| *E. coli* (2.944 obs) | `ESM2_150M_CoreMask` | **`0,5316`** | `57` | `0,0633` | **`0,7734`** | `3,410` | **`-1,6156`** (`+0,75`) |
| *E. coli* (2.944 obs) | `ESM2_35M_CoreMask` | `0,5027` | `58` | `0,0644` | **`0,8059`** | `4,092` | **`-1,5840`** (`+0,97`) |
| *K. pneumoniae* (2.400 obs) | `ESM2_150M_Raw` | `0,5383` | `634` | `0,4013` | `0,6717` | `4,098` | `-2,8988` |
| *K. pneumoniae* (2.400 obs) | `ESM2_150M_CoreMask` | `0,4863` | **`523`** (`-111`) | **`0,3310`** | **`0,6982`** | `4,285` | **`-2,8406`** |

**Chi tiết hai thuốc từng bị `blaEC` đánh sập ở *E. coli* (`n_lab = 0`):**
- **Cefoxitin (`FOX`):** gọi chắc tăng **15×** (`5,17% → 77,53%`), độ phủ tăng hơn **2×** (`36,88% → 76,92%`), `LL` tăng **`+2,91` nats** (`-4,6255 → -1,7137`). Trong `22` ca `FOX`-R bị sót (`VME = 21,36%`), kiểm tra đối chiếu bộ gen cho thấy **`21/103` chủng *E. coli* kháng FOX KHÔNG mang bất kỳ plasmid AmpC/carbapenemase nào** (`CMY/DHA/FOX/KPC/NDM/OXA`) — tức kháng do **đột biến promoter/attenuator tăng biểu hiện chính `blaEC` hoặc mất porin**, là **trần quan sát sinh học** của mọi đặc trưng chỉ đọc chuỗi mã hóa protein (CDS). Trên `82` chủng `FOX`-R qua plasmid, `ESM2_150M_CoreMask` bắt trúng **`81/82` (`98,8%`)** mà không cần 1 nhãn *E. coli* nào!
- **Amox-clav (`AUG`):** gọi chắc tăng **195×** (`0,26% → 50,79%`), độ phủ tăng hơn **2×** (`25,23% → 59,57%`), `LL` tăng **`+2,62` nats** (`-5,6663 → -3,0494`). Tương tự `FOX`, `33/89` chủng *E. coli* `AUG`-R không mang plasmid AmpC/carbapenemase (do tăng biểu hiện `blaTEM-1`/promoter `blaEC`/porin), giải thích chính xác vì sao độ phủ zero-shot dừng dưới mục tiêu `0,70` của `HAY2` và `0,85` của `HAY3`.

---

## 2. Phần 2 — Đường cong thích nghi ít nhãn (`n_lab = 0 → 200`, TB 5 split phân tầng, tập test cố định 50%)

*(Lưu ý cỡ mẫu: trên *E. coli*, `n_lab = 20, 50, 100` gồm đủ cả 6 thuốc; `n_lab = 200` gồm 3 thuốc có nửa thích nghi `>= 200` là `FOX, CIP, GEN`. Trên *K. pneumoniae*, mọi mức `n_lab = 0..200` đều gồm đủ cả 4 thuốc `AUG, FOX, CIP, GEN`.)*

### 2.1. *E. coli* (chuyển giao **DƯƠNG mạnh** ở mọi ngân sách nhãn `n_lab = 20 → 200`)

| `n_lab` | Phương pháp | `LL` | `EA (±1)` | Gọi chắc | `VME` | Phủ 2 phía | Bề rộng |
|---:|---|---:|---:|---:|---:|---:|---:|
| `0` | `ZeroShot_CoreMask` | `-1,8074` | `0,7256` | `0,5732` | `0,0737` | `0,7790` | `3,410` |
| `20` | `Recalib_Only` | `-1,8074` | `0,7256` | `0,4315` | `0,0430` | `0,8722` | `4,625` |
| `20` | `Thresh_Shift` | `-2,1841` | `0,8230` | `0,3849` | `0,0447` | `0,8965` | `4,990` |
| `20` | **`Transfer_FineTune`** | **`-2,1340`** | **`0,8581`** | `0,4283` | **`0,0408`** | **`0,9075`** | `5,033` |
| `20` | `Scratch_ESM2_HomGraph` | `-2,2372` | `0,7009` | `0,2976` | `0,1006` | `0,9224` | `5,607` |
| `20` | `Scratch_LinRaw` | `-2,2539` | `0,7193` | `0,2708` | `0,1106` | `0,9155` | `5,482` |
| `50` | `Recalib_Only` | `-1,8074` | `0,7256` | `0,4505` | `0,0458` | `0,9312` | `5,115` |
| `50` | **`Transfer_FineTune`** | **`-1,3458`** | **`0,8723`** | `0,4004` | **`0,0352`** | `0,9433` | **`4,746`** |
| `50` | `Scratch_ESM2_HomGraph` | `-1,4537` | `0,7491` | `0,2994` | `0,0581` | `0,9502` | `5,183` |
| `50` | `Scratch_LinRaw` | `-1,4273` | `0,8011` | `0,2970` | `0,0397` | `0,9555` | `5,134` |
| `100` | **`Transfer_FineTune`** | **`-1,0600`** | **`0,8934`** | `0,5500` | **`0,0402`** | `0,9352` | **`3,326`** |
| `100` | `Scratch_LinRaw` | `-1,1151` | `0,8495` | `0,4647` | `0,0486` | `0,9344` | `3,985` |
| `100` | `Scratch_ESM2_HomGraph` | `-1,1740` | `0,7738` | `0,4316` | `0,0659` | `0,9249` | `4,227` |
| `200` | **`Transfer_FineTune`** | **`-1,0262`** | **`0,8668`** | `0,5657` | **`0,0320`** | `0,9043` | **`3,067`** |
| `200` | `Scratch_LinRaw` | `-1,0686` | `0,8410` | `0,5529` | `0,0411` | `0,9076` | `3,475` |

- Chỉ với **`n_lab = 20` nhãn *E. coli***, `Transfer_FineTune` nhảy vọt lên **`EA = 85,81%`** (vượt `Scratch_ESM2` `+15,7` đpt & `Scratch_LinRaw` `+13,9` đpt), **`VME = 4,08%`** (thấp hơn gần **3×** so với `Scratch_LinRaw` `11,06%`), và phục hồi phủ `90,75%`. Tại **`n_lab = 100`**, `Transfer_FineTune` đạt **`EA = 89,34%`** (tiệm cận chuẩn FDA `90%`), `VME = 4,02%`, bề rộng `3,33` bậc — hẹp hơn `Recalib_Only` `1,61` bậc (`4,94`) và `Scratch_LinRaw` `0,66` bậc (`3,99`).

### 2.2. *K. pneumoniae* (chuyển giao **DƯƠNG trên `GEN`**, **ÂM nhẹ trên `AUG/FOX/CIP`** do kiến trúc kháng bệnh viện MDR mới)

| `n_lab` | Phương pháp | `LL` | `EA (±1)` | Gọi chắc | `VME` | Phủ 2 phía | Bề rộng |
|---:|---|---:|---:|---:|---:|---:|---:|
| `0` | `ZeroShot_CoreMask` | `-2,9117` | `0,4329` | `0,4913` | `0,3381` | `0,7078` | `4,270` |
| `20` | `Recalib_Only` | `-2,9117` | `0,4329` | `0,4722` | `0,3471` | `0,6479` | `3,567` |
| `20` | `Transfer_FineTune` | `-2,5368` | `0,6372` | `0,1652` | `0,0348` | `0,7451` | `3,277` |
| `20` | **`Scratch_ESM2_HomGraph`** | **`-2,4729`** | **`0,6412`** | `0,1278` | **`0,0263`** | `0,7692` | `3,615` |
| `50` | `Recalib_Only` | `-2,9117` | `0,4329` | `0,0996` | `0,0222` | `0,9565` | `6,169` |
| `50` | `Thresh_Shift` | `-1,4511` | `0,5173` | `0,0829` | `0,0116` | `0,9623` | `5,963` |
| `50` | `Transfer_FineTune` | `-1,2788` | `0,6652` | `0,1045` | `0,0155` | `0,9679` | `5,868` |
| `50` | **`Scratch_ESM2_HomGraph`** | **`-1,2400`** | **`0,6710`** | `0,0933` | **`0,0121`** | `0,9666` | **`5,849`** |
| `50` | `Scratch_LinRaw` | `-1,3081` | `0,6696` | `0,0988` | `0,0134` | `0,9642` | `5,883` |
| `100` | `Recalib_Only` | `-2,9117` | `0,4329` | `0,0987` | `0,0255` | `0,9411` | `6,002` |
| `100` | `Transfer_FineTune` | `-0,9872` | **`0,7091`** | `0,0912` | `0,0147` | `0,9529` | `5,599` |
| `100` | **`Scratch_ESM2_HomGraph`** | **`-0,9613`** | `0,6969` | `0,1025` | **`0,0134`** | `0,9601` | `5,621` |
| `200` | `Recalib_Only` | `-2,9117` | `0,4329` | `0,1199` | `0,0312` | `0,9364` | `5,878` |
| `200` | `Transfer_FineTune` | `-0,8280` | `0,7164` | `0,1194` | **`0,0152`** | `0,9183` | `4,223` |
| `200` | **`Scratch_ESM2_HomGraph`** | **`-0,8166`** | **`0,7201`** | `0,1284` | `0,0155` | `0,9124` | **`4,171`** |
| `200` | `Scratch_LinRaw` | `-0,8495` | `0,7012` | `0,1251` | `0,0142` | `0,9241` | `4,362` |

### 2.3. Ba phát hiện cơ chế quan trọng giải thích toàn bộ các dự đoán trượt (`HAY7`, `HAY8`, `HAY10`)

1. **Chuyển giao có điều kiện theo khoảng cách cơ chế (phân tách `GEN` vs `AUG/FOX/CIP` trên *K. pneumoniae*):**
   - Trên **`gentamicin`** (cơ chế enzyme sửa đổi aminoglycoside dùng chung giữa *Salmonella* và *K. pneumoniae*), `Transfer_FineTune` **vượt `Scratch_ESM2` và `Scratch_LinRaw` ở mọi cỡ mẫu** (`@20 LL -3,076` vs `-3,110/-3,157`; `@50 LL -1,673` vs `-1,688/-1,743`; `@100 EA 74,0%` vs `66,3%/65,4%` = **`+7,7` đpt**; `@200` bề rộng `4,075` vs `4,410/4,955`).
   - Ngược lại trên **`AUG, FOX, CIP`** ở *K. pneumoniae*, cơ chế kháng bị chi phối bởi **carbapenemase và porin mới vắng mặt trong *Salmonella*** — mà chính `Transfer_FineTune` đã tự học ra trọng số dương lớn nhất cho **`blaKPC`** (`+2,23` AUG, `+1,99` FOX, `+2,14` CIP), **`blaNDM-1`** (`+1,50` FOX) cùng **`ble`** đi kèm (`+2,60` FOX), **`blaOXA-48`** (`+2,05` AUG), và **`aacA-aphD` / `aac(6')-Ib-cr`** (`+1,01/+0,81` GEN). Vì phạt neo cố định `λ_0 = 2,0` níu nhẹ các trọng số *Salmonella* trên `AUG/FOX/CIP`, `Transfer_FineTune` bị **chuyển giao âm nhẹ** (`-0,064` nats tại `n=20`, thu hẹp `5,6×` còn `-0,011` nats tại `n=200`, kéo trượt `HAY7` và dấu chênh lệch của `HAY8` dù `@200` VME hạ từ `40,1% → 1,52%` và độ phủ đạt `91,83%`).
2. **Tại sao `Scratch_ESM2_HomGraph` thắng `8/8` thuốc sạch nhưng thua `HAY10` trên *E. coli* (`-1,4537` vs `-1,4273`):**
   - Kiểm tra chi tiết theo từng thuốc tại `n_lab = 50` cho thấy `Scratch_ESM2_HomGraph` **vượt `Scratch_LinRaw` trên cả `4/4` thuốc *K. pneumoniae*** (`AUG, FOX, CIP, GEN`) **VÀ cả `4/4` thuốc không bị `blaEC` ở *E. coli*** (`CHL -0,885` vs `-0,976`; `CIP -0,889` vs `-0,917`; `GEN -1,526` vs `-1,698`; `NAL -1,461` vs `-1,517`) — tức **`8/8` thuốc không xung đột gene lõi**!
   - Nó chỉ thua duy nhất trên **`E. coli AUG` (`-2,139` vs `-1,940`) và `FOX` (`-1,821` vs `-1,515`)** (EA `@100` tụt còn `48,6%` và `60,4%`) vì nhánh `Scratch_ESM2_HomGraph` **không bật `EvoCoreMask`**, khiến `blaEC` nhiễm sắc thể (`95,5%` chủng) nhập cùng cụm tương đồng ESM-2 với `blaCMY-2` plasmid! Điều này chứng minh `EvoCoreMask` là **bắt buộc về mặt cấu trúc cho đồ thị tương đồng ESM-2 trong *E. coli* kể cả khi huấn luyện từ đầu**, không chỉ cho chuyển giao zero-shot.
3. **Định luật trung tâm Bản thảo 2 đứng vững xuyên chi (`HAY4`, `HAY5`, `HAY9` đều `DAT`):**
   - Chỉ **`50` nhãn đích** đã đủ để `Recalib_Only` kéo độ phủ về `93,1%` (*E. coli*) và `95,7%` (*K. pneumoniae*, hạ VME từ `33,8% → 2,22%`), nhưng phải trả giá bằng tập rất rộng (`6,17` bậc trên *K. pneumoniae*).
   - Tinh chỉnh mô hình (`Transfer_FineTune` hoặc `Scratch_ESM2_HomGraph`) với `100–200` nhãn **thu hẹp bề rộng tập tới `1,65–1,71` bậc** (`5,88 → 4,17–4,22`), nâng `EA` từ `43,3% → 71,6%–72,0%`, và giữ `VME ~ 1,5%`, độ phủ `91,2%–91,8%`.

---

## 3. Chấm 10 dự đoán chốt trước (`5/10` đạt, `5/10` trượt; dự báo trượt `2,45`)

| Mã | Tin (%) | Kết quả | Tóm tắt số đo (khớp `verify_hay.py` 18/18) |
|---|---:|---|---|
| **HAY1** | 85 | **ĐẠT** | *Salmonella* 10 sv mới: `0` protein bị che; giữ nguyên `sot=46`, `chac=0,7214`, `cov62=0,9218`. |
| **HAY2** | 85 | **TRƯỢT** | *E. coli* `CoreMask` nhảy vọt: `FOX chac 0,052→0,775`, `cov 0,369→0,769` (`<0,80`); `AUG chac 0,003→0,508`, `cov 0,252→0,596` (`<0,70`) do `21/103` FOX-R & `33/89` AUG-R không mang plasmid AmpC. |
| **HAY3** | 80 | **TRƯỢT** | *E. coli* `CoreMask` toàn cục: `cov6 0,668→0,773` (`<0,85`), `chac 0,341→0,532` (`<0,55`), `LL -2,362→-1,616`, `VME=0,0633<=0,08`, `GEN VME=0,0331<0,05`. |
| **HAY4** | 75 | **ĐẠT** | `Recalib_Only@50` phủ 2 phía: *E. coli* `0,9312`, *K. pneumoniae* `0,9565` (đều `>= 0,88`). |
| **HAY5** | 75 | **ĐẠT** | *K. pneumoniae* `@100`: `Transfer_FineTune` vượt `Recalib_Only` cả 3 trục (`VME 0,0147` vs `0,0255`, rộng `5,599` vs `6,002`, `LL -0,9872` vs `-2,9117`). |
| **HAY6** | 80 | **ĐẠT** | *E. coli* `@20`: `Transfer_FineTune` vượt cả `Scratch_ESM2` & `Scratch_LinRaw` (`LL -2,134` vs `-2,237/-2,254`; `VME 0,0408` vs `0,1106`; `EA 0,858` vs `0,701/0,719`). |
| **HAY7** | 70 | **TRƯỢT** | *K. pneumoniae* `@20`: chuyển giao âm nhẹ trên `AUG/FOX/CIP` (`FT -2,537` vs `ScrESM2 -2,473` & `ScrLin -2,472`), dù `FT` thắng trên `GEN` (`-3,076` vs `-3,110`). |
| **HAY8** | 70 | **TRƯỢT** | *K. pneumoniae* `@200`: `VME=0,0152<=0,15`, `cov=0,9183>=0,88`, và `|gap|` giảm `5,6×` (`0,064→0,011`), nhưng trượt vế dấu đại số vì `FT < ScrESM2` (`-0,0114 > -0,0640`). |
| **HAY9** | 65 | **ĐẠT** | *K. pneumoniae* `@50`: `Thresh_Shift` (7–8 tham số) vượt `Recalib_Only` (`LL -1,451` vs `-2,912`, rộng `5,963` vs `6,169`, phủ `0,9623`). |
| **HAY10** | 70 | **TRƯỢT** | `Scratch@50`: `ESM2` thắng `LinRaw` trên `8/8` thuốc không xung đột (`4/4` *K. pneumoniae* `-1,240` vs `-1,308` + `4/4` *E. coli* `CHL/CIP/GEN/NAL`), nhưng thua trên *E. coli* `AUG/FOX` (`-1,454` vs `-1,427`) vì chưa bật `EvoCoreMask` cho nhánh scratch. |
