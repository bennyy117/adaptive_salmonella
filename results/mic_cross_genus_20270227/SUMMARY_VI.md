# Đợt HAX: Kiểm định ngoài mù Xuyên chi vi khuẩn & Xuyên phòng thí nghiệm (*Salmonella* → *Escherichia coli* & *Klebsiella pneumoniae*, 0% huấn luyện lại)

Chạy ngày 29/12/2026 trên bộ dữ liệu độc lập tải trực tiếp từ BV-BRC API (`Laboratory Method`, `mg/L`, đã loại hoàn toàn `184` bản ghi `Disk diffusion`, cặp mâu thuẫn và trùng BioSample) và `183` trình tự protein RefSeq hoàn toàn mới tải từ NCBI E-utilities:
- **Huấn luyện duy nhất:** `8` serovar *Salmonella* (`1.677` bộ gen) — **`0%` huấn luyện lại hay hiệu chuẩn lại** trên loài mới.
- **Kiểm định mù *Escherichia coli* (taxon `562`):** `600` bộ gen, **`2.944` quan sát MIC pha loãng** (`1.668` đo chính xác, `6` thuốc `>= 20` exact, `901` R; **`68,1%` ngoài Mỹ**: Canada, Anh, Đức, Đan Mạch, Zimbabwe; trộn chuẩn CLSI + EUCAST).
- **Kiểm định mù *Klebsiella pneumoniae* (taxon `573`):** `600` bộ gen, **`2.400` quan sát MIC pha loãng** (`935` đo chính xác, `4` thuốc `>= 20` exact, `1.580` R tỷ lệ kháng MDR `44%–88%`; **`97,3%` ngoài Mỹ**: Việt Nam `1.092`, Anh `752`, Thái Lan `296`, Ý `104`, Hy Lạp `84`; đa phương pháp MIC / Agar dilution / Broth dilution / VITEK 2; chủ yếu EUCAST).
- **Chốt trước:** [PREREGISTRATION_HAX.md](PREREGISTRATION_HAX.md).
- **Mã nguồn:** `code/gr1_mic/{hax_kha_thi,hax_lay_du_lieu,hax_chay,hax_cham}.py`.
- **Kiểm chứng độc lập:** `verify_hax.py` → `verify_hax.txt`: **`49/49` phép kiểm khớp (`0` lệch, `TAT CA KHOP`)**.
- **Chấm dự đoán chốt trước:** **`7/10` đạt, `3/10` trượt (dự báo trượt đúng `3,00` — sai số hiệu chuẩn `0,00`!)**.

---

## Năm phát hiện sinh học & thống kê cốt lõi của đợt HAX

1. **Chuyển giao Zero-Shot Xuyên chi trên 183 protein RefSeq hoàn toàn mới (`1.281` cặp, `64` cặp nhân quả chưa từng tồn tại ở bất kỳ bộ gen nào trong 18 serovar *Salmonella*):**
   - **`ESM2_35M_ResCrossAttn` đạt `0,9016` AUROC** (`mean_drug = 0,8593`) khi chỉ huấn luyện trên *Salmonella* không dùng danh mục thuốc!
   - **Tỷ lệ ESM-2 bật rõ khi nhảy chi (`35M → 150M`):** `ESM2_35M_Mean` đạt `0,7537` vs `Shuf35M = 0,7217` (chênh `+0,032`, làm trượt vế 3 của `HAX1`), nhưng **`ESM2_150M_Mean` đạt `0,7815` vs `Shuf150M = 0,6348` (chênh `+0,1467` AUROC trên chuỗi xáo AA!)**.

2. **Định luật chuyển giao xuyên chi — Cơ chế plasmid/bảo tồn chuyển giao mạnh (`90,5%–100%` độ phủ, `1,1%–11,4%` VME) ngay cả sang *E. coli* và *K. pneumoniae* không huấn luyện lại (`HAX2`, `HAX3`, `HAX8` ĐẠT):**
   - Trên toàn bộ ***E. coli*** (`w_prog_ess`, `901` R): `ESM2_150M_t85` cắt bỏ sót **`91,5%`** so với rời rạc `Lin179_Raw` (**`23` vs `272`**, giảm `249` ca!), vượt xa `ShufESM2_150M` (`116`), `HAT_A` (`63`) và `Kmer3_HomGraph` (`35`).
   - Trên từng thuốc không bị đảo điều hoà biểu hiện ở ***E. coli*** (`0%` dữ liệu *E. coli* lúc huấn luyện!):
     - **Gentamicin (`181` R):** `ESM2_150M_t85` nối đồng dạng mới `WP_000557452.1` (`aac(3)-II`, 40 chủng) với `aac(3)-IId` *Salmonella* ở **`cos = 0,9915`** → cắt bỏ sót từ `39 → 6` (`VME = 3,31%`, khớp quy tắc thủ công `6`), gọi chắc `70,0%`, **độ phủ `93,9%`**!
     - **Chloramphenicol (`118` R):** cắt bỏ sót từ `61` (`Lin179`) và `19` (`Kmer3`) xuống **`10`** (`VME = 8,47%`), gọi chắc `66,6%`, **độ phủ `90,5%`**!
     - **Sulfisoxazole (`190` R):** bỏ sót **`2/190`** (`VME = 1,05%`), **độ phủ `100,0%`**!
     - **Nalidixic acid (`69` R):** cắt bỏ sót từ `61 → 3` (`VME = 4,35%`, nối `gyrA` *E. coli* `WP_001281243.1` với `gyrA` *Salmonella* ở **`cos = 0,9942`**), gọi chắc `61,3%`, độ phủ `81,2%`.
   - Trên ***K. pneumoniae*** (`97,3%` ngoài Mỹ — Việt Nam/Anh/Thái Lan, `1.580` R):
     - **Gentamicin (`264` R):** `ESM2_150M_t85` cứu `WP_000557452.1` (91 chủng *K. pneumoniae*) → cắt bỏ sót từ `114` (`HAT_A`) và `54` (`Lin179`) xuống **`30`** (`VME = 11,36%`), gọi chắc `56,2%`, **độ phủ hai phía giữ đúng mức danh nghĩa `90,7%`**!
     - **Ciprofloxacin (`528` R):** cứu `qnrB` mới (`WP_014386481.1`, `WP_001749994.1`, `cos = 0,9972–0,9976`, 151 chủng *K. pneumoniae*) → cắt bỏ sót từ `300` (`Lin179`) và `233` (`Kmer3`) xuống **`182`**.

3. **Chứng minh thực nghiệm biên giới sinh học đã dự báo trước — Đảo ngược điều hoà biểu hiện `blaEC` ở *E. coli* (`HAX4` ĐẠT tuyệt đối) và cơ chế bệnh viện đặc thù ở *K. pneumoniae*:**
   - **Biên điều hoà biểu hiện (`blaEC`):** Hai protein `blaEC` nhiễm sắc thể *E. coli* (`WP_001443153.1`, `WP_063860228.1`, có mặt >400/600 chủng) đồng đẳng cấu trúc rất cao với `blaCMY-2` plasmid của *Salmonella* (**`cos = 0,9393` và `0,9583`**). Vì `blaEC` biểu hiện thấp ở chủng *E. coli* nhạy, mô hình trình tự không phân biệt được bản sao im lặng vs bản sao hoạt động → gọi chắc nhạy trên **cefoxitin *E. coli*** tụt mạnh từ `81,7%` (`Lin179_Raw`) xuống **`5,2%`** (`-76,5` điểm, vượt xa vạch chốt trước `-25` điểm!), kéo độ phủ hai beta-lactam (`amox-clav 25,2%`, `cefoxitin 36,9%`) làm tụt độ phủ trung bình 6 thuốc *E. coli* xuống `66,8%` (ngang `67,2%` của *K. pneumoniae*, giải thích đúng lý do `HAX5` trượt biên `0,0035`!).
   - **Biên cơ chế mới đặc thù loài (*K. pneumoniae*):** `cefoxitin` (`393` R) và `amox-clav` (`363` R) vỡ độ phủ (`37,4%` và `59,4%`) và bỏ sót nặng ở **mọi** mô hình kể cả quy tắc danh mục thủ công (`310` và `285` bỏ sót!) do mất porin `OmpK35/36`, carbapenemase và nếp gấp mới `catB` (`WP_000186237.1`, `196` chủng *K. pneumoniae*, `cos_max = 0,537` với *Salmonella*).

4. **Độ bền Xuyên quốc gia & Xuyên chuẩn phòng thí nghiệm (USA vs Non-USA, CLSI vs EUCAST, `HAX9` ĐẠT):**
   - Trong *E. coli* (`ESM2_150M_t85`, `w_prog_ess`): **USA `VME = 1,46%`** (`5/343`) vs **Non-USA (`2.006` obs: Canada/Anh/Đức/Đan Mạch/Zimbabwe) `VME = 3,23%`** (`18/558`, chênh chỉ `1,77` điểm phần trăm); **CLSI `VME = 2,18%`** vs **EUCAST `VME = 1,75%`** (độ phủ EUCAST `66,5%` cao hơn CLSI `58,5%`). Chứng minh **rào cản thật sự là sinh học đặc thù chi vi khuẩn (điều hoà `blaEC`, porin/carbapenemase), chứ không phải quốc gia hay chuẩn phòng thí nghiệm**.

5. **Bài học lý thuyết về Conformal có trọng số khi dịch chuyển vượt ngoài miền (`HAX6`, `HAX10` ĐẠT):**
   - Trên cả 10 ô phủ xuyên chi, `w_prog_ess` nâng độ phủ trung bình từ `55,12%` (`w_unweighted`) lên **`66,96%`** (`+11,8` điểm) với `Kish >= 0,15`.
   - Ngược lại, `w_raw` (`w30`, không sàn ESS) trên *K. pneumoniae* tự động nhận diện dữ liệu hoàn toàn ngoài miền và **từ chối gọi tới `97,7%` chủng** (`chac = 2,29%`, bề rộng `7,24` mức = phủ trọn lưới, độ phủ `97,18%`!). Điều này phác hoạ ranh giới thiết kế rõ ràng: **trong cùng loài (dịch chuyển serovar), `w_prog_ess` vượt trội; khi nhảy sang chi khác có cơ chế hoàn toàn mới, tín hiệu sụp Kish của `w_raw` chính là còi báo động OOD hợp lý buộc mô hình từ chối dự đoán thay vì đoán liều**.
   - Ghép tầng quyết định (`+ quy tắc alB`) tiếp tục giảm bỏ sót trên cả hai chi (*E. coli* `23 → 15`, *K. pneumoniae* `634 → 530`, đều tốt hơn `HAT_A` `63` và `710`).

---

## Bảng chấm 10 dự đoán chốt trước đợt HAX (`7` đạt, `3` trượt; dự báo trượt `3,00`)

| Mã | Tin | Kết quả | Chi tiết đo được |
|---|---:|---|---|
| HAX1 | 75 | **trượt** | `ZS183`: `ResCA = 0,9016`, `Mean35M = 0,7537` vs `Shuf35M = 0,7217` (`+0,032 < +0,10`; trong khi `Mean150M = 0,7815` vs `Shuf150M = 0,6348`, `+0,147`) |
| HAX2 | 75 | **đạt** | *E. coli* bỏ sót: `150M = 23` vs `Lin179 = 272` (`-249`) & `Shuf150M = 116` |
| HAX3 | 70 | **đạt** | *E. coli* GEN: `150M` bỏ sót `6` (`VME = 0,0331 < 0,15`) vs `Lin179 = 39` (`-84,6%`), độ phủ `93,9%` |
| HAX4 | 70 | **đạt** | *E. coli* FOX (hiệu ứng `blaEC`): gọi chắc `150M = 0,0517` (`< 0,35`) vs `Lin179 = 0,8171` (`-0,7654`) |
| HAX5 | 70 | **trượt** | Phủ TB (`w_prog_ess`): *E. coli* (6 ô) `0,6682` (bị `blaEC` kéo FOX/AUG còn `25–37%`) vs *K. pneumo* (4 ô) `0,6717` (`< 0,90`) |
| HAX6 | 65 | **đạt** | 10 ô phủ xuyên chi: `w_prog_ess = 0,6696` > `w_unweighted = 0,5512`; `Kish12_med = 0,1500` |
| HAX7 | 65 | **trượt** | Tổng bỏ sót 2 chi: `150M = 657` (ec `23`, kp `634`) vs `Kmer3 = 626` (ec `35`, kp `591`); `ESM2_35M = 583` thấp nhất |
| HAX8 | 70 | **đạt** | *K. pneumo*: `150M` bỏ sót `634` < `Lin179 = 699`; GEN `VME = 0,1136` (`30/264`, độ phủ `90,7%`) |
| HAX9 | 70 | **đạt** | *E. coli* VME: Non-US `0,0323` vs US `0,0146` (`|diff| = 0,0177 <= 0,10`); EUCAST `0,0175` vs CLSI `0,0218` |
| HAX10 | 70 | **đạt** | `+ quy tắc`: *E. coli* `15` (vs `150M = 23`, `A = 63`); *K. pneumo* `530` (vs `150M = 634`, `A = 710`) |
