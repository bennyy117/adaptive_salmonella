# Đợt HAT: mở rộng đặc trưng sang mức allele và đưa danh mục vào trong mô hình cho MIC thứ tự có kiểm duyệt

Chạy ngày 27/12/2026 trên macOS (`/usr/local/bin/python3.13`), chốt trước tại [PREREGISTRATION_HAT.md](PREREGISTRATION_HAT.md) trước mọi lần khớp mô hình. Mã chạy: `code/gr1_mic/hat_chay.py`, chấm điểm: `code/gr1_mic/hat_cham.py` → `cham_hat.txt`, kiểm chứng độc lập: `verify_hat.py` → `verify_hat.txt` (**95/95 phép kiểm khớp, 0 lệch, `TAT CA KHOP`**).

## Cổng nhất quán (G0)

- Nhánh **A** (30 họ gene `P1a`) đối chiếu với `results/mic_ghep_ngoai_20270222/hal_theo_bo_gen.csv` trên toàn bộ **20.684** quan sát (10 serovar mới + 3 serovar đối chứng): `khac muc_tren = 0`, `chac = 0`, `ghep = 0`, `phu = 0` → **QUA TUYỆT ĐỐI**.

## Một dòng tóm tắt

Mở rộng sang **67 đặc trưng mức allele thô (`B`)** bắt được phần lớn lỗ hổng `grdA` ở gentamicin (`23 → 4` ca bỏ sót trên 10 serovar mới; tổng `70 → 43`), **nhưng trả giá nặng bằng sụp cỡ mẫu hiệu dụng Kish (`0,162 → 0,075`), nới tập rộng (`2,83 → 4,04` mức) và mất 22,2 điểm phần trăm lời gọi chắc (`0,683 → 0,460`)**; biến thể chẩn đoán **`B_w30`** (giữ trọng số mật độ trên 30 họ) tách bạch rõ hai cơ chế: chỉ khoảng nửa lợi ích (`70 → 57`, chủ yếu `15/17` ca `grdA`) là phân biệt thật, còn nửa kia (`57 → 43`, và toàn bộ lợi ích trên LOSO nội bộ `19 → 16`) đến từ sự quá dè dặt của trọng số tỉ số mật độ ở chiều cao. Ngược lại, đưa **7 cột chỉ báo danh mục theo thuốc vào mô hình (`C`, 37 đặc trưng)** cắt bỏ sót xuống **43/2.172** (bắt trọn `18/18` ca gentamicin mang `grdA`/`armA` và `6/6` ca chloramphenicol mang `catA`/`cmlA`, kể cả allele có 0 mẫu huấn luyện), đồng thời làm tập **hẹp hơn** (`2,73` so với `2,83` mức) và **tăng** lời gọi chắc (`0,711` so với `0,683` ngoài cohort; `0,804` so với `0,779` trên LOSO). Tuy nhiên, `C` một mình vẫn chưa vượt được phép ghép tầng quyết định **`A + quy tắc` (`43` so với `41` ngoài cohort; `17` so với `15` trên LOSO)**.

## 1. Mười serovar mới (`14.683` quan sát, `2.172` ca kháng, `62` ô độ phủ ≥ 20 đọc chính xác)

| nhánh | gọi chắc | số ca chắc | bỏ sót / 2.172 | VME | độ phủ (62 ô) | bề rộng (mức) | ngoài Typhimurium (664 R) |
|---|---:|---:|---:|---:|---:|---:|---:|
| quy tắc allele | 0,8456 | 12.416 | 49 | 0,0226 | — | — | — |
| **A** (30 họ `P1a`) | 0,6826 | 10.022 | 70 | 0,0322 | 0,9344 | 2,8344 | 48 |
| **A + quy tắc** | 0,6804 | 9.990 | **41** | **0,0189** | — | — | **20** |
| **B** (67 cột allele) | **0,4603** | 6.758 | 43 | 0,0198 | 0,9508 | **4,0432** | 20 |
| **B + quy tắc** | 0,4591 | 6.741 | 32 | 0,0147 | — | — | 12 |
| **B_w30** (mô hình 67, trọng số 30) | 0,6510 | 9.559 | 57 | 0,0262 | 0,9166 | 2,8735 | 34 |
| **B_w30 + quy tắc** | 0,6497 | 9.539 | 42 | 0,0193 | — | — | 21 |
| **C** (30 họ + 7 cột danh mục) | **0,7108** | 10.436 | 43 | 0,0198 | 0,9306 | **2,7302** | 22 |
| **C + quy tắc** | 0,7107 | 10.435 | 42 | 0,0193 | — | — | 21 |

Trung vị cỡ mẫu hiệu dụng Kish chuẩn hoá (`ESS / n_hc`, 70 lô = 10 serovar × 7 thuốc): **A = `0,1617`**, **B = `0,0747`** (giảm hơn một nửa), **B_w30 = `0,1617`**, **C = `0,1106`**.

### Phân rã cơ chế giữa phân biệt và quá dè dặt

1. **18 ca gentamicin mang allele mà `A` bỏ sót (`17` ca `grdA`, `1` ca `armA`):**
   - `B_w30` bắt được **15/17** ca `grdA` (còn sót 2 ca `grdA` ở Senftenberg và 1 ca `armA` ở Agona vì `armA` có 0 mẫu huấn luyện, cộng 1 ca allele khác → tổng 4 ca mang allele bị sót, tổng gentamicin 10 ca).
   - `B` bắt cả 18/18 (kể cả `armA` vốn không có trong 37 cột allele!), nhưng nhờ làm sụp lời gọi chắc ở Agona từ `0,669` xuống **`0,119`** (và Derby `0,642 → 0,134`, Hadar `0,794 → 0,194`).
   - `C` bắt **trọn 18/18** (kể cả `armA` có 0 mẫu huấn luyện vì gom chung cột danh mục gentamicin) mà còn **tăng** gọi chắc gentamicin từ `0,864` lên **`0,895`**.
2. **Vì sao `HAT6` trượt theo hướng bảo thủ (`B + quy tắc = 32` so với dự đoán `[38, 44]`):**
   - Trong 9 ca thiếu cơ chế mà `B + quy tắc` không bỏ sót so với `A + quy tắc` (`41 → 32`), có tới **8 ca nằm ở Agona và Hadar** (4 sulfisoxazole/Hadar, 2 amox-clav và 2 cefoxitin ở Agona/Hadar) và 1 ca gentamicin/Typhimurium. Ở **`B_w30 + quy tắc`**, cả 9 ca này đều bị bỏ sót lại (`42` ca, nằm gọn trong `[38, 44]`). Đây là bằng chứng trực tiếp rằng `B` mua phần giảm bỏ sót ngoài `grdA` bằng việc nới tập (`4,04` mức) và từ chối gọi chắc trên các serovar khác phân bố allele, khớp hoàn toàn với luận điểm trung tâm của bản thảo.
3. **Vì sao `C` một mình vẫn còn sót 1 ca mang allele (`43` so với `42` của `C + quy tắc`):**
   - Một ca nalidixic acid ở Muenchen (`590.11962`, mang allele danh mục) vẫn nhận cận trên `<= log2(S)` dưới trọng số phạt L2 hữu hạn trong mô hình tuyến tính, còn phép ghép tầng quyết định chặn cứng mọi bộ gen mang allele.

### Bảng theo từng thuốc (10 serovar mới)

| thuốc | n_R | quy tắc | A | B | B_w30 | C | A+qt | B+qt | C+qt | chắc A | chắc B | chắc B_w30 | chắc C |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| amoxicillin/clavulanic acid | 435 | 14 | 7 | 5 | 7 | 7 | 7 | 5 | 7 | 0,4712 | 0,3129 | 0,4735 | 0,4721 |
| cefoxitin | 370 | 10 | 10 | 10 | 10 | 10 | 10 | 8 | 10 | 0,7966 | 0,5695 | 0,7947 | 0,7966 |
| chloramphenicol | 69 | 2 | 8 | 8 | 8 | 2 | 2 | 2 | 2 | 0,8744 | 0,6164 | 0,8644 | 0,8928 |
| ciprofloxacin | 1 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0,3089 | 0,1520 | 0,0906 | 0,4600 |
| gentamicin | 199 | 6 | 23 | 4 | 10 | 6 | 5 | 4 | 6 | 0,8643 | 0,5281 | 0,8946 | 0,8946 |
| nalidixic acid | 10 | 0 | 1 | 1 | 1 | 1 | 0 | 0 | 0 | 0,9849 | 0,7094 | 0,9617 | 0,9830 |
| sulfisoxazole | 1088 | 17 | 21 | 15 | 21 | 17 | 17 | 13 | 17 | 0,4634 | 0,3239 | 0,4634 | 0,4614 |

### Bảng theo từng serovar (10 serovar mới)

| serovar | n | n_R | sót A | chắc A | sót B | chắc B | sót B_w30 | chắc B_w30 | sót C | chắc C |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| Agona | 756 | 107 | 3 | 0,6693 | 0 | 0,1190 | 3 | 0,6481 | 2 | 0,6918 |
| Derby | 958 | 105 | 1 | 0,6420 | 1 | 0,1336 | 1 | 0,5898 | 0 | 0,6701 |
| Hadar | 2207 | 100 | 8 | 0,7943 | 2 | 0,1939 | 9 | 0,7585 | 9 | 0,8487 |
| I 4,[5],12:i:- | 824 | 83 | 1 | 0,7075 | 1 | 0,6845 | 1 | 0,7112 | 0 | 0,7791 |
| IIIa 18:z4,z23:- | 642 | 38 | 0 | 0,8972 | 0 | 0,7913 | 0 | 0,8178 | 0 | 0,8972 |
| Muenchen | 580 | 42 | 3 | 0,8724 | 1 | 0,7276 | 1 | 0,7897 | 1 | 0,8724 |
| Reading | 1042 | 62 | 2 | 0,9271 | 2 | 0,8177 | 2 | 0,8186 | 2 | 0,9271 |
| Schwarzengrund | 981 | 33 | 8 | 0,9602 | 8 | 0,8654 | 8 | 0,8950 | 8 | 0,9613 |
| Senftenberg | 665 | 94 | 22 | 0,7684 | 5 | 0,6602 | 9 | 0,7128 | 0 | 0,6947 |
| Typhimurium | 6028 | 1508 | 22 | 0,5083 | 23 | 0,4111 | 23 | 0,5070 | 21 | 0,5479 |

## 2. Đối chứng ba serovar thuộc cohort (`6.001` quan sát, `502` ca kháng, `19` ô độ phủ)

| nhánh | gọi chắc | bỏ sót / 502 | VME | độ phủ (19 ô) | bề rộng (mức) |
|---|---:|---:|---:|---:|---:|
| quy tắc | 0,9168 | 27 | 0,0538 | — | — |
| A | 0,8274 | 25 | 0,0498 | 0,9445 | 2,3990 |
| A + quy tắc | 0,8272 | 24 | 0,0478 | — | — |
| B | 0,7655 | 25 | 0,0498 | 0,9474 | 2,7232 |
| B + quy tắc | 0,7652 | 23 | 0,0458 | — | — |
| B_w30 | 0,7790 | 25 | 0,0498 | 0,9505 | 2,7220 |
| C / C + quy tắc | **0,8320** | **24** | **0,0478** | 0,9453 | **2,3240** |

## 3. Cohort LOSO nội bộ (`11.563` quan sát, `868` ca kháng, `51` ô độ phủ, chú giải BV-BRC NDARO)

| nhánh | gọi chắc | bỏ sót / 868 | VME | độ phủ (51 ô) | bề rộng (mức) |
|---|---:|---:|---:|---:|---:|
| quy tắc | 0,9172 | 31 | 0,0357 | — | — |
| A | 0,7787 | 19 | 0,0219 | 0,9239 | 3,0007 |
| A + quy tắc | 0,7769 | **15** | **0,0173** | — | — |
| B | **0,6689** | 16 | 0,0184 | 0,9292 | **3,4473** |
| B + quy tắc | 0,6685 | 15 | 0,0173 | — | — |
| B_w30 | 0,7392 | 19 | 0,0219 | 0,9255 | 3,0423 |
| B_w30 + quy tắc | 0,7374 | 16 | 0,0184 | — | — |
| C | **0,8043** | 17 | 0,0196 | 0,9267 | **2,9504** |
| C + quy tắc | 0,8042 | 16 | 0,0184 | — | — |

Trên LOSO nội bộ, khi giữ trọng số cố định trên 30 họ (`B_w30`), thêm 37 cột allele **không giảm một ca bỏ sót nào** (`19` so với `19`) và mất 4,0 điểm lời gọi chắc; còn `B` giảm `19 → 16` thuần bằng nới tập (`3,00 → 3,45` mức) và mất 11,0 điểm lời gọi chắc. Trong khi đó `C` giảm bỏ sót (`19 → 17`), thu hẹp tập (`3,00 → 2,95`) và tăng lời gọi chắc (+2,6 điểm phần trăm).

## 4. Chấm 8 dự đoán chốt trước (7 đạt, 1 trượt; dự báo trượt 2,50)

| Mã | Tin | Kết quả | Chi tiết đo được |
|---|---:|---|---|
| HAT1 | 75 | **đạt** | Gentamicin 10 serovar mới: B bỏ sót **4** so với A **23** (vạch `<= 12`) |
| HAT2 | 70 | **đạt** | Tổng 10 serovar mới: B bỏ sót **43** so với A **70** (vạch `< 70`) |
| HAT3 | 65 | **đạt** | Gọi chắc B **0,4603** < A 0,6826; trung vị Kish B **0,0747** < A 0,1617 |
| HAT4 | 75 | **đạt** | Tổng 10 serovar mới: C bỏ sót **43** so với A 70 (vạch `<= 55`) |
| HAT5 | 65 | **đạt** | C một mình bỏ sót **43** > A + quy tắc **41** |
| HAT6 | 70 | **trượt** | `B+qt = 32 < 43`, `C+qt = 42 <= 43`, nhưng `B+qt = 32` nằm dưới khoảng `[38, 44]` vì `B` sụp lời gọi chắc ở Agona/Hadar (`B_w30+qt = 42`) |
| HAT7 | 70 | **đạt** | Độ phủ hai phía 62 ô: A **0,9344**, B **0,9508**, C **0,9306** (đều `>= 0,90`) |
| HAT8 | 60 | **đạt** | Cohort LOSO: bỏ sót B **16** <= A 19; gọi chắc B **0,6689** <= `0,7787 - 0,01` |

## Kết luận theo quy tắc đọc

1. **HAT1 và HAT2 cùng ĐẠT + HAT3 ĐẠT + đối chứng `B_w30`:** Mở rộng sang đặc trưng mức allele thô đóng được phần lớn lỗ hổng `grdA` (15/17 ca trên `B_w30`, tổng `70 → 57`), nhưng đặt thẳng ma trận 67 chiều vào trọng số tỉ số mật độ phá vỡ hiệu quả gọi chắc (`0,683 → 0,460`, Kish giảm một nửa) vì chiều cao khiến serovar mới tách dễ hơn nữa.
2. **HAT4 và HAT5 cùng ĐẠT:** Đưa 7 cột chỉ báo danh mục theo thuốc vào mô hình (`C`) tránh được cái bẫy chiều cao — tập hẹp hơn (`2,73` mức), gọi chắc cao hơn (`0,711` ngoài cohort; `0,804` trên LOSO) và bắt cả những allele 0 mẫu huấn luyện (`armA`, `catA`). Dù vậy, **mô hình một mình (`C`: 43 ngoài cohort, 17 LOSO) vẫn không an toàn bằng ghép cứng ở tầng quyết định (`A + quy tắc`: 41 ngoài cohort, 15 LOSO)**; cấu hình **`C + quy tắc`** là điểm cân bằng mới đáng ghi nhận (42 bỏ sót và 0,711 gọi chắc ngoài cohort; 16 bỏ sót và 0,804 gọi chắc trên LOSO).
3. **Giới hạn Bản thảo 2 được thu hẹp chính xác:** Biểu diễn ở mức **allele** đã được kiểm nghiệm trực tiếp cho bài toán MIC thứ tự có kiểm duyệt; phần còn chưa thử thu hẹp lại còn **k-mer và trình tự (sequence)**.
