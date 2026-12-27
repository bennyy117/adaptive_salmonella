# Chốt trước đợt HAS: thống nhất nhãn kháng CLSI cho HAD (Hình 5B), quét LOSO và Mondrian HU

Viết ngày 27/12/2026 (lệnh `date` chạy lúc 20:01:20 +0700), TRƯỚC mọi lần khớp mô hình của đợt này. Không sửa tệp này sau khi chạy.

## Vì sao đợt này tồn tại

Đợt HAH phát hiện quy ước nhãn cũ `t >= log2(R)` bỏ sót 237 ca kháng kiểm duyệt phải (`> 256` ở sulfisoxazole với $R=512$: 227 ca; `> 16` ở cefoxitin với $R=32$: 10 ca). Các đợt HAM, HAN, HAO, HAL, HAP, HAQ, HAR đã cập nhật phần lớn Bản thảo 2 sang nhãn đúng theo CLSI (`nhan_khang(..., "kiem_duyet")`), **nhưng hai mảnh lõi của cohort vẫn còn ở nhãn cũ**:

1. **Quét độ mạnh trọng số lớp (`HAD` bỏ hai serovar — bản xác nhận của Hình 5B; và `quet_trong_so` bỏ một serovar — dữ liệu gốc Hình 5B).** Nhãn kháng đi thẳng vào hàm mục tiêu (`trong_so_can_bang(y) ** ts`), nên thêm 227 ca sulfisoxazole và 10 ca cefoxitin sẽ đổi cả mô hình khớp lẫn phép gộp. Bản tóm tắt HAN mục 5 đã ghi rõ mảnh này chưa chấm lại.
2. **Mondrian theo nhãn thật (`HU`).** Phép kiểm khả thi trước khi chạy (không khớp mô hình) chỉ ra một hệ quả cấu trúc: toàn bộ 237 ca kháng mới đều là quan sát **kiểm duyệt phải (`kind == 2`)**, trong khi tập hiệu chuẩn của HU chỉ chứa quan sát đo chính xác (`kind == 0`). Do đó sulfisoxazole có **0 ca kháng đo chính xác** và cefoxitin vẫn có đúng 49 ca như cũ. Đợt này chạy lại đầy đủ `HU` với `kiem_duyet` để kiểm chứng trực tiếp rằng khẳng định âm "Mondrian nhị phân không đổi bỏ sót trên cả sáu thuốc" đứng vững, đồng thời ghi nhận cơ chế thất bại mới ở thuốc có 100% ca kháng bị kiểm duyệt phải.

Ngoài ra, bộ kiểm chứng độc lập của đợt (`verify_has.py`) sẽ kiểm lại độc lập pilot `WL` (`results/mic_crc_dong_xau_nhat_20261214/`, hiện ghi "chưa có verify độc lập") từ dữ liệu thô của HAH; phần đó là kiểm chứng tái lập, không tính dự đoán.

## Phép đếm khả thi (đã chạy lúc 20:00:05 +0700, không khớp mô hình)

- **HAD (bỏ hai serovar):** từ **115 ô** (5 thuốc) lên **143 ô** (6 thuốc: thêm 28 ô sulfisoxazole, cập nhật 28 ô cefoxitin; 4 thuốc kia giữ nguyên nhãn).
- **Quét LOSO (`quet_trong_so`, Hình 5B):** từ **23 ô** (5 thuốc) lên **29 ô** (6 thuốc: thêm 6 ô sulfisoxazole, cập nhật 7 ô cefoxitin).
- **HU (bỏ một serovar, 10 thuốc):** sulfisoxazole 0 → 227 ca kháng tổng nhưng **0 ca kháng đo chính xác**; cefoxitin 132 → 142 ca kháng tổng và **49 ca kháng đo chính xác** không đổi.

## Đo gì

1. `has_chay.py` chạy ba khối với đúng cùng mã nguồn, lưới, hạt giống (`rng(13)` cho HAD, `rng(11)` cho quét LOSO), và bộ lọc như `chay_had.py`, `quet_trong_so.py`, `chay_hu.py`, chỉ thay đúng dòng `y = nhan_khang(t, kind, rm, "kiem_duyet")`.
2. Gộp và chấm theo đúng công thức của `cham_had.py`, `doc_quet_trong_so.py` / `hinh5_bai2.py`, và `cham_hu.py`.

## Cổng nhất quán (G0) — bắt buộc qua trước khi đọc bất kỳ kết quả mới nào

- **G1 (HAD):** Trên 4 thuốc không đổi nhãn (amoxicillin/clavulanic acid, chloramphenicol, gentamicin, nalidixic acid), mọi cột của `has_had_theo_o.csv` phải khớp `results/mic_do_manh_trong_so_20270218/had_theo_o.csv` với sai khác tuyệt đối lớn nhất ≤ 1e-9.
- **G2 (quét LOSO):** Trên 4 thuốc không đổi nhãn, mọi cột của `has_quet_theo_o.csv` phải khớp `results/mic_quet_trong_so_20270217/quet_theo_o.csv` với sai khác ≤ 1e-9.
- **G3 (HU):** Trên 8 thuốc không đổi nhãn, mọi cột của `has_hu_theo_o.csv` phải khớp `results/mic_theo_nhan_20270208/hu_theo_o.csv` với sai khác ≤ 1e-9.

## Tám dự đoán (mỗi cái một độ tin %)

- **HAS1** (tin 80) Trên HAD nhãn đúng (sau chặn nghiệm `vd > 0,50`), tương quan hạng Spearman giữa tỉ số bề rộng và giá mỗi đơn vị qua `{0,5; 1,0; 1,5; 2,0}` giữ ở **1,000** (≥ 0,999).
- **HAS2** (tin 75) Trên HAD nhãn đúng, giá mỗi đơn vị **tăng đơn điệu** qua `0,5 < 1,0 < 1,5 < 2,0` VÀ tỉ số `giá(2,0) / giá(0,5)` đạt **≥ 5,0**.
- **HAS3** (tin 70) Trên HAD nhãn đúng, nửa trọng số (`0,5`) vẫn **rẻ hơn** (`giá(0,5) < giá(1,0)`) VÀ **hẹp hơn** (`ti_so_rong(0,5) < ti_so_rong(1,0)`) trọng số đầy đủ (`1,0`).
- **HAS4** (tin 60) Trên HAD nhãn đúng, nửa trọng số vẫn dừng ở tỉ lệ bỏ sót **cao hơn rõ rệt** trọng số đầy đủ: `bo_sot(0,5) - bo_sot(1,0) > 0,005`. (Dưới nhãn cũ chênh là `+0,0116`; sulfisoxazole pha loãng mẫu số nên chênh có thể co nhẹ về khoảng `0,008–0,010`.)
- **HAS5** (tin 65) Trên HAD nhãn đúng, giá mỗi đơn vị tại trọng số cân bằng (`1,0`) **tăng rõ rệt** so với trị nhãn cũ chính xác `0,1592` (`> 0,165`), vì sulfisoxazole có nền bỏ sót gần 0 nên thêm trọng số làm mất lời gọi mà gần như không giảm thêm bỏ sót.
- **HAS6** (tin 60) Trên quét LOSO nhãn đúng (Hình 5B, sau chặn nghiệm `vd > 0,50`), tương quan hạng Spearman giữa tỉ số bề rộng và giá đạt **≥ 0,80** VÀ `giá(0,5) < giá(1,0)`.
- **HAS7** (tin 85) Trên HU nhãn đúng, Mondrian nhị phân `C` cho tỉ lệ bỏ sót **y hệt nền `A`** (sai khác tuyệt đối lớn nhất ≤ 1e-12) trên **cả 6 thuốc** đủ điều kiện (nay có thêm sulfisoxazole).
- **HAS8** (tin 70) Trên HU nhãn đúng, Mondrian từng mức `B` vẫn có nhóm suy biến (`< 10` điểm hiệu chuẩn) ở **9 trên 10 thuốc**, VÀ ở sulfisoxazole số điểm kháng đo chính xác trong tập hiệu chuẩn bằng **0 ở cả 8 trên 8 fold** (buộc nhánh `C` lui về ngưỡng biên `qA` 100%).

Dự báo số lần trượt: `0,20 + 0,25 + 0,30 + 0,40 + 0,35 + 0,40 + 0,15 + 0,30 = 2,35` trên 8 phép thử thật (độ tin trung bình 70,6%).

## Quy tắc rỗng

- HAD cần **≥ 40 ô** sống sót sau chặn nghiệm `vd > 0,50` và `bo_sot(0,0) > 0,02`; dưới ngưỡng đó HAS1–HAS5 thành `khong_phai_phep_thu`.
- Quét LOSO cần **≥ 15 ô** sống sót sau chặn nghiệm `vd > 0,50` và đủ 4 hệ số có giá hữu hạn (`bo_sot(0,0) - bo_sot(ts) > 1e-6`); dưới ngưỡng đó HAS6 thành `khong_phai_phep_thu`.
- HU cần **≥ 5 thuốc** có bỏ sót xác định ở cả `A` và `C` (`n_khang >= 20`, không bị chặn `chac < 0,50` trên `A` hoặc `C`) cho HAS7; và **≥ 8 thuốc** chạy được cho HAS8.

## Quy tắc đọc

- Nếu bất kỳ cổng nào trong **G1, G2, G3** trượt thì dừng và tìm lỗi mã trước khi đọc số.
- Nếu **HAS1 và HAS2 cùng ĐẠT**, câu *"the same relationship holds cleanly within a single repair"* được giữ nguyên dưới nhãn CLSI thống nhất và Bản thảo 2 thay số HAD cũ bằng số HAD mới (kèm cập nhật dữ liệu Hình 5B). Nếu HAS1 trượt, phải hạ giọng khẳng định trong Bản thảo 2.
- Nếu **HAS4 TRƯỢT** (`bo_sot(0,5) - bo_sot(1,0) <= 0,005`), phải ghi rõ sự khác biệt giữa 0,5 và 1,0 co nhỏ dưới nhãn đúng; nếu ĐẠT, giữ nguyên thông điệp "nửa trọng số là một điểm khác trên đường đánh đổi, không phải món lợi miễn phí".
- Nếu **HAS7 ĐẠT**, Bản thảo 2 cập nhật câu Mondrian từ "five drugs" thành **"six drugs"** và bổ sung cơ chế thất bại mới ở sulfisoxazole (100% ca kháng kiểm duyệt phải → 0 ca kháng đo chính xác trong tập hiệu chuẩn).
- In đủ bảng toàn bộ năm hệ số và cả năm đại lượng cho HAD và quét LOSO, cùng bảng toàn bộ 10 thuốc cho HU, chống lỗi người thắng cuộc.
