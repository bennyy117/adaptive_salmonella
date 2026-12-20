# Tổng kết đêm 41 tới 50 (một khoảng ngủ 20 tiếng)

Mỗi đêm có tiền đăng ký riêng, console, `SUMMARY_VI.md` và một khối trong `code/gr1_catalog/verify.py` (nay 1.099 phép kiểm, `TAT CA KHOP`).
Sổ dự đoán sau đêm 50: từ đêm hai, 623 phép thử thật, 200 sai; mọi đợt, 681 phép thử thật, 213 sai.

| Đêm | Thư mục | Câu hỏi | Kết quả chính | Dự đoán (thật, sai) |
|---|---|---|---|---|
| 41 | `lech_mot_20261229` | Khối bản ghi lệch serovar có trượt một vị trí không | Mô hình trượt đoán đúng bộ gen của hai bản ghi chưa mở; hậu nghiệm 13 lượt chạy của một lô FDA 2012 có bộ gen khớp serovar ghi của lượt kế tiếp (13 trên 13); MLST đồng ý với k-mer; bộ gen "không phải Salmonella" là phân loài IIIa | 12, 5 |
| 42 | `xoay_20261230` | Phép xoay có thật không, có phổ biến không | Đọc thô và kháng sinh đồ khớp phép xoay (một bản ghi chưa xem kháng đúng sáu thuốc mà bộ gen ở lượt trước giải thích); bản ghi lệch khác của cohort không khớp lượt liền kề hơn cơ hội | 8, 3 |
| 43 | `quet_du_an_20261231` | Quét cả dự án FDA | Phủ MLST dưới ngưỡng nên bốn dự đoán không phải phép thử; phép kiểm công cụ đạt; hậu nghiệm sáu cặp gần nhau đổi serovar | 1, 0 |
| 44 | `trao_20270101` | Sáu cặp ấy đổi bộ gen hay đổi nhãn | Gene khớp kháng sinh đồ của chính bản ghi (10 trên 12): đổi nhãn, vô hại | 2, 2 |
| 45 | `lang_gieng_kh_20270102` | Lệch bộ gen khác trong dự án FDA, không dùng serovar | Quá ít bộ gen để thử; mô hình cơ hội hiệu chuẩn tốt | 1, 0 |
| 46 | `quet_csdl_20270103` | Quét 24.002 bộ gen có kháng sinh đồ trên BV-BRC | Tìm lại phép xoay, 2,85 phần trăm trái MLST, một chuỗi mới, 14 cặp trao đổi so với 0,62; lỗi đọc ST số trơn được verify bắt và chấm lại | 4, 0 |
| 47 | `kiem_ung_vien_20270104` | Ba ứng viên có phải lệch bộ gen không | Bộ gen láng giềng mang sul1, tet(B) giải thích ô bỏ sót của 590.12643; chuỗi giải thích ca báo nhầm 590.12691; PRJNA817369 nghiêng về đổi bộ gen (trái dự đoán) | 3, 1 |
| 48 | `z_lang_gieng_20270105` | Láng giềng có giải thích bảy ô bỏ sót trống allele còn lại không | Đạt theo chữ nhưng không mang thông tin: chủng kháng gọi đúng cũng có láng giềng như vậy (18 trên 26) | 2, 0 |
| 49 | `doi_tac_20270106` | Bên kia của cặp đổi bộ gen trong vòng năm lượt | Một ứng viên yếu, đúng mức cơ hội | 2, 1 |
| 50 | `cap_noi_bo_20270107` | Ô bỏ sót nội bộ có cặp bù trong cohort không | Không có (0 so với 0,04) | 2, 2 |

## Những gì đã sửa trong khoảng này

- Bốn phép soát độc lập (lần ba tới lần bảy, cộng một lần đang chạy cho bản gọn) và các bản đính chính tương ứng (`ban_thao_q1/SOAT_LAN_3_VI.md` tới
  `SOAT_LAN_7_VI.md`).
- Hai lỗi mã đã được khai: đọc ô kiểu hình trống thành nhạy (đêm 42), bỏ sót ST ghi dạng số trơn (đêm 46).
- Giờ ghi trong tiền đăng ký từ đêm 41 là ước lượng muộn một tới hai giờ; giờ tạo tệp là bản ghi (`ban_thao_q1/THOI_GIAN_TIEN_DANG_KY_VI.md`).
- Các đêm 34 và 39 đã gọi nhầm bộ gen phân loài IIIa là "không phải Salmonella"; đã đính chính.

## Bản thảo

Bản để nộp: `ban_thao_q1/BAN_THAO_GON_EN.md` (chừng 4.600 chữ chính văn, tóm tắt 249 chữ kể cả tiêu mục). Bản đầy đủ: `ban_thao_q1/BAN_THAO_DAY_DU_EN.md`
(chừng 11.400 chữ, thành phụ lục). Khẳng định C1 tới C33 trong `ban_thao_q1/KHUNG_BAN_THAO_EN.md`.
