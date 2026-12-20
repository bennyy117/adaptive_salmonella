# Đêm thứ bốn mươi lăm (02/01/2027): không thấy lệch bộ gen nào khác trong phần dự án FDA mà cohort phủ

Chốt trước: `PREREGISTRATION_GF.md`, viết trước khi lấy kháng sinh đồ của các lượt chạy quanh bộ gen được xét. **2 dự đoán, 1 phép thử thật, 0 sai.**

## Kết quả

Phép thử không dùng serovar: bộ gen có ô sai có khớp trọn kháng sinh đồ của lượt chạy bên cạnh không. Trong 458 bộ gen cohort thuộc PRJNA292661, ngoài
bộ 13 lượt bị xoay chỉ còn **7** bộ gen có ô sai, dưới ngưỡng 10 đã chốt, nên **GF1 không phải phép thử**. Chỉ để mô tả: 1 trên 7 khớp một láng giềng,
đúng bằng kỳ vọng cơ hội (0,97); bộ gen ấy (590.15385) trống gene với một ô tetracycline bỏ sót, nên kiểu gene nhạy hết của nó khớp nhiều láng giềng nhạy
theo lẽ thường. Mô hình cơ hội hiệu chuẩn được ở 100 đối chứng: 55 khớp láng giềng so với kỳ vọng 43,45, tỉ số 1,27, trong khoảng đã chốt (**GF2 đạt**,
sát mép trên).

| Mã | Dự đoán | Tin | Kết quả |
|---|---|---|---|
| GF1 | Bộ gen có ô sai khớp kháng sinh đồ láng giềng vượt cơ hội | 35 | Không phải phép thử: 7 bộ gen, dưới ngưỡng 10 (mô tả: 1 so với 0,97) |
| GF2 | Đối chứng khớp láng giềng trong 0,7 tới 1,3 lần kỳ vọng | 55 | **Đạt**: 1,27 lần |

## Ý nghĩa

Trong phần dự án FDA mà cohort phủ, bộ 13 lượt bị xoay là lệch bộ gen duy nhất nhìn thấy được; các bản ghi lệch serovar khác của dự án là tráo nhãn
(đêm 44) và các bộ gen có ô sai còn lại không khớp láng giềng hơn cơ hội. Kết luận này yếu vì cỡ mẫu nhỏ (7 bộ gen), và phép thử nhạy với báo nhầm hơn
bỏ sót.

## Tính lại độc lập

Khối của đêm này được thêm vào `code/gr1_catalog/verify.py`; chạy **1.080 phép kiểm** và in `TAT CA KHOP` (`verify_console.txt`).
