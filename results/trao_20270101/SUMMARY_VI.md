# Đêm thứ bốn mươi bốn (01/01/2027): sáu cặp "tráo" chỉ tráo nhãn serovar, không tráo bộ gen; có hai kiểu lỗi bản ghi khác nhau

Chốt trước: `PREREGISTRATION_GE.md`, viết trước khi lấy kháng sinh đồ, bản lắp ráp và gene của 12 bản ghi. **2 dự đoán, 2 phép thử thật, 2 sai.**

## Kết quả chính, một đoạn

Ở sáu cặp lượt chạy mà kiểu ST của mỗi bên trùng serovar ghi của bên kia (đêm 43), em đoán gene sẽ đi theo phép tráo như ở phép xoay 13 lượt. **Sai
cả hai dự đoán**: ở 6 ô thuốc mà hai bản ghi trong cặp khác kiểu hình, gene của bộ gen khớp kháng sinh đồ của **chính bản ghi ấy** ở 10 trên 12 lần so,
khớp bản ghi kia chỉ 2 lần. Tức là ở sáu cặp này, bộ gen và kháng sinh đồ thuộc cùng một chủng; chỉ **nhãn serovar** bị đổi chỗ giữa hai bản ghi gần
nhau. Ba bản ghi của cohort nằm trong các cặp (590.14503, 590.15129, 590.16835) không có ô sai nào, khớp với cách đọc ấy. Vậy bản ghi lệch serovar đến
từ ít nhất hai kiểu lỗi: **nhãn serovar đặt nhầm** (vô hại với phép đoán kháng thuốc) và **bộ gen lệch khỏi bản ghi của chủng** (như bộ 13 lượt, nơi
gene khớp kháng sinh đồ của bản ghi kế tiếp, và sinh ô sai). Chỉ kiểu thứ hai làm phép đoán kháng thuốc sai, và chỉ so kiểu gene với kiểu hình của bản
ghi lân cận mới tách được hai kiểu.

## Từng dự đoán

| Mã | Dự đoán | Tin | Kết quả |
|---|---|---|---|
| GE1 | Ở ô khác nhau, gene của bộ gen khớp kiểu hình bản ghi kia nhiều hơn chính nó | 75 | **Trượt**: 2 so với 10 |
| GE2 | Ít nhất 80 phần trăm lần so khớp bản ghi kia | 55 | **Trượt**: 16,7 phần trăm |

## Chi tiết (`part_ge_console.txt`)

| Cặp | Gene của bộ gen A, B (bốn lớp đã sàng) | Kiểu hình A, B (AMP AUG AXO CHL FIS FOX TET) | Ô khác nhau đi theo |
|---|---|---|---|
| N29354, N29359 | tet(B); không có | RRSSSSR; SSSSSSR | AMP, AUG: bản ghi kia ở bộ gen A, chính nó ở bộ gen B |
| N32762, N32764 | tet(B); blaTEM, tet(B) | SSSSSSR; RSSSSSR | AMP: chính nó |
| N37919, N37920 | không có; tet(B) | SSSSSSS; SSSSSSR | TET: chính nó |
| N55860, N55867 | không có; không có | nhạy hết; nhạy hết | không có ô khác nhau |
| N55863, N55864 | không có; không có | nhạy hết; nhạy hết | không có ô khác nhau |
| N58646, N58647 | sul1, tet(A); không có | SSSSRSR; SSSSSSS | FIS, TET: chính nó |

Phép tìm gene trên bản lắp ráp khớp AMRFinderPlus ở ba bộ gen cohort (tet(B), tet(B), không có). Cặp N29354 và N29359 có hai ô (AMP, AUG kháng ở
N29354 mà bộ gen của nó không có gene beta-lactam nào) không giải thích được theo cả hai cách: đó là hai ô bỏ sót trống gene, nằm ngoài cohort.

## Điều không được nói

Không có xác nhận phòng thí nghiệm. "Tráo nhãn serovar" là cách đọc gọn nhất của dữ liệu, không phải bằng chứng về bước nào đã sai. Sáu cặp được chọn
hậu nghiệm từ phép quét của đêm 43.

## Ý nghĩa cho bài

Khuyến nghị "so serovar suy từ bộ gen với bản ghi" vẫn đúng như một phép sàng, nhưng nó sẽ bắt cả lỗi nhãn vô hại; để biết bản ghi nào làm sai phép đoán
kháng thuốc, phải xem kiểu gene có khớp kiểu hình của chính bản ghi hay của bản ghi lân cận. Ở bộ 13 lượt, gene đi theo bản ghi kế tiếp (9 trên 9 ô);
ở sáu cặp này, gene đi theo chính bản ghi (10 trên 12 lần so).

## Tính lại độc lập

`code/gr1_catalog/verify.py` (khối của đêm này đã chèn vào) chạy **1.075 phép kiểm** sau đêm thứ bốn mươi bốn và in `TAT CA KHOP`
(`results/trao_20270101/verify_console.txt`).
