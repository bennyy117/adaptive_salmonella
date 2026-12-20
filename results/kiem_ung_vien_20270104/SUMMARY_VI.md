# Đêm thứ bốn mươi bảy (04/01/2027): hai ứng viên của phép quét là lệch bộ gen thật, giải thích một ô bỏ sót trống gene và một ca báo nhầm của cohort

Chốt trước: `PREREGISTRATION_GH.md` (có một sửa đổi trước khi chấm: danh sách cặp lấy từ lần quét đã sửa lỗi). **3 dự đoán, 3 phép thử thật, 1 sai.**

## Kết quả chính, một đoạn

**590.12643**, một bộ gen Z của cohort ngoài (ghi Heidelberg, kháng sulfisoxazole, tetracycline, gentamicin, mà bộ gen IIIa của nó không có gene nào),
đứng cạnh **590.17313** (ghi IIIa) trong thứ tự lượt chạy. Bộ gen của 590.17313 là Heidelberg ST15 và **mang sul1 và tet(B)**, đúng các lớp gene giải thích
hai thuốc kháng của 590.12643 (GH1 đạt); còn bản ghi 590.17313 thì nhạy với mọi thuốc được thử, khớp với bộ gen IIIa trống gene đang nằm dưới 590.12643.
Hai bản ghi có vẻ đã đổi bộ gen cho nhau: serovar và gene cùng đổi. Như vậy một ô bỏ sót trống gene của cohort ngoài nay có lời giải thích cụ thể. Ở chuỗi
**SRR3330386 tới 388**, bản ghi 590.12692 (ghi Typhimurium) **kháng sulfisoxazole và tetracycline**, đúng như sul2 và tet(A) của bộ gen ở lượt trước nó
(590.12691, một bộ gen báo nhầm của cohort mà bản ghi của nó nhạy hết) dự báo (GH2 đạt). Ở **PRJNA817369**, em đoán mười cặp trao đổi chỉ là tráo nhãn như
ở dự án FDA; **sai**: gene khớp kiểu hình của bản ghi kia 19 lần, khớp chính bản ghi 9 lần (GH3 trượt), tức lô ấy là một sự cố xáo bộ gen.

## Từng dự đoán

| Mã | Dự đoán | Tin | Kết quả |
|---|---|---|---|
| GH1 | Bộ gen 590.17313 mang gene lớp sulfonamide và tetracycline | 45 | **Đạt**: sul1, tet(B) |
| GH2 | Bản ghi 590.12692 kháng sulfisoxazole và tetracycline | 50 | **Đạt**: kiểu hình SSSSRSR |
| GH3 | Ở PRJNA817369, gene khớp chính bản ghi nhiều hơn bản kia | 50 | **Trượt**: 9 so với 19 |

## Chi tiết PRJNA817369 (`part_gh_console.txt`, `gh3_o_khac_nhau.csv`)

Hai cặp đổi bộ gen rõ (28901.24462 với 24468, 28901.24500 với 24502: mọi lần so khớp bản kia), hai cặp phần lớn khớp bản kia (24530 với 24534, 24534 với
24531), năm cặp cân bằng. Các cặp chồng lên nhau (24489, 24527, 24530, 24531, 24534 có mặt ở nhiều cặp), giống một khối bị xáo hơn là những cặp tráo riêng.

## Điều không được nói

Không có xác nhận phòng thí nghiệm. Gentamicin của 590.12643 chưa được kiểm vì phép tìm gene chỉ phủ bốn lớp (beta-lactam, phenicol, sulfonamide,
tetracycline). Các cặp và chuỗi được chọn hậu nghiệm từ phép quét; chỉ các dự đoán GH là chốt trước.

## Ý nghĩa cho bài

Lệch bộ gen không phải sự cố duy nhất: ngoài bộ 13 lượt của dự án FDA, phép quét cả cơ sở dữ liệu tìm ra một chuỗi và một cặp đổi bộ gen ở PRJNA284276 (năm
2011) giải thích một ca báo nhầm và một ca bỏ sót trống gene của cohort, và một lô xáo bộ gen ở PRJNA817369. Ở dự án FDA thì sáu cặp là tráo nhãn. Cả hai
kiểu lỗi đều có mặt trong dữ liệu công khai, và chỉ kiểu lệch bộ gen sinh ô sai.

## Tính lại độc lập

`code/gr1_catalog/verify.py` (khối của đêm 46 và 47 đã chèn vào) chạy **1.091 phép kiểm** và in `TAT CA KHOP`
(`results/kiem_ung_vien_20270104/verify_console.txt`). Chính phép tính lại độc lập của đêm 46 đã bắt được lỗi đọc ST.
