# Đêm thứ bốn mươi chín (06/01/2027): không có bên kia gần cho các ô bỏ sót trống allele còn lại

Chốt trước: `PREREGISTRATION_GJ.md` (giờ thật bắt đầu lấy dữ liệu 20:05:37, in trong `gj_lay_console.txt`). **2 dự đoán, 2 phép thử thật, 1 sai.**

## Kết quả

Tìm "bên kia" của một cặp đổi bộ gen (bộ gen láng giềng mang gene của các thuốc mà bản ghi Z kháng, trong khi bản ghi của láng giềng lại nhạy với ít nhất
một thuốc ấy) trong vòng năm lượt chạy quanh bảy bộ gen Z còn lại. Trong 48 láng giềng đủ gene và kháng sinh đồ, 4,2 phần trăm có ít nhất một ô "gene có,
kiểu hình nhạy". Chỉ **một** bộ gen Z có bên kia: 590.15276 (Enteritidis, kháng ceftriaxone, không có gene), với 590.15350 cách ba lượt, bộ gen mang
blaCMY, sul2, tet(A) mà bản ghi chỉ kháng tetracycline. Kỳ vọng cơ hội là 1,88, nên **GJ1 đạt** (có ít nhất một) và **GJ2 trượt** (p 0,89). Ứng viên ấy
cũng yếu: blaCMY thường kéo theo kháng ampicillin, amoxicillin clavulanate và cefoxitin, mà bản ghi 590.15276 nhạy ampicillin.

| Mã | Dự đoán | Tin | Kết quả |
|---|---|---|---|
| GJ1 | Ít nhất một bộ gen Z có bên kia trong vòng năm lượt | 35 | **Đạt**: 1 (590.15276, yếu) |
| GJ2 | Vượt kỳ vọng cơ hội | 25 | **Trượt**: 1 so với 1,88 |

## Ý nghĩa

Ngoài ca 590.12643 (đêm 47) và 590.12900 (bộ xoay), các ô bỏ sót trống allele của cohort ngoài không có lời giải thích bằng đổi bộ gen với một lượt chạy
gần. Chúng có thể do tráo xa hơn, do mẫu không có trong cơ sở dữ liệu, do kháng sinh đồ trên canh cấy khác, hoặc do cơ chế chưa biết; dữ liệu công khai
không phân định được.

## Tính lại độc lập

`code/gr1_catalog/verify.py` (khối của đêm này đã chèn vào) chạy **1.096 phép kiểm** và in `TAT CA KHOP` (`verify_console.txt`).
