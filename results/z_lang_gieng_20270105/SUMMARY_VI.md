# Đêm thứ bốn mươi tám (05/01/2027): bảy ô bỏ sót trống allele còn lại đều có láng giềng mang gene phù hợp, nhưng chủng kháng gọi đúng cũng vậy

Chốt trước: `PREREGISTRATION_GI.md`. **2 dự đoán, 2 phép thử thật, 0 sai**, nhưng phép đối chứng hậu nghiệm cho thấy kết quả gần như không mang thông tin.

## Kết quả

Với bảy bộ gen Z còn lại của cohort ngoài (có số lượt chạy, chưa có lời giải thích), em tìm gene trên bản lắp ráp của 24 bản ghi BV-BRC ở hai lượt mỗi phía.
**Cả bảy** đều có ít nhất một láng giềng mang gene của mọi lớp ứng với các thuốc mà bản ghi Z kháng, so với kỳ vọng 3,17 theo tần số kiểu gene của cohort
cùng dự án (p một phía 0,0008): **GI1 và GI2 đạt** theo đúng chữ.

Nhưng kiểm thêm (đã hứa trong tiền đăng ký): bản ghi của các láng giềng ấy **kháng đúng như gene của chính chúng**, tức chúng không phải bên kia của một
cặp đổi bộ gen. Và phép đối chứng hậu nghiệm (`part_gi_doi_chung_console.txt`): trong 26 bộ gen cohort kháng cùng kiểu, gọi đúng, cùng dự án, **18** cũng có
một láng giềng kháng đủ các thuốc ấy. Bảy trên bảy so với 18 trên 26 không khác nhau đáng kể (xác suất bảy trên bảy ở tỉ lệ 0,69 là chừng 0,07). Chủng kháng
cùng kiểu đứng gần nhau vì lô xếp theo nguồn và thời gian; mô hình cơ hội theo tần số cả dự án đã bỏ qua điều đó.

| Mã | Dự đoán | Tin | Kết quả |
|---|---|---|---|
| GI1 | Ít nhất hai trong bảy bộ gen Z có láng giềng giải thích | 35 | **Đạt**: 7 trên 7 |
| GI2 | Vượt kỳ vọng cơ hội, p dưới 0,05 | 30 | **Đạt**: 7 so với 3,17, p 0,0008 |

## Đọc kết quả

Theo quy tắc đọc đã chốt, đạt nghĩa là "đổi bộ gen với lượt bên cạnh là cách giải thích lặp lại". Em không đọc như vậy: quy tắc ấy viết khi chưa nghĩ tới
sự dồn cụm cục bộ của chủng kháng, và đối chứng hậu nghiệm cho thấy mức dồn cụm ấy giải thích gần hết kết quả. Kết luận trung thực: phép thử này không phân
biệt được tráo mẫu với lô dồn cụm; bảy ô bỏ sót còn lại vẫn chưa có lời giải thích cụ thể. Một ngoại lệ đáng ghi: 590.15276 (Enteritidis kháng ceftriaxone mà
không có gene) có một láng giềng mang blaCMY, trong khi ba đối chứng của nó không có láng giềng nào kháng ceftriaxone; một ca, không đủ để kết luận.

## Điều học được

Mô hình cơ hội cho phép thử láng giềng phải lấy từ chính các lượt chạy quanh đó (như đợt GA, GF), không từ tần số của cả dự án.

## Tính lại độc lập

Khối của đêm này được thêm vào `code/gr1_catalog/verify.py`, nay chạy **1.093 phép kiểm** và in `TAT CA KHOP` (`verify_console.txt`).
