# Tiền đăng ký đêm thứ bốn mươi chín: tìm bên kia của một cặp đổi bộ gen cho bảy ô bỏ sót trống allele còn lại

Viết ngày 11/12/2026 (giờ thật lấy bằng lệnh `date` ngay trước khi viết, in ở console của lần lấy dữ liệu), **trước khi** tra bản ghi BV-BRC của các
lượt chạy cách bảy bộ gen Z từ ba tới năm lượt. Các lượt cách một và hai lượt đã được xem ở đêm 48 (24 bản ghi, gene và kháng sinh đồ đã biết).

## Câu hỏi

Đêm 48 cho thấy láng giềng mang gene phù hợp là chuyện thường (lô dồn cụm), nên không phân biệt được. Dấu hiệu riêng của một cặp đổi bộ gen, như ca
590.12643 và 590.17313, là **hai chiều**: bộ gen của bản ghi Z không có gene mà bản ghi kháng, còn bộ gen của bên kia có gene mà bản ghi của bên kia lại
nhạy. Một láng giềng như vậy hiếm khi xuất hiện do tình cờ, vì nó đòi chính láng giềng ấy cũng lệch giữa gene và kiểu hình.

## Định nghĩa

Bảy bộ gen Z như đêm 48. Láng giềng: bản ghi BV-BRC ở lượt k trừ 5 tới k cộng 5 (bỏ k), cùng tiền tố. Gene tìm trên bản lắp ráp như đợt GE; kháng sinh đồ
đọc như đợt GE. Láng giềng N là **bên kia** của bộ gen Z khi: (a) bộ gen N mang gene của mọi lớp ứng với các thuốc mà bản ghi Z kháng, và (b) bản ghi N
nhạy với ít nhất một trong các thuốc ấy dù bộ gen N mang gene của lớp tương ứng. Cơ hội: f là tỉ lệ, trong mọi láng giềng có gene và kháng sinh đồ của
cả bảy cửa sổ, những láng giềng có ít nhất một ô "gene có, kiểu hình nhạy" ở bảy thuốc chính; xác suất cơ hội để một bộ gen Z có bên kia là 1 trừ
(1 trừ f) mũ số láng giềng đủ dữ liệu của nó (xấp xỉ có lợi cho giả thuyết không, vì nó bỏ qua điều kiện phải trùng đúng thuốc).

| Mã | Dự đoán | Tin |
|---|---|---|
| GJ1 | Ít nhất một trong bảy bộ gen Z có một bên kia trong vòng năm lượt | 35 |
| GJ2 | Số bộ gen Z có bên kia vượt kỳ vọng cơ hội, p một phía dưới 0,05 | 25 |

Quy tắc rỗng: GJ1, GJ2 cần ít nhất bốn bộ gen Z có ít nhất năm láng giềng đủ gene và kháng sinh đồ.

Quy tắc đọc: GJ1 đạt thì bộ gen Z ấy được báo như một ứng viên đổi bộ gen, như ca 590.12643; GJ2 đạt thì đổi bộ gen gần nhau là cách giải thích lặp lại
cho ô bỏ sót trống allele. GJ1 trượt thì bảy ô bỏ sót còn lại không có bên kia gần, và cần cách giải thích khác.

## Điều không được nói

Một bên kia chỉ là ứng viên, không phải bằng chứng ở phòng thí nghiệm; nó cũng có thể là hai lỗi riêng rẽ tình cờ đứng gần nhau.
