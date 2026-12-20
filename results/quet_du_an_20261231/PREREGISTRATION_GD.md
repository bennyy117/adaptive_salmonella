# Tiền đăng ký đêm thứ bốn mươi ba: quét cả dự án PRJNA292661 tìm bản ghi trái MLST, cụm và chuỗi xoay

Viết ngày 11/12/2026, khoảng 20 giờ 30, **trước khi** lấy serovar ghi của các lượt chạy trong dự án (trừ khoảng SRR3664685 tới SRR3664745 đã xem
tên chủng và cửa sổ BV-BRC 590.12870 tới 590.12930 đã xem serovar) và trước khi lấy MLST của các bản ghi BV-BRC ngoài cohort.

## Điều em đã biết

Bộ 13 lượt SRR3664702 tới SRR3664714 bị xoay (đêm 41, xác nhận đêm 42). 22 bản ghi lệch serovar khác của cohort không khớp lượt chạy liền kề hơn cơ
hội (đợt GA), nên em kỳ vọng thấp ở các dự đoán về láng giềng. Trong cohort, PRJNA292661 có 330 bộ gen; em biết serovar, ST và trạng thái lệch của chúng.

## Định nghĩa

Quần thể: các lượt chạy của PRJNA292661 trên ENA có serovar ghi (trường `serovar`, nếu trống thì `serotype`) và có bản ghi BV-BRC (khớp số SRA) mang
ST. Chuẩn hóa serovar: chữ thường, bỏ "salmonella", "enterica", "subsp.", "serovar", "ser."; các dạng Typhimurium (var. 5-, var. O5-, 4,[5],12:i:-,
4,5,12:i:-, 4,12:i:-) gộp vào Typhimurium; chuỗi có "iiia", "arizonae" hoặc "18:z4,z23" gộp vào IIIa. Serovar của ST: serovar ghi chiếm ưu thế trong các
lượt khác cùng ST, cần ít nhất 5 lượt khác và ít nhất 80 phần trăm; còn lại là chưa phân giải. Lượt **trái MLST**: phân giải được và serovar ghi khác
serovar của ST. Thứ tự: số của mã lượt chạy. Bộ đã biết: SRR3664702 tới SRR3664714.

| Mã | Dự đoán | Tin |
|---|---|---|
| GD1 | Tỉ lệ lượt trái MLST trong các lượt phân giải được nằm trong 0,5 tới 3 phần trăm | 55 |
| GD2 | Ngoài bộ đã biết, số lượt trái MLST có một lượt trái MLST khác trong vòng hai vị trí vượt kỳ vọng hoán vị (2.000 lần, p một phía dưới 0,01) | 45 |
| GD3 | Ngoài bộ đã biết, serovar của ST ở lượt trái MLST trùng serovar ghi của lượt liền kề vượt kỳ vọng cơ hội (p dưới 0,05), và tỉ số quan sát trên kỳ vọng lớn hơn ít nhất 1,5 lần tỉ số ấy ở 500 lượt khớp bốc ngẫu nhiên | 30 |
| GD4 | Ngoài bộ đã biết, có ít nhất một chuỗi từ ba lượt liền nhau trở lên mà serovar của ST ở mỗi lượt trùng serovar ghi của lượt kế tiếp và khác serovar ghi của chính nó | 30 |
| GD5 | Phép quét tìm lại bộ đã biết thành một chuỗi ít nhất 10 lượt (phép kiểm công cụ) | 85 |

Láng giềng và cơ hội ở GD3 như đợt GA: láng giềng là lượt gần nhất mỗi phía có serovar ghi; tần số cục bộ lấy từ 12 lượt mỗi phía. Lượt liền nhau trong
chuỗi GD4 là liền nhau theo thứ tự mã lượt chạy trong dự án.

Quy tắc rỗng: GD1 tới GD4 cần ít nhất 2.000 lượt phân giải được; nếu ít hơn, chúng không phải phép thử.

Quy tắc đọc: GD5 trượt thì phép quét không đáng tin và GD2 tới GD4 chỉ được báo như mô tả. GD4 đạt thì phép xoay không phải duy nhất; GD4 trượt thì em
báo một chuỗi trên số lượt đã quét như cận trên của tần suất.

## Điều không được nói

Lượt trái MLST không chứng minh nhầm mẫu (có thể là định type sai ở phòng thí nghiệm, ghi sai serovar, hoặc ST dùng chung giữa serovar). Chuỗi xoay
tìm thấy chỉ là ứng viên cho tới khi được kiểm như đêm 42.

## Sửa đổi trước khi xem dữ liệu (11/12/2026, khoảng 20 giờ 45, khi lần lấy dữ liệu đang chạy và em chưa mở tệp nào của nó)

Khi viết mã chấm, em nhận ra ngưỡng của GD5 (một chuỗi chặt từ 10 lượt) không thể đạt trên chính bộ đã biết, vì hai sự kiện đã biết từ đêm 41: lượt
SRR3664708 và SRR3664709 đều ghi IIIa và bộ gen của SRR3664708 cũng là IIIa, nên điều kiện "khác serovar ghi của chính nó" cắt chuỗi ở đó; và bộ gen của
SRR3664711 là ST1973, quá hiếm để phân giải bằng quy tắc năm lượt. Hai điều này đến từ dữ liệu cũ, không từ dữ liệu mới. GD5 được viết lại:

| Mã | Dự đoán | Tin |
|---|---|---|
| GD5 | Trong 12 cặp lượt liền nhau của bộ đã biết (SRR3664702 sang 703, tới 713 sang 714), ít nhất 9 cặp có serovar của ST ở lượt trước trùng serovar ghi của lượt sau, và định nghĩa chuỗi chặt tìm thấy trong bộ ấy một chuỗi ít nhất 5 lượt | 75 |

GD1 tới GD4 giữ nguyên.
