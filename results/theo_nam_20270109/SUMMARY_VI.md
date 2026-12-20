# Đêm thứ năm mươi hai: bản ghi trái serovar theo năm, theo dự án, theo siêu dữ liệu

Tiền đăng ký: `PREREGISTRATION_GM.md`, viết 11/12/2026 lúc 22:57 giờ máy, trước khi mở bất kỳ bảng chéo nào. Chấm: `part_gm_console.txt`. Không tải gì
thêm; chỉ đọc 24.002 bản ghi của phép quét đêm 46.

## Bốn dự đoán, hai sai

| Mã | Dự đoán | Tin | Kết quả | Số thật |
|---|---|---|---|---|
| GM1 | Tỉ lệ trái giảm theo năm thu | 45 | **TRƯỢT** | hệ số −0,0129, p 0,43 |
| GM2 | Vẫn còn ở hai năm gần nhất, ít nhất 1 phần trăm | 70 | ĐẠT | 2021 và 2022: 68/2.184 = 3,11 phần trăm |
| GM3 | Vẫn dồn cục theo dự án sau khi bỏ ba dự án đã biết | 60 | ĐẠT | năm dự án nhiều nhất giữ 252/294, hoán vị trung bình 211, p 0,00005 |
| GM4 | Bản ghi thiếu nguồn phân lập hay trái hơn | 55 | **TRƯỢT** | ngược chiều: 1,96 so với 4,16 phần trăm |

## Đọc kết quả

**Chuyện này không phải tàn dư của thực hành cũ.** Tỉ lệ trái không giảm theo năm thu: 2010 là 5,8 phần trăm, 2016 là 0,2 phần trăm, 2019 là 5,9 phần trăm,
2022 là 3,6 phần trăm. Lên xuống theo dự án nộp năm ấy chứ không theo thời gian. Ở hai năm gần nhất tỉ lệ vẫn 3,11 phần trăm.

**Ngoài ba sự cố đã biết vẫn còn ổ khác.** Năm dự án nhiều bản ghi trái nhất giữ 252 trong 294 bản ghi trái, trong khi hoán vị nhãn cho trung bình 211
(độ lệch 7,2; lớn nhất trong 20.000 lần là 236). Phần vượt là vừa phải, không phải áp đảo.

**Mô tả hậu nghiệm (không phải phép thử), `part_gm_hau_nghiem_console.txt`.** Dự án lớn nhất ngoài ba sự cố, PRJNA230403, có 166 bản ghi trái nhưng trên
5.362 bản ghi, tức 3,1 phần trăm, chỉ gấp 1,36 lần tỉ lệ chung; nó lọt vào tốp năm chủ yếu vì cỡ. Hai dự án thật sự cao là PRJNA183848 (6,25 phần trăm) và
PRJNA183847 (6,12 phần trăm). Đáng chú ý theo chiều ngược: PRJNA319593 có 1.916 bản ghi mà chỉ 4 bản ghi trái (0,21 phần trăm), và PRJEB48506 có 328 bản
ghi không bản ghi nào trái. Nghĩa là phép kiểm MLST này có **sàn thấp**: khi một dự án sạch thì nó nói sạch, nên tín hiệu ở các dự án kia không phải nhiễu
của chính phép kiểm.

**GM4 sai và chiều của nó không được đọc.** Mô tả hậu nghiệm thứ hai (`part_gm_hau_nghiem2_console.txt`) cho thấy trường nguồn phân lập ở BV-BRC gần như
hoặc đầy hết hoặc trống hết trong một dự án (PRJNA230403 trống 99,96 phần trăm, các dự án PRJNA1838xx trống 0 phần trăm). Chỉ một dự án có cả hai bên đủ
lớn. Vậy GM4 thực chất là so sánh giữa các dự án chứ không phải giữa bản ghi đầy và bản ghi thưa, và không nói gì về chất lượng từng bản ghi.

## Ảnh hưởng tới bản thảo

Thêm được hai câu có ích: chuyện còn đang xảy ra tới 2022, và ngoài ba sự cố đã biết còn ổ khác, kèm sàn thấp của phép kiểm (0,21 phần trăm ở một dự án
1.916 bản ghi). Không được viết rằng tỉ lệ đang giảm, cũng không được viết siêu dữ liệu thưa đi kèm trái serovar.

## Số liệu

Phân giải được 14.933, trái 426 (2,85 phần trăm). Có năm thu 2010 tới 2022: 9.087 bản ghi, 291 trái. Ngoài ba dự án đã biết: 12.900 bản ghi, 41 dự án, 294 trái.
