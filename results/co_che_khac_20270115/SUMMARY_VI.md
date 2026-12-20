# Đêm thứ năm mươi tám: tìm cơ chế khác trong một chú giải rộng hơn, và không thấy

Tiền đăng ký: `PREREGISTRATION_GS.md` (01:38 giờ máy), viết trước khi lấy chú giải CARD của bộ gen nào. Chấm: `part_gs_console.txt`.

## Câu hỏi của người phản biện

Bài nói: ở phần lớn ô bỏ sót, gene của lớp thuốc vắng trong chính ADN đã giải trình tự. Phản bác hiển nhiên: "hoặc có cơ chế mà danh mục của các anh
không biết." Bài không bác được một cơ chế chưa ai biết, nhưng hỏi được câu hẹp hơn: trong một chú giải **rộng hơn nhiều** do nơi khác chạy (CARD qua
BV-BRC, gồm cả bơm tống và gene nội tại), có yếu tố nào hay gặp ở bộ gen **kháng mà không mang gene danh mục** và hiếm ở bộ gen **nhạy mà cũng không
mang gene danh mục** không?

## Bốn dự đoán, không dự đoán nào sai

| Mã | Dự đoán | Tin | Kết quả | Số thật |
|---|---|---|---|---|
| GS1 | Lấy được chú giải cho ít nhất 95 phần trăm bộ gen | 85 | ĐẠT | 2.518 trên 2.518 |
| GS2 | Không cặp nào vượt ngưỡng Bonferroni | 60 | ĐẠT | 0 trên 289 cặp |
| GS3 | Nhiều nhất hai cặp vượt | 70 | ĐẠT | 0 |
| GS4 | Trong mười chênh lớn nhất, không yếu tố nào là gene mắc phải của chính lớp thuốc ấy | 65 | ĐẠT | 0 |

279.071 dòng CARD, 164 yếu tố khác nhau, 289 cặp (thuốc, yếu tố) đủ điều kiện kiểm, bốn thuốc có từ 5 bộ gen kháng không mang gene danh mục.

## Đọc kết quả theo đúng quy tắc đã viết

Quy tắc: "GS2 đạt thì bài được viết rằng một chú giải rộng hơn, do nơi khác chạy, không chỉ ra ứng viên cơ chế nào cho các ô bỏ sót, và **vẫn phải viết
rằng điều ấy không loại trừ cơ chế chưa được mô tả**."

Không cặp nào vượt ngưỡng. Cặp có p nhỏ nhất là sulfonamide với tetracycline (5 trên 19 so với 105 trên 1.226, p 0,021, không vượt ngưỡng 1,73 nhân mười
mũ trừ bốn), và đó là **gene của lớp khác**, tức dấu hiệu bộ gen ấy mang hộp gene kháng khác chứ không phải cơ chế tetracycline mới. Chín cặp còn lại
trong tốp mười đều là gene nội tại có ở hầu như mọi bộ gen (bơm tống MdtI, MdtJ, EmrD, protein phân bào FtsI...), chênh dưới 5 điểm phần trăm.

## Một lỗi chấm đã khai

Lần chấm đầu dùng dấu hiệu "gene mắc phải" không phân theo thuốc, nên nó bắt gene sulfonamide trong hàng tetracycline và báo GS4 trượt. Tiền đăng ký viết
rõ "gene mắc phải **của lớp thuốc ấy**", nên đó là lỗi mã, không phải kết quả. Đã sửa cho đúng luật và chấm lại; console sai giữ ở
`part_gs_console_LOI_GS4_khong_theo_lop.txt`.

## Ảnh hưởng tới bản thảo

Thêm được một câu trả lời cho câu hỏi chắc chắn sẽ bị hỏi, và nó là câu trả lời âm tính có giới hạn rõ: một chú giải rộng hơn hẳn, chạy bởi nơi khác, với
164 yếu tố, **không chỉ ra ứng viên nào**; nhưng điều đó không loại trừ cơ chế chưa từng được mô tả, và bài phải viết đúng như thế.
