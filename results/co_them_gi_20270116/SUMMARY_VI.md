# Đêm thứ năm mươi chín: cờ trái serovar có cho thêm thông tin ngoài gene không

Tiền đăng ký: `PREREGISTRATION_GT.md` (12:06 giờ máy), viết trước khi chạy mô hình nào. Chấm: `part_gt_console.txt`. Không tải gì thêm; chỉ dùng tệp đã
có của đêm 51.

## Câu hỏi của người phản biện

Đêm 51 thấy bản ghi trái serovar có ô sai nhiều hơn. Nhưng nếu hai nhóm chỉ khác nhau về **lượng gene** (bộ gen nhiều gene thì nhiều cơ hội báo nhầm, bộ
gen trống gene thì nhiều cơ hội bỏ sót), thì cờ serovar không nói gì thêm và chương trình giám sát chỉ cần nhìn gene.

## Bốn dự đoán, không dự đoán nào sai

| Mã | Dự đoán | Tin | Kết quả | Số thật |
|---|---|---|---|---|
| GT1 | Hiệu chỉnh theo lượng gene, cờ trái vẫn có tỉ số chênh trên 1, p dưới 0,05 | 55 | ĐẠT | **2,17** (1,41 tới 3,34), p 0,0004 |
| GT2 | Thêm cả lượng kháng, vẫn thế | 45 | ĐẠT | 1,78 (1,03 tới 3,07), p 0,039 |
| GT3 | Lượng gene mạnh hơn cờ trái | 70 | ĐẠT | chi bình phương 38,7 so với 11,7 |
| GT4 | Trong bộ gen trống gene, bản ghi trái có ô bỏ sót nhiều hơn | 50 | ĐẠT | 17/76 (22,4 phần trăm) so với 13/253 (5,1 phần trăm); tỉ số chênh 5,32; p 3,0 nhân mười mũ trừ năm |

## Đọc kết quả

**Cờ serovar cho thêm thông tin, và sau khi hiệu chỉnh nó còn mạnh hơn.** Chưa hiệu chỉnh, tỉ số chênh là 1,92; hiệu chỉnh theo lượng gene thì lên 2,17.
Lý do nằm ở bảng phân bố: bản ghi trái có **ít** gene hơn (chỉ 9 trên 180 có từ bốn họ trở lên, so với 131 trên 756 ở đối chứng), mà bộ gen nhiều gene lại
hay sai hơn. Nghĩa là khác biệt lượng gene **che bớt** liên hệ chứ không tạo ra nó.

**Ngay cả khi biết cả lượng gene lẫn lượng kháng, cờ vẫn còn thông tin** (GT2). Điều ấy nói rằng cờ nói về **sự ghép đôi** giữa bộ gen và bản ghi, không
chỉ về số lượng.

**Dạng sạch nhất của tín hiệu lệch dày gấp bốn.** Ở bộ gen không mang gene nào, một ô bỏ sót nghĩa là bản ghi ghi kháng mà ADN không có gì. Bản ghi trái
gặp chuyện ấy ở 22,4 phần trăm, đối chứng chỉ 5,1 phần trăm. Đây là điều đêm 56 chưa thấy: đêm 56 chỉ ra rằng bộ gen trống gene làm tiêu chí "hợp hàng
xóm" yếu đi (vì nó hợp mọi bản ghi nhạy), còn đêm nay chỉ ra rằng **chính bộ gen trống gene nằm dưới một bản ghi kháng** mới là tín hiệu, và tín hiệu ấy
dày hơn hẳn ở bản ghi trái serovar.

## Mô tả hậu nghiệm (không phải phép thử), `part_gt_hau_nghiem_console.txt`

Bỏ ba dự án đã nêu, GT1 vẫn còn (1,96; p 0,006) và GT4 vẫn còn (5,59; p 0,0003). Bỏ thêm PRJNA183848 thì cả hai yếu đi và mất ý nghĩa (GT1 1,33, p 0,33;
GT4 2,67, p 0,077), cùng một khuôn với đêm 51: chiều vẫn giữ, nhưng sức nặng dồn vào vài dự án. Bài phải nói cả hai câu.

## Ảnh hưởng tới bản thảo

Trả lời được câu "cờ serovar có thừa không": không thừa, hiệu chỉnh theo gene còn làm nó mạnh hơn. Và thêm một câu chính xác hơn về bộ gen trống gene: chúng
yếu khi dùng để **khớp hàng xóm**, nhưng mạnh khi nằm dưới **bản ghi kháng**.
