# Tiền đăng ký đêm thứ năm mươi tám: có cơ chế nào ngoài danh mục của bài mà CARD nhìn thấy không

Viết 12/12/2026 lúc 01:38 giờ máy (`date` in ra 01:38:14 ngay trước khi tạo tệp), **trước khi** lấy chú giải CARD của bất kỳ bộ gen nào.

## Câu hỏi, và vì sao nó là câu hỏi của người phản biện

Luận điểm trung tâm của bài là: ở phần lớn ô bỏ sót, **gene của lớp thuốc vắng mặt trong chính ADN đã giải trình tự**, nên lời giải thích là chủng được
giải trình tự không phải chủng đã thử thuốc. Lời phản bác hiển nhiên là: "hoặc có một cơ chế mà danh mục AMRFinderPlus của các anh không biết."

Bài không thể bác bỏ một cơ chế chưa ai biết. Nhưng bài **có thể** hỏi một câu hẹp hơn và trả lời được: trong một chú giải khác, rộng hơn, do nơi khác
chạy (CARD qua BV-BRC, gồm cả bơm tống, gene điều hoà và gene nội tại mà danh mục mắc phải không nhận), có **yếu tố nào** xuất hiện nhiều ở các bộ gen
**kháng mà không mang gene của danh mục**, và hiếm ở các bộ gen **nhạy mà cũng không mang gene của danh mục**, cho cùng một thuốc không?

Nếu có, đó là ứng viên cơ chế và bài phải báo. Nếu không, bài được quyền nói rằng phép tìm trong một chú giải rộng hơn nhiều cũng không chỉ ra ứng viên
nào, mà vẫn phải nói rằng điều ấy không loại trừ cơ chế chưa từng được mô tả.

## Định nghĩa

Quần thể: toàn bộ cohort ngoài của bài (2.518 bộ gen, 12.071 ô). Với mỗi thuốc trong bảy thuốc, xét các bộ gen **không mang họ gene nào của danh mục**
cho thuốc ấy (luật gene của bài), và có kiểu hình cho thuốc ấy. Chia hai nhóm: **kháng** và **nhạy** (chính sách trung gian giữ như cohort ngoài, gộp vào
kháng). Yếu tố CARD: mỗi `product` khác nhau trong các dòng `sp_gene` của BV-BRC có `property` là Antibiotic Resistance và `source` là CARD, lấy nguyên
văn, không ánh xạ sang lớp thuốc. Một yếu tố **có mặt** ở bộ gen khi BV-BRC trả về ít nhất một dòng như thế cho bộ gen ấy.

Phép thử: với mỗi cặp (thuốc, yếu tố) có ít nhất 5 bộ gen kháng trong nhóm không mang gene danh mục, so tỉ lệ có mặt giữa nhóm kháng và nhóm nhạy bằng
Fisher một phía (hướng: nhiều hơn ở nhóm kháng). Ngưỡng Bonferroni: 0,05 chia cho tổng số cặp được kiểm.

| Mã | Dự đoán | Tin |
|---|---|---|
| GS1 | Phép lấy chạy được: BV-BRC trả về ít nhất một dòng kháng thuốc cho ít nhất 95 phần trăm bộ gen của cohort ngoài | 85 |
| GS2 | **Không cặp nào** vượt ngưỡng Bonferroni | 60 |
| GS3 | Số cặp vượt ngưỡng nhiều nhất là hai | 70 |
| GS4 | Trong mười yếu tố có tỉ lệ chênh lớn nhất, không yếu tố nào là gene mắc phải của lớp thuốc ấy (tức không phải chỗ danh mục của bài bỏ sót một gene đã biết) | 65 |

Quy tắc rỗng: GS2 tới GS4 cần ít nhất 200 cặp (thuốc, yếu tố) được kiểm và ít nhất ba thuốc có từ 5 bộ gen kháng không mang gene danh mục.

Quy tắc đọc: GS2 đạt thì bài được viết rằng một chú giải rộng hơn, do nơi khác chạy, không chỉ ra ứng viên cơ chế nào cho các ô bỏ sót, và vẫn phải viết
rằng điều ấy không loại trừ cơ chế chưa được mô tả. GS2 trượt mà GS4 đạt thì có ứng viên và bài phải báo từng cái, kèm cảnh báo rằng CARD gồm nhiều yếu
tố nội tại nên trùng hợp theo dòng dõi là cách giải thích cạnh tranh. GS4 trượt thì danh mục của bài đã bỏ sót một gene đã biết, và đó là lỗi của bài.

## Điều không được nói

CARD không phải chân lý và phần lớn nội dung của nó là resistome rộng có ở mọi bộ gen; một yếu tố "có mặt" ở đây chỉ nghĩa là đường ống của BV-BRC báo
có. Không cặp nào vượt ngưỡng **không** chứng minh không có cơ chế nào; nó chỉ nói chú giải ấy không chỉ ra ứng viên. Trùng hợp theo dòng dõi (một yếu tố
hay gặp ở một serovar, mà serovar ấy hay kháng) có thể tạo ra ứng viên giả, nên mọi ứng viên phải được xem lại theo serovar.
