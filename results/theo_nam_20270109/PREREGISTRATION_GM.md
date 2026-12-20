# Tiền đăng ký đêm thứ năm mươi hai: bản ghi trái serovar theo năm, theo dự án và theo độ đầy của siêu dữ liệu

Viết 11/12/2026 lúc 22:57 giờ máy (lệnh `date` in ngay trên dòng này trong console của phiên), **trước khi** mở bất kỳ bảng chéo nào giữa trạng thái trái
serovar và năm thu, dự án hay nguồn phân lập. Em cũng viết tệp này **trước khi** chấm đợt GL của đêm 51, nên dự đoán ở đây không dựa vào kết quả ấy.

## Câu hỏi

Phép quét đêm 46 thấy 426 bản ghi trái MLST trong 14.933 bản ghi phân giải được (2,85 phần trăm) của 24.002 bản ghi Salmonella có MLST ở BV-BRC. Đợt này
hỏi ba điều mà bài báo cần trả lời: chuyện ấy **đang giảm hay vẫn còn**, nó **dồn vào vài dự án** hay rải đều, và nó có đi cùng **siêu dữ liệu thưa** không.

## Dữ liệu và định nghĩa

Nguồn duy nhất: `results/quet_csdl_20270103/gg_ban_ghi.csv` (bản đã sửa lỗi đọc ST). Không tải gì thêm. Bản ghi **phân giải được** và **trái** giữ đúng định
nghĩa đêm 46. Năm thu: cột `collection_year`, chỉ giữ 2010 tới 2022. Dự án: `bioproject_accession`, trống coi là một nhóm riêng và bị loại khỏi GM3. Ba dự
án đã biết có sự cố: PRJNA292661, PRJNA284276, PRJNA817369. Nguồn phân lập trống: `isolation_source` rỗng hay thiếu.

| Mã | Dự đoán | Tin |
|---|---|---|
| GM1 | Tỉ lệ trái giảm theo năm thu: hệ số hồi quy logistic theo năm âm, p hai phía dưới 0,05 | 45 |
| GM2 | Chuyện vẫn còn ở hai năm gần nhất có dữ liệu: tỉ lệ trái ở hai năm ấy ít nhất 1,0 phần trăm | 70 |
| GM3 | Sau khi bỏ ba dự án đã biết, phần trái vẫn dồn cục theo dự án: hoán vị nhãn trái trong toàn bộ bản ghi (20.000 lần) cho p dưới 0,01 với thống kê là số bản ghi trái nằm trong năm dự án nhiều nhất | 60 |
| GM4 | Bản ghi có nguồn phân lập trống hay trái nhiều hơn bản ghi có nguồn: tỉ số chênh ít nhất 1,5, Fisher một phía p dưới 0,01 | 55 |

Quy tắc rỗng: GM1 cần ít nhất 2.000 bản ghi phân giải được có năm trong 2010 tới 2022 và ít nhất 60 bản ghi trái trong số ấy; GM2 cần ít nhất 200 bản ghi
phân giải được ở hai năm gần nhất; GM3 cần ít nhất 100 bản ghi trái ngoài ba dự án; GM4 cần ít nhất 500 bản ghi mỗi bên.

Quy tắc đọc: GM1 đạt và GM2 trượt thì đây là tàn dư của thực hành cũ; GM2 đạt thì bài phải nói chuyện này còn đang xảy ra; GM3 đạt thì ngoài ba sự cố đã
biết vẫn còn ổ khác chưa ai mở; GM4 đạt thì trái serovar là một mặt của siêu dữ liệu thưa nói chung, không phải lỗi riêng của trường serovar.

## Điều không được nói

Năm thu không phải năm giải trình tự hay năm nộp; dự án trống không chứng minh gì; nguồn phân lập trống ở BV-BRC có thể do khâu nhập liệu của chính BV-BRC
chứ không phải của phòng gửi mẫu. Trái MLST vẫn không chứng minh nhầm mẫu (đêm 44 cho thấy có tráo nhãn vô hại).
