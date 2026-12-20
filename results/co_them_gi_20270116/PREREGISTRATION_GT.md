# Tiền đăng ký đêm thứ năm mươi chín: cờ trái serovar có cho thêm thông tin gì ngoài chính gene của bộ gen không

Viết 12/12/2026 lúc 12:06 giờ máy (`date` in ngay trên dòng này), **trước khi** chạy bất kỳ mô hình nào trên dữ liệu của đêm 51 có thêm biến gene hay
biến kiểu hình. Không tải gì thêm; chỉ dùng tệp đã có của đêm 51.

## Câu hỏi

Đêm 51 thấy bản ghi trái serovar có ô sai 22,2 phần trăm so với 13,0 phần trăm ở đối chứng. Đêm 56 thấy bộ gen trống gene là thứ làm cho tiêu chí "hợp
hàng xóm" dễ đạt. Vậy câu hỏi người phản biện sẽ hỏi: liên hệ của đêm 51 có phải chỉ vì hai nhóm khác nhau về **lượng gene** (hay **lượng kháng** ghi trên
bản ghi), chứ không phải vì cờ serovar nói lên điều gì về xuất xứ? Nếu đúng vậy thì một chương trình giám sát chỉ cần nhìn gene, không cần phép kiểm
serovar.

## Dữ liệu và định nghĩa

Quần thể: 936 bản ghi đủ dữ liệu của đêm 51 (`results/csdl_sai_goi_20270108/gl_ket_qua_ban_ghi.csv`, cột `du` bằng True): 180 trái, 756 đối chứng.
Kết cục: bản ghi có ít nhất một ô sai (`co_o_sai`). **Lượng gene**: số họ gene của bốn lớp mà phép tìm nhanh gọi có trong bộ gen
(`gl_gene_tung`), xếp năm mức 0, 1, 2, 3, từ 4 trở lên. **Lượng kháng**: số thuốc kháng trong các thuốc đã thử của bản ghi, xếp bốn mức 0, 1, 2, từ 3
trở lên. **Bộ gen trống gene**: lượng gene bằng 0. **Ô bỏ sót**: thuốc mà bản ghi kháng nhưng luật gene nói nhạy.

Mô hình chính: hồi quy logistic của kết cục theo cờ trái và các mức lượng gene (biến giả). Mô hình phụ: thêm các mức lượng kháng. Kiểm định Wald hai phía
cho hệ số của cờ; so sánh độ mạnh bằng chi bình phương tỉ số hợp lý khi bỏ từng khối biến khỏi mô hình chính.

| Mã | Dự đoán | Tin |
|---|---|---|
| GT1 | Mô hình chính: tỉ số chênh hiệu chỉnh của cờ trái lớn hơn 1, p hai phía dưới 0,05 | 55 |
| GT2 | Mô hình phụ (thêm lượng kháng): tỉ số chênh hiệu chỉnh của cờ trái lớn hơn 1, p hai phía dưới 0,05 | 45 |
| GT3 | Trong mô hình chính, khối lượng gene có chi bình phương tỉ số hợp lý lớn hơn của cờ trái | 70 |
| GT4 | Chỉ trong bộ gen trống gene: bản ghi trái có ít nhất một ô bỏ sót nhiều hơn đối chứng, Fisher một phía p dưới 0,05 | 50 |

Quy tắc rỗng: GT1 tới GT3 cần ít nhất 100 bản ghi trái và 400 đối chứng có lượng gene; GT4 cần ít nhất 30 bản ghi trái và 100 đối chứng có bộ gen trống
gene.

Quy tắc đọc: GT1 đạt thì cờ serovar cho thêm thông tin ngoài lượng gene và phép kiểm serovar có chỗ đứng riêng; GT1 trượt thì liên hệ của đêm 51 giải
thích được bằng khác biệt lượng gene giữa hai nhóm, và bài phải nói rằng nhìn gene là đủ. GT2 đạt thì cờ vẫn còn thông tin ngay cả khi biết cả lượng gene
lẫn lượng kháng, tức nó nói về **sự ghép đôi** giữa bộ gen và bản ghi chứ không về số lượng. GT4 đạt thì dạng sạch nhất của tín hiệu lệch (bản ghi kháng,
bộ gen trống) dày hơn ở bản ghi trái.

## Điều không được nói

Hiệu chỉnh theo lượng kháng có thể hiệu chỉnh quá tay, vì lượng kháng một phần là hệ quả của việc bộ gen có thuộc về bản ghi hay không; GT2 trượt vì
thế không chứng minh cờ vô ích. Mẫu là mẫu bệnh chứng theo cờ, nên tỉ số chênh đọc được nhưng tỉ lệ nền thì không. Liên hệ vẫn không phải bằng chứng nhầm
mẫu, và vẫn chưa có xác nhận phòng thí nghiệm nào.
