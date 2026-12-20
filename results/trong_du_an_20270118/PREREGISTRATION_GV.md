# Tiền đăng ký đêm thứ sáu mươi mốt: liên hệ có còn khi so sánh **trong cùng một dự án** không

Viết 12/12/2026 lúc 12:32 giờ máy (`date` in ngay trên dòng này), **trước khi** chạy bất kỳ phép phân tầng nào. Chỉ dùng tệp đã có của đêm 51; không tải
gì thêm.

## Câu hỏi

Đêm 51 và 59 đều cho thấy liên hệ giữa cờ trái serovar và ô sai yếu đi khi bỏ PRJNA183848. Đó là dấu hiệu rằng một phần liên hệ nằm **giữa các dự án**:
dự án nào hay có bản ghi trái cũng hay có ô sai, vì những lý do khác (thời kỳ, phòng thí nghiệm, bộ thuốc thử). Phép đo đúng để tách chuyện ấy là so
sánh **trong cùng một dự án**: trong mỗi dự án, bản ghi trái có hay có ô sai hơn bản ghi khớp của chính dự án ấy không.

## Định nghĩa

Quần thể: 936 bản ghi đủ dữ liệu của đêm 51 (`results/csdl_sai_goi_20270108/gl_ket_qua_ban_ghi.csv`, cột `du` bằng True). **Tầng**: giá trị
`bioproject`, bản ghi trống dự án gộp thành một tầng riêng mang tên "(trống)". **Tầng dùng được**: có ít nhất 5 bản ghi trái và 5 bản ghi khớp. Kết cục:
`co_o_sai`. Ước lượng gộp: tỉ số chênh Mantel Haenszel trên các tầng dùng được, kèm kiểm định Mantel Haenszel một phía. Tính đồng nhất: kiểm định
Breslow Day trên cùng các tầng.

| Mã | Dự đoán | Tin |
|---|---|---|
| GV1 | Tỉ số chênh Mantel Haenszel lớn hơn 1 và p một phía dưới 0,05 | 55 |
| GV2 | Tỉ số chênh Mantel Haenszel **nhỏ hơn** tỉ số chênh thô 1,92 | 70 |
| GV3 | Kiểm định Breslow Day không có ý nghĩa (p từ 0,05 trở lên), tức không đủ bằng chứng nói các dự án khác nhau về độ lớn | 60 |
| GV4 | Trong các tầng dùng được, số tầng có tỉ số chênh lớn hơn 1 nhiều hơn số tầng có tỉ số chênh nhỏ hơn 1 | 55 |

Quy tắc rỗng: cả bốn cần ít nhất bốn tầng dùng được; GV1 cần tổng ít nhất 60 bản ghi trái trong các tầng ấy. Thiếu thì không phải phép thử.

Quy tắc đọc: GV1 đạt thì liên hệ tồn tại **bên trong** dự án, không phải chỉ là chuyện dự án nào hay sai; đó là lập luận mạnh nhất mà dữ liệu công khai
cho được, và bài phải nêu tỉ số chênh gộp bên cạnh tỉ số chênh thô. GV1 trượt thì bài phải viết rằng liên hệ không tách được khỏi khác biệt giữa các dự
án, và mọi câu về tính chung phải hạ xuống. GV3 trượt thì độ lớn khác nhau giữa các dự án và không được gộp thành một con số.

## Điều không được nói

Phân tầng theo dự án không kiểm soát được những gì thay đổi **trong** một dự án (năm, phòng gửi mẫu, lô). Tầng nhỏ làm ước lượng Mantel Haenszel kém ổn
định, nên khoảng tin cậy phải được in ra chứ không chỉ p. Và như mọi đêm, liên hệ không chứng minh nhầm mẫu.
