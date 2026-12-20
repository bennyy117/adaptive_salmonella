# Tiền đăng ký đêm thứ năm mươi tư: bộ gen của bản ghi trái hợp với kiểu hình của chính nó hay của bản ghi liền kề

Viết 11/12/2026 lúc 23:41 giờ máy (`date` in ngay trên dòng này), **trước khi** lấy kháng sinh đồ của bất kỳ bản ghi liền kề nào.

## Câu hỏi

Đây là phép thử trung tâm của bài, lần đầu chạy ở quy mô cơ sở dữ liệu. Nếu bản ghi trái serovar mang bộ gen của **một bản ghi khác gần đó**, thì ở những
thuốc mà hai bản ghi cho kết quả **khác nhau**, gene của bộ gen phải hợp với kiểu hình của **bản ghi kia**, không phải của chính nó. Đêm 47 đã thấy điều
này ở một dự án (5 ô phân biệt, cả 5 nghiêng về bản kia) nhưng đó là một dự án chọn hậu nghiệm và quá ít ô.

## Định nghĩa

Bản ghi xét: 180 bản ghi **trái MLST** và 756 bản ghi **đối chứng khớp MLST** của đêm 51 (`results/csdl_sai_goi_20270108/gl_ket_qua_ban_ghi.csv`, cột
`du` bằng True), đã có kiểu gene từ phép tìm nhanh và kiểu hình từ BV-BRC. **Liền kề**: bản ghi cùng dự án (hoặc cùng tiền tố mã lượt chạy khi dự án
trống) có số lượt chạy cách 1 hoặc 2 đơn vị, có kháng sinh đồ phòng thí nghiệm ở ít nhất một trong bảy thuốc. Nếu có nhiều bản liền kề, mỗi bản được tính
riêng. **Ô phân biệt**: một thuốc mà bản ghi xét và bản ghi liền kề có kiểu hình khác nhau (một kháng, một nhạy, sau khi gộp trung gian vào kháng). Với
mỗi ô phân biệt, luật gene bảy thuốc cho bộ gen của bản ghi xét hoặc hợp với chính nó, hoặc hợp với bản liền kề (đúng một trong hai, vì hai kiểu hình
khác nhau). Luật gene, điểm gãy và chính sách trung gian giữ nguyên như đêm 51.

| Mã | Dự đoán | Tin |
|---|---|---|
| GO1 | Ở nhóm trái, trong các ô phân biệt, số ô hợp bản liền kề nhiều hơn số ô hợp chính nó, nhị thức một phía p dưới 0,01 | 55 |
| GO2 | Ở nhóm đối chứng, không có thiên lệch ấy: số ô hợp chính nó lớn hơn hoặc bằng số ô hợp bản liền kề | 60 |
| GO3 | Tỉ lệ hợp bản liền kề ở nhóm trái cao hơn ở nhóm đối chứng ít nhất 15 điểm phần trăm, Fisher một phía p dưới 0,01 | 50 |

Quy tắc rỗng: GO1 cần ít nhất 50 ô phân biệt ở nhóm trái; GO2 và GO3 cần ít nhất 50 ô phân biệt ở nhóm đối chứng. Dưới ngưỡng thì không phải phép thử.

Quy tắc đọc: GO1 và GO3 đạt thì bài được nói rằng ở quy mô cơ sở dữ liệu, bộ gen của bản ghi trái hợp kiểu hình của hàng xóm hơn hợp kiểu hình của chính
mình, đúng như giả thuyết lệch bộ gen; GO2 trượt thì phép đo này có thiên lệch nền và kết quả của nhóm trái không đọc được một mình.

## Điều không được nói

Hợp với hàng xóm không chứng minh thư viện bị đổi chỗ: nó cũng hợp với việc hai bản ghi cùng lô có kiểu hình giống nhau vì lý do sinh học, nên GO2 là
phần không thể bỏ. Láng giềng theo mã lượt chạy không phải thứ tự thao tác thật trong phòng thí nghiệm. Bản ghi liền kề không nhất thiết là bản ghi mà bộ
gen thuộc về.
