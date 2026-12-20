# Tiền đăng ký đêm thứ năm mươi sáu: chín ứng viên của đêm 54, lỗi nằm ở đâu và đọc thô có xác nhận không

Viết 12/12/2026 lúc 00:25 giờ máy (`date` in ra 00:25:45 ngay trước khi tạo tệp), **trước khi** lấy bản ghi BioSample hay đọc thô của bất kỳ lượt chạy
nào trong đợt này.

## Câu hỏi

Đêm 54 tìm được chín bản ghi hợp kiểu hình của hàng xóm ở mọi ô phân biệt. Hai câu hỏi còn lại về chúng:

1. **Lỗi nằm ở đâu?** Nếu serovar ghi ở BioSample của NCBI (do nơi gửi mẫu nhập, độc lập với BV-BRC) **trùng** serovar của bản ghi BV-BRC, thì cái sai
   nằm trước cả hai cơ sở dữ liệu, như ở lô FDA 2012 (8 trên 8 BioSample còn nguyên, đêm 41). Nếu BioSample lại trùng **bộ gen**, thì BV-BRC nhập sai.
2. **Đọc thô có xác nhận không?** Bản lắp ráp có thể bị trộn. Nếu đọc thô của lượt chạy mang đúng các gene mà bản lắp ráp gọi, ở độ sâu bình thường chứ
   không phải vết, thì bộ gen ấy thật sự là ADN đã được giải trình tự, không phải tạp nhiễm thiểu số.

## Định nghĩa

Ứng viên: chín bản ghi trong `results/lang_gieng_csdl_20270111/part_go_hau_nghiem_console.txt`. BioSample lấy qua E-utilities của NCBI theo mã BioSample
trong bảng quét đêm 46; serovar của BioSample đọc từ các thuộc tính `serovar`, `serotype`, `strain` (chuẩn hoá tên như các đêm trước, kể cả dạng công thức
kháng nguyên). Đọc thô: lấy tối đa 800.000 đọc đầu của lượt chạy qua ENA, đếm k-mer 31 trùng từng họ gene AMRFinderPlus như đợt doc_tho, ngưỡng 15 trên 70
để gọi là có; neo một bản sao là mdsA và mdsB (cần ít nhất 50 đọc) như luật cũ. **Độ sâu bình thường** nghĩa là số đọc trùng họ gene ấy ít nhất 0,5 lần số
đọc trung bình của mdsA và mdsB.

| Mã | Dự đoán | Tin |
|---|---|---|
| GQ1 | Ít nhất 7 trong 9 BioSample có trường serovar đọc được | 70 |
| GQ2 | Trong số đọc được, serovar BioSample trùng serovar bản ghi BV-BRC ở ít nhất 80 phần trăm | 65 |
| GQ3 | Có ít nhất một ứng viên mà serovar BioSample trùng **bộ gen** chứ không trùng bản ghi | 30 |
| GQ4 | Với hai ứng viên mạnh nhất (nhiều ô phân biệt nhất), mọi họ gene mà bản lắp ráp gọi đều có trong đọc thô ở độ sâu bình thường | 75 |

Quy tắc rỗng: GQ2 cần ít nhất 5 BioSample đọc được serovar; GQ4 cần cả hai lượt chạy có neo mdsAB đạt 50 đọc; thiếu thì không phải phép thử.

Quy tắc đọc: GQ2 đạt và GQ3 trượt thì cái sai nằm trước cả hai cơ sở dữ liệu, giống lô FDA 2012, và khuyến nghị của bài phải nhắm vào khâu nộp chứ không
phải khâu nhập. GQ3 đạt thì ít nhất một phần là lỗi nhập liệu của cơ sở dữ liệu. GQ4 trượt thì bản lắp ráp của ứng viên ấy không đáng tin và ca ấy phải
rút khỏi danh sách.

## Điều không được nói

BioSample cũng do con người nhập, nên BioSample trùng bản ghi không chứng minh mẫu đúng; nó chỉ nói hai bản ghi cùng nguồn. Đọc thô xác nhận ADN đã giải
trình tự, không nói gì về ống nghiệm nào đã được thử thuốc. Chín ứng viên là chọn hậu nghiệm từ đêm 54, nên mọi kết quả ở đây mô tả chính chúng, không
suy rộng ra cơ sở dữ liệu.
