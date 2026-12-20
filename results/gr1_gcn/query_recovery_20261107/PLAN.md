# Khôi phục query protein và audit identifier, 07/11/2026

## Mục tiêu

Tiếp tục từ phát hiện 3.441 gene có mặt trong sáu genome nguồn nhưng chưa có query. Kiểm tra có thể khôi phục trình tự đại diện bằng các identifier đã được chú giải rõ trong GFF/FASTA hay không. Không sử dụng nhãn kháng thuốc để lựa chọn nguồn, ghép identifier hoặc chấp nhận homology. Đây là đợt phát triển đầu vào sau khi đã xem thí nghiệm chẩn đoán ngày 07/11, chưa phải kiểm chứng dự đoán độc lập.

## Quy tắc chốt trước khi trích query mở rộng

Chỉ sử dụng sáu archive NCBI đã có, ma trận accessory và mapping gốc. Chỉ xem gene có trạng thái `no_query_sequence` là đối tượng khôi phục. Giữ nguyên tất cả file nguồn và 812 gene đã map.

Ghép CDS qua `ID`/`Parent` của GFF, dùng các identifier literal trong `gene`, `locus_tag`, `old_locus_tag`, `gene_synonym`, `Alias` ở CDS hoặc gene cha. Tách danh sách trước khi URL decode. Không bỏ hậu tố số, không chuẩn hóa locus tag thành tiền tố genome, không gán `group_` theo mức tương đồng tên. Chỉ lấy protein có `protein_id` khớp chính xác FASTA, dài ít nhất 30 aa, không có stop nội bộ và không gắn cờ pseudo.

Một feature phải được gọi có mặt trong chính genome cấp trình tự. Một identifier có nhiều CDS/locus ứng viên trong cùng genome là mơ hồ, kể cả khi hai CDS cùng protein accession hoặc cùng sequence. Giữ tất cả lý do loại.

Chặn thêm các trường hợp hai feature nguồn cùng được gán một CDS khi chúng đều có mặt trong genome. Kiểm tra cả va chạm với query provenance cũ. Nếu thấy va chạm như vậy ở bất kỳ genome nào, không tự chấp nhận feature mới đó ở nguồn khác. Các alias chỉ là ứng viên chú giải tương đương, chưa xác nhận thành viên Roary cluster hoặc allele cho mọi isolate.

Nếu có query qua các bộ lọc, chạy DIAMOND bản có sẵn, database STRING LT2 v12.0 hiện có, identity ≥90%, query/subject coverage ≥80%, E-value ≤1e-10, max targets 10, max HSP 1, very-sensitive, tối đa hai luồng. Hit gần ngang điểm (bitscore ≥95% hit tốt nhất) là mơ hồ. Đợt này yêu cầu mọi sequence đại diện của một feature đều có hit rõ và cùng STRING target; nếu không thì giữ trạng thái không xác nhận. Không hạ ngưỡng theo kết quả.

Lưu candidate provenance và homology riêng. Nếu tạo mapping hợp nhất để mô tả, phải ghi đây là mapping ứng viên thử nghiệm, không thay đầu vào GCN chính. So sánh số node/signature nhưng không tính điểm dự đoán hoặc huấn luyện GCN từ mapping mới trong đợt này.

## Audit giới hạn nguồn

Kiểm tra archive Roary đang có chứa gì; phân biệt Rtab nhị phân với CSV có source Gene ID và FASTA đại diện. Thống kê nhóm identifier, tình trạng query và tính duy nhất của mẫu hình hiện diện gene. Không suy ngược sequence từ presence pattern khi nhiều gene có cùng pattern.

Các truy vấn thử nghiệm công khai theo locus tag chỉ đánh giá khả năng truy xuất metadata. Trả về 0 hoặc lỗi API không chứng minh gene/protein không tồn tại. Không tự liên hệ tác giả hoặc gửi dữ liệu đi dịch vụ khác.

## Tài nguyên và tái lập

Mã và báo cáo trong thư mục riêng. Raw query FASTA/hit lưu ở `data/gr1_gcn/query_recovery_20261107/` đã nằm trong vùng dữ liệu local bỏ qua Git. Lưu hash archive, database, executable và các file đầu vào. Không GPU, không trả phí, không sửa slide/gói nộp hoặc kết quả cũ. Lưu cả kết quả không khôi phục được.

Tài liệu: [NCBI GFF3](https://www.ncbi.nlm.nih.gov/datasets/docs/v2/reference-docs/file-formats/annotation-files/about-ncbi-gff3/), [Roary output files](https://sanger-pathogens.github.io/Roary/#output-files).
