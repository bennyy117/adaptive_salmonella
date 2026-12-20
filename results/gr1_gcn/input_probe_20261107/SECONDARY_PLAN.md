# Phân tích tiếp theo sau khi đã xem readout chính, 07/11/2026

Readout chính cho thấy khối gene chưa map có average precision cao hơn khối protein hiện diện đã map trong cả năm thuốc ở thiết kế này. Cần xác định khối gene nào mang tín hiệu đó để chọn bước bổ sung dữ liệu. Đây là câu hỏi khám phá được đặt **sau khi xem kết quả chính**, không phải giả thuyết độc lập đã chốt từ đầu.

Giữ nguyên các fold, mô hình, tiền xử lý, ngưỡng và nhãn xáo của thí nghiệm chính. Tách đúng hai biểu diễn theo mapping có sẵn:

1. `no_query_gene_presence`: 16.077 gene chưa có trình tự đại diện (`no_query_sequence`).
2. `queried_unmapped_gene_presence`: 1.236 gene có truy vấn nhưng không được chấp nhận mapping (`no_confident_hit` hoặc `ambiguous_homology`).

Các gene của hai khối rời nhau và hợp lại đúng khối `unmapped_gene_presence` cũ. Chạy cả nhãn thật và một nhãn xáo cố định như đối chứng chính. Không chọn gene theo hệ số, không thay C, class weight, seed hoặc ngưỡng khi thấy kết quả. Lưu toàn bộ dự đoán OOF và metrics của cả hai nhóm, kể cả khi không có tín hiệu.

Đối chiếu thêm sự hiện diện của gene trong sáu genome đã dùng lấy protein: sự hiện diện chỉ cho thấy khả năng thu thập đầu vào, không xác nhận đã nối được Roary cluster với đúng CDS. Giữ nguyên các giới hạn về dòng vi khuẩn, mapping dựa trên genotype toàn cohort, và số chiều/regularization. Không dùng các readout này làm bằng chứng phát hiện gene nhân quả hoặc là GCN đã cải thiện.
