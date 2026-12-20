# Phân biệt tác động loss và ngưỡng — 07/11/2026

Chốt sau khi biết kết quả AMP weighted cũ và trước khi tính đối chứng ngưỡng mới hoặc kết quả AUG weighted. Đây là phân tích khám phá sau quan sát, không phải thí nghiệm xác nhận được đăng ký trước độc lập.

Hai thuốc cố định **AMP, AUG**. Với checkpoint native và weighted đã chọn bằng unweighted validation BCE trong từng lượt, so ba quy tắc:

1. Native ở threshold0,5 như cũ.
2. Native ở threshold **tỷ lệ nhãn1 trên train gốc**: AMP139/816, AUG97/816. Chỉ dùng train để định threshold, không dò ngưỡng bằng validation/test.
3. Weighted ở threshold0,5 như kế hoạch huấn luyện.

Lý do chọn quy tắc2: nghiệm lý tưởng của positive-weighted BCE là q=w·p/(1−p+w·p); q≥0,5 tương ứng p≥1/(1+w)=prevalence_train khi w=n0/n1. Đây là quan hệ lý thuyết, không bảo đảm hai GCN hữu hạn có cùng ranking hoặc calibration. Không giả định hạ threshold tương đương huấn luyện lại.

Chỉ phân tích prediction train/validation đã lưu, không chạy inference test. AP/AUROC/BCE tính trên xác suất gốc từng model; hạ threshold chỉ đổi nhãn dự đoán, không đổi score. Báo precision/recall/F1, confusion matrix, số dự đoán dương và số mẫu hai quy tắc bất đồng. Không thêm threshold, chọn quy tắc thắng, tune C/weight/seed, ensemble hoặc calibration sau khi xem kết quả. Giữ cả kết quả âm. Không suy ra cải thiện trên test, bốn thuốc khác hay cohort ngoài.

Ghi hash prediction/config/kế hoạch/mã và nguồn nhãn/split. Kiểm tra độc lập mọi metric, split isolation và ngưỡng lấy đúng train; giữ nguyên file cũ. Tổng hợp AMP/AUG trong báo cáo mới, không ghi đè báo cáo 07/11 trước đó.
