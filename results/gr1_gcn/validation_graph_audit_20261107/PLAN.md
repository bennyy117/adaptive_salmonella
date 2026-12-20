# Validation theo trùng graph train — 07/11/2026

Chốt sau khi biết kết quả toàn validation AMP seed42/seed7 và AUG seed42, trước tính subgroup mới. Đây là phân tích sau quan sát, không phải đánh giá độc lập hoặc split mới.

Giữ đúng ba cặp model đã hoàn tất: AMP42, AMP7, AUG42. Chỉ dùng prediction validation đã lưu và split/nhãn/graph audit gốc. Chia validation theo **membership signature gốc có/không có trong train cùng thuốc**. Không trùng membership không có nghĩa là dòng vi khuẩn mới hoặc không có graph đẳng cấu.

Trong mỗi nhóm và trên toàn validation, báo cả ba rule đã chốt: native0,5; native ở prevalence train; weighted0,5. Thêm một baseline lookup cố định: xác suất bằng tỷ lệ nhãn1 của các mẫu train cùng signature nếu có; nếu không có dùng prevalence train toàn cục. Threshold lookup0,5, tie gọi nhãn1. Không dùng nhãn validation để fit baseline, chọn nhóm hoặc ngưỡng.

Báo n, số nhãn1, confusion matrix, F1/precision/recall, AP/AUROC/BCE; nếu nhóm chỉ có một class, AP/AUROC không xác định được ghi NA, recall NA nếu không có nhãn1. Giữ cả nhóm rất nhỏ, không gán CI/p-value hoặc gọi đây là chứng minh leakage-free generalization. Các hàng lặp theo seed/rule dùng cùng mẫu, không phải quan sát độc lập.

Ghi per-sample train support và train positives của lookup, subgroup, score và nguồn/hash. Kiểm chứng độc lập membership, baseline không dùng validation labels, số mẫu mỗi nhóm và metrics. Không inference test, huấn luyện thêm, đổi checkpoint hoặc sửa kết quả cũ.
