# Đối chứng ngưỡng AMP sau pilot weighted

Ngày 07/11/2026. **Chỉ đổi ngưỡng của checkpoint gốc đã đạt F1 validation 0.7660, gần bản weighted 0.7895.** Vì vậy, kết quả F1 tăng ở ngưỡng 0,5 của pilot trước chưa đủ để quy toàn bộ lợi ích cho khả năng biểu diễn hoặc ranking tốt hơn.

| rule | threshold | precision | recall | f1 | average_precision | auroc | bce_from_probabilities | tp | fp | fn |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| Gốc, ngưỡng 0,5 | 0.5000 | 0.8889 | 0.4000 | 0.5517 | 0.7633 | 0.9062 | 0.2834 | 8 | 1 | 12 |
| Gốc, ngưỡng theo train | 0.1703 | 0.6667 | 0.9000 | 0.7660 | 0.7633 | 0.9062 | 0.2834 | 18 | 9 | 2 |
| Weighted, ngưỡng 0,5 | 0.5000 | 0.8333 | 0.7500 | 0.7895 | 0.7523 | 0.9144 | 0.2661 | 15 | 3 | 5 |

Ngưỡng mới cố định ở **139/816=0.170343**, chỉ lấy tỷ lệ nhãn1 của train; không dò ngưỡng bằng validation. Validation gồm 117 mẫu,20 nhãn1. Checkpoint và xác suất native giữ nguyên; chỉ thay quyết định `p>=threshold`. AP/AUROC/BCE của hai quy tắc native vì vậy giống nhau.

Native ở ngưỡng theo train tìm đúng **18/20** và báo nhầm **9** mẫu nhãn0. Weighted ở 0,5 tìm đúng **15/20**, báo nhầm **3**. Hai cách có tradeoff khác nhau: weighted có precision cao hơn, native hạ ngưỡng có recall cao hơn trong lượt này. Không coi một cách luôn tốt hơn cho mọi mục tiêu hoặc mọi dữ liệu.

So từng mẫu giữa native theo train và weighted: có 9 quyết định bất đồng. Weighted bỏ sót thêm 3 mẫu nhãn1 mà native gọi đúng, tìm thêm 0 mẫu nhãn1 mà native bỏ sót; loại 6 báo nhầm nhãn0 và thêm 0 báo nhầm mới. Đây là đếm trên cùng 117 mẫu, không phải các cohort khác nhau. Chi tiết ở `decision_changes.csv` và `disagreements.csv`.

Đối chứng này được chốt **sau khi đã biết kết quả AMP weighted**, nên là phân tích khám phá. Không tune threshold trên validation, nhưng cohort/validation đã được xem nhiều lần và đã dùng chọn checkpoint. Chưa đánh giá test hoặc dữ liệu ngoài. Chi tiết cấu hình, source hash, mọi prediction và kiểm tra độc lập ở cùng thư mục; kế hoạch ở [PLAN.md](../PLAN.md).
