# Nghiên cứu tiếp theo — 07/11/2026

Đợt này đã hoàn tất hai việc: kiểm tra AMR trên toàn bộ protein đại diện đang có và chạy một đối chứng GCN AMP đủ 200 epoch.

1. **Đầu vào:** 3.183 trình tự/2.352 cluster được đối chiếu với catalog cố định. Có 9 cluster AMR thuộc 8 family; 5 family chưa được graph gốc giữ lại chỉ được ghi nhận ở 15/1.167 genome. Nối family vào readout hiện diện protein chưa tăng F1/recall ở cả 5 thuốc; AP thay đổi −0,00040 đến +0,00170. Chưa có cơ sở coi đây là cải tiến hiệu năng. Còn 15.773 cột gene chưa có sequence query, nên annotation AMR chưa đầy đủ. [Báo cáo và bảng kết quả](full_catalog_20261107/SUMMARY_VI.md).

2. **GCN AMP:** chỉ đổi training loss sang pos_weight=677/139, giữ cách chọn checkpoint theo unweighted validation BCE. F1 validation tăng **0.5517 → 0.7895**; recall **0.4000 → 0.7500**; precision **0.8889 → 0.8333**; AP **0.7633 → 0.7523**; BCE **0.2834 → 0.2661**. Checkpoint weighted ở epoch 171. Nhận đúng nhãn1 tăng 8/20 → 15/20, báo nhầm nhãn0 tăng 1 → 3. Đây là kết quả trên 117 mẫu validation, không phải điểm test. [Báo cáo đối chứng GCN](loss_pilot/AMP_posweight_seed42/SUMMARY_VI.md).

Các kiểm tra sequence/family/OOF, replay checkpoint và tính lại metric đã hoàn tất. Kết quả cũ giữ nguyên. Chưa đủ để kết luận hơn mô hình bài báo gốc, cải thiện cả năm thuốc hoặc tổng quát hóa ngoài cohort.

Hướng tiếp theo cần được chốt thành đối chứng riêng: mở rộng sequence/annotation theo từng isolate; bổ sung thông tin gene identity hoặc trình tự mà ba feature hiện tại chưa thể hiện; đánh giá bằng split theo dòng vi khuẩn hoặc cohort ngoài. Nếu nghiên cứu tiếp loss cân bằng lớp, cần xét đồng thời precision, recall, AP và chất lượng xác suất, thay vì chỉ nhìn accuracy hoặc chọn ngưỡng sau khi xem test.
