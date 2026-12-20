# Readout kiểm tra ba feature AMR mới, 07/11/2026

## Thời điểm và câu hỏi

Sau khi khôi phục trình tự và xem catalog, có ba feature mới có homolog đồng thuận loại AMR ở catalog 2026-10-29.1: B6M27_24515 (family blaPSE), B7S82_24940 (fosA7), GXP82_004878 (blaCMY). Các sequence đại diện trùng protein tham chiếu; chưa xác nhận allele/chức năng trong mọi isolate hoặc kiểu hình kháng. Cả ba không đạt bộ lọc STRING hiện tại.

Chốt thử nghiệm trước khi đọc nhãn theo từng gene hoặc chạy readout bổ sung. Đây là nghiên cứu khám phá tiếp nối, không phải kiểm chứng độc lập. Giữ cả fosA7 dù thuốc liên quan catalog không nằm trong năm thuốc chính; không chọn gene theo kết quả readout.

## Thiết kế cố định

Dùng cùng 816 mẫu train và các fold theo signature graph đã lưu trong input_probe_20261107, theo từng thuốc AMP, AUG, AXO, CHL, FOX. Không fit hoặc đánh giá trên validation/test gốc. Baseline là OOF `mapped_protein_presence` nhãn thật đã lưu của thí nghiệm trước; kiểm tra hash và cấu hình trước khi dùng lại.

Readout mới gồm:

1. `recovered_amr_only`: ba feature hiện diện gene nguồn.
2. `mapped_plus_recovered_amr`: 810 feature hiện diện protein gốc cùng ba feature mới.
3. `mapped_plus_shuffled_amr`: 810 feature gốc cùng khối ba feature được xáo như một block, riêng trong fit và evaluation của mỗi fold. Seed bằng 20261107 + thứ tự thuốc nhân 10 + fold. Giữ cấu trúc đồng hiện của ba gene, không dùng nhãn để xáo. Đây là đối chứng bổ sung feature có cùng số chiều, không phải nhãn xáo.

Mọi readout dùng đúng Logistic Regression L2, C=1, liblinear, class_weight=balanced, max_iter=2000, tol=1e-4, seed 42, threshold=0,5. Cột hằng số chỉ lọc trên phần fit. Không thêm scaler cho feature 0/1. Không tối ưu ngưỡng, C hoặc bỏ gene sau khi xem kết quả. Nếu cột cả ba gene đều hằng ở một phần fit, baseline cho readout chỉ AMR dùng prior của phần fit đó và phải được ghi rõ.

Báo average precision (AP), AUROC, F1, recall trên OOF gộp, so sánh cùng mẫu/folds với baseline. Giữ cả thuốc không cải thiện. Không coi các fold là quan sát độc lập để chạy t-test. Không dùng gene importance/association để tuyên bố cơ chế nhân quả hoặc suy ra AST.

## Giới hạn

Ba feature dùng call có/không của cluster gốc cùng chú giải protein đại diện, chưa gọi allele cho từng isolate. Có thể có liên hệ dòng vi khuẩn hoặc đồng kháng. Thêm feature làm thay regularization hiệu dụng, nên đối chứng xáo chỉ giúp kiểm tra sơ bộ, không tách mọi yếu tố. Đây vẫn là readout tuyến tính chẩn đoán, chưa phải mô hình GCN cải tiến hay kiểm chứng ngoài. Không sửa checkpoint/kết quả cũ, không sửa slide. CPU một luồng, không GPU hoặc trả phí.
