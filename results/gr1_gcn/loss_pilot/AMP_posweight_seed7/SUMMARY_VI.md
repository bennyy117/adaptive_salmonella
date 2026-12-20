# AMP weighted seed7 — 07/11/2026

Đã chạy đủ 200 epoch, model/dropout seed7 và minibatch-order seed42. Chỉ đổi training loss thành BCE với pos_weight=677/139 so với baseline AMP seed7 có sẵn. Chọn checkpoint bằng unweighted validation BCE thấp nhất, tại epoch 198.

F1 validation native seed7 0.0000→weighted 0.6471; recall 0.0000→0.5500; precision 0.0000→0.7857. Native hạ ngưỡng theo train đạt F1 0.7059. Đây là cùng 117 mẫu validation với 20 nhãn1; chưa đánh giá test hoặc chọn best seed làm kết quả chính.

| variant | split | eval_bce | average_precision | auroc | precision | recall | f1 | tp | fp | fn | tn |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| native_seed7 | train | 0.3574 | 0.6517 | 0.8538 | 0.0000 | 0.0000 | 0.0000 | 0 | 1 | 139 | 676 |
| native_seed7 | val | 0.3397 | 0.7373 | 0.9119 | 0.0000 | 0.0000 | 0.0000 | 0 | 1 | 20 | 96 |
| weighted_seed7 | train | 0.3194 | 0.6408 | 0.8548 | 0.7083 | 0.4892 | 0.5787 | 68 | 28 | 71 | 649 |
| weighted_seed7 | val | 0.2759 | 0.7389 | 0.9072 | 0.7857 | 0.5500 | 0.6471 | 11 | 3 | 9 | 94 |

[Báo cáo đầy đủ hai seed, ba quy tắc và biểu đồ](../../loss_seed_recheck_20261107/SUMMARY_VI.md). [Kế hoạch chốt trước](PLAN.md). Config/source hash, history, best/last, optimizer/RNG, prediction train/validation và kiểm chứng replay được lưu trong thư mục này.
