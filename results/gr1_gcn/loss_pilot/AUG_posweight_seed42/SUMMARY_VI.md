# GCN AUG với positive-weighted BCE

Ngày 07/11/2026. Đã chạy đủ **200 epoch**, model seed42. AUG là thuốc tiếp theo trong danh sách cố định sau AMP, không chọn từ kết quả mới. Tại checkpoint chọn bằng unweighted validation BCE, F1 validation **tăng: 0.1333→0.5833**, recall **0.0714→0.5000**, precision **1.0000→0.7000**.

## Cấu hình giữ cố định

Graph, ba feature `[degree, mean incident STRING score, protein length]`, GR1 GCN 3→128→128, global mean pooling, head 128→64→1, ReLU/dropout0,3, Adam lr0,001, batch 32, model/dropout seed 42, minibatch-order seed 42 và split 816/117/234 giữ như gốc. Scaler chỉ fit train AUG. Chỉ thay training loss bằng `BCEWithLogitsLoss(pos_weight=719/97)` với weight **7.412371**. Số719/97 lấy từ train gốc, không oversample hoặc sửa nhãn.

Chọn checkpoint bằng **unweighted validation BCE thấp nhất**, giữ đúng baseline và pilot AMP; không chọn theo F1, recall hoặc trace. Checkpoint weighted ở epoch **193**. BCE validation giảm **0.2314→0.2119**; AP **0.7679→0.7574**; AUROC **0.9112→0.9105**. Các metric cần được xem cùng nhau.

## Train và validation từ checkpoint đã chọn

| variant | split | eval_bce | average_precision | auroc | precision | recall | f1 | tp | fp | fn | tn |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| native_seed42 | train | 0.2438 | 0.5694 | 0.8924 | 0.6250 | 0.1031 | 0.1770 | 10 | 6 | 87 | 713 |
| native_seed42 | val | 0.2314 | 0.7679 | 0.9112 | 1.0000 | 0.0714 | 0.1333 | 1 | 0 | 13 | 103 |
| weighted_seed42 | train | 0.2300 | 0.5886 | 0.9069 | 0.6949 | 0.4227 | 0.5256 | 41 | 18 | 56 | 701 |
| weighted_seed42 | val | 0.2119 | 0.7574 | 0.9105 | 0.7000 | 0.5000 | 0.5833 | 7 | 3 | 7 | 100 |

Validation chỉ có **117 mẫu,14 nhãn1**: nhận đúng 1/14→7/14, báo nhầm nhãn0 0→3. Mỗi mẫu nhãn1 tương ứng khoảng7,14 điểm phần trăm recall. Các thay đổi là mô tả một thuốc/một seed trên split đã dùng chọn checkpoint, không phải kiểm chứng độc lập.

![Loss validation AUG, giữ cùng tiêu chí checkpoint](loss_control.png)

## Đối chứng ngưỡng và giới hạn

Đối chứng ngưỡng theo train được báo riêng, giúp tránh gán mọi tăng F1 cho huấn luyện lại. Đọc [so sánh ba quy tắc trên AMP/AUG](../../loss_followup_20261107/SUMMARY_VI.md). Quy tắc ngưỡng mới chưa được chọn làm mặc định hoặc thay kết quả chính.

Không đánh giá test, thử thêm weight/seed hoặc đổi checkpoint sau khi thấy F1. Sigmoid weighted chưa được coi là xác suất đã hiệu chỉnh. Hai thuốc với cùng một seed chưa chứng minh hiệu quả ổn định trên toàn bộ năm thuốc hoặc dòng vi khuẩn mới. Cần đối chứng trên nhiều seed/split và dữ liệu tách biệt trước kết luận tổng quát.

Đã replay native/weighted trên train/validation, tính lại metric, kiểm tra đủ 200 epoch, argmin validation BCE, scaler train, pos_weight và trạng thái optimizer/RNG. Dự đoán test mới bằng 0; hash nguồn giữ nguyên. Mọi output ở cùng thư mục; [kế hoạch chốt trước](PLAN.md), `validation.json`, `independent_verification.json` và `final_manifest.json` ghi bằng chứng.
