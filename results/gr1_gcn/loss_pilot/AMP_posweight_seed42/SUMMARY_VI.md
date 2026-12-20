# Đối chứng GCN AMP với trọng số lớp

Ngày 07/11/2026. Đã chạy đủ **200 epoch**, model seed42, trên graph GR1 gốc. Tại checkpoint chọn theo validation BCE không trọng số, **F1 validation tăng: 0.5517 → 0.7895**, recall **0.4000 → 0.7500**. Đây là một pilot AMP trên cùng cohort đã xem trước; chưa phải bằng chứng trên test hoặc dữ liệu ngoài.

Precision validation đổi từ **0.8889 → 0.8333**, AP từ **0.7633 → 0.7523**. Ở ngưỡng0,5, số nhãn1 tìm đúng tăng từ **8/20 lên 15/20**, đồng thời số nhãn0 báo nhầm tăng từ **1 lên 3**. F1/recall tốt hơn trong lượt này không có nghĩa mọi metric cùng cải thiện.

## Chỉ thay một thành phần

Giữ nguyên kiến trúc GCN 3→128→128, global mean pooling, head 128→64→1, ReLU/dropout0,3, graph và ba feature node `[degree, mean incident STRING score, protein length]`. Giữ scaler chỉ fit train, Adam lr0,001, batch32, model/dropout RNG42, minibatch-order RNG42, split816/117/234 và ngưỡng0,5.

Train có **139 nhãn1 và 677 nhãn0**. Thay training objective bằng `BCEWithLogitsLoss(pos_weight=677/139)`, trọng số **4.870504** chỉ suy từ train. Trọng số này nhân phần loss của nhãn1; không oversample hoặc thay nhãn. [Tài liệu PyTorch](https://docs.pytorch.org/docs/stable/generated/torch.nn.BCEWithLogitsLoss.html) giải thích cách dùng `pos_weight` để thay tradeoff precision/recall. Lợi ích trong dữ liệu này phải được xác định bằng thực nghiệm.

**Giữ nguyên tiêu chí chọn checkpoint: validation BCE không trọng số thấp nhất**, không chọn theo F1/recall hoặc trace. Vì vậy objective train có trọng số và criterion chọn model khác nhau một cách có chủ đích để đối chứng với bản gốc. Không so trực tiếp giá trị train weighted loss với train unweighted loss cũ.

## Kết quả từ checkpoint đã chọn

| variant | split | eval_bce | average_precision | auroc | precision | recall | f1 | tp | fp | fn | tn |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| native_seed42 | train | 0.3254 | 0.6186 | 0.8515 | 0.6897 | 0.2878 | 0.4061 | 40 | 18 | 99 | 659 |
| native_seed42 | val | 0.2834 | 0.7633 | 0.9062 | 0.8889 | 0.4000 | 0.5517 | 8 | 1 | 12 | 96 |
| weighted_seed42 | train | 0.3110 | 0.6730 | 0.8606 | 0.7368 | 0.7050 | 0.7206 | 98 | 35 | 41 | 642 |
| weighted_seed42 | val | 0.2661 | 0.7523 | 0.9144 | 0.8333 | 0.7500 | 0.7895 | 15 | 3 | 5 | 94 |

Baseline là suy luận lại checkpoint AMP seed42 gốc, trên cùng train/validation. Checkpoint weighted được chọn tại epoch **171**, có unweighted validation BCE **0.2661**, thấp hơn baseline **0.2834**. Validation có **117 mẫu, 20 nhãn1**, nên mỗi mẫu nhãn1 tương ứng 5 điểm phần trăm recall; các điểm số chỉ là mô tả một lượt.

Trên 816 mẫu train tại checkpoint đã chọn, số unit head hoạt động có trọng số đầu ra dương thay đổi từ **0** ở bản gốc thành **9** ở bản weighted. Đây là quan sát trực tiếp từ activation/weight trong lượt này; chưa chứng minh nó là nguyên nhân duy nhất của khác biệt metric, cũng không suy ra trạng thái unit trên mọi graph.

![Loss và kết quả validation của hai checkpoint](loss_control.png)

Không chỉnh ngưỡng, thử thêm seed/weight, chọn lại checkpoint hoặc đánh giá test sau khi thấy kết quả. Xác suất từ weighted loss chưa được coi là xác suất đã hiệu chỉnh; không khẳng định calibrated risk từ sigmoid. Khác biệt ở một thuốc và một seed chưa đủ kết luận cho bốn thuốc còn lại hoặc dòng Salmonella mới.

Về mặt lý thuyết, nếu mô hình tối ưu đúng weighted BCE ở từng đầu vào và xác suất thật là p, sigmoid tối ưu sẽ là q = w·p/(1−p+w·p). Với w=677/139, q=0,5 tương ứng p≈0,1703 trong mô hình lý tưởng. Đây là phép suy ra từ objective, không phải ước lượng calibration của checkpoint thực tế. Nó giải thích vì sao tăng recall có thể đi cùng giảm precision hoặc BCE không trọng số cao hơn; chưa đủ để tự động diễn giải sigmoid mới như xác suất kháng thực.

## Tái lập và kiểm tra

`config.json` ghi nguồn, hash, pos_weight và cấu hình; `history.csv` có đủ 200 epoch; `activation_trace.csv` ghi các mốc mô tả train/validation, không tham gia chọn model. `best.pt` giữ checkpoint đã chọn; `last.pt` lưu optimizer và RNG để tiếp tục chính xác từ mốc gần nhất. `predictions_train_val.csv` chỉ chứa hai split được phép.

Đã replay cả hai checkpoint trên train/validation, tính lại confusion matrix, F1/recall/precision, AP, AUROC và BCE; kiểm tra argmin validation loss, scaler, weight lấy từ train, trạng thái resume và hash nguồn. **Không tạo prediction test cho pilot**, checkpoint/kết quả chính giữ nguyên. Chi tiết ở `independent_verification.json` và [kế hoạch chốt trước](PLAN.md).
