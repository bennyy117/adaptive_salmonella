# Đối chứng AMP, model seed 7

Đã chạy đủ **200 epoch**, giữ kiến trúc GR1, split và thứ tự minibatch của seed 42. Chỉ đổi RNG mô hình (initialization và dropout). Kế hoạch chốt trước ở [PLAN.md](../PLAN.md). Đây là đối chứng khám phá một thuốc trên cùng dữ liệu đã xem, không phải đánh giá độc lập.

## Train và validation

| model_seed | split | eval_bce | recall | f1 | auroc | n_predicted_positive | probability_max |
| --- | --- | --- | --- | --- | --- | --- | --- |
| 42 | train | 0.3254 | 0.2878 | 0.4061 | 0.8515 | 58 | 0.5234 |
| 42 | val | 0.2834 | 0.4000 | 0.5517 | 0.9062 | 9 | 0.5234 |
| 7 | train | 0.3574 | 0.0000 | 0.0000 | 0.8538 | 1 | 0.5081 |
| 7 | val | 0.3397 | 0.0000 | 0.0000 | 0.9119 | 1 | 0.5067 |

Checkpoint seed 7 được chọn tại epoch **200** bằng validation BCE thấp nhất. Validation BCE seed 7 là **0.3397**, cao hơn hoặc bằng seed 42 (**0.2834**), chênh lệch seed7 − seed42 **+0.0563**. Baseline xác suất train có validation BCE **0.4574**. Đây là so sánh mô tả, chưa có kiểm định hoặc kết luận về generalization.

## Lớp đầu ra ở checkpoint được chọn

Trên 816 mẫu train có **2** unit hoạt động với trọng số cuối dương và **19** unit hoạt động với trọng số cuối âm. Seed 42 có 0 unit dương hoạt động trên cùng train. Xác suất lớn nhất seed 7 trên train là **0.5081**; xác suất khi activation head bằng 0 là **0.4922**.

Không suy ra unit luôn bất hoạt với mọi graph. `activation_trace.csv` ghi trace train mỗi 10 epoch; trace không tham gia chọn checkpoint. Đối chứng thay cả initialization và chuỗi mask dropout nên chưa tách được tác động riêng của từng yếu tố.

![Validation loss và activation theo epoch](seed_control.png)

## Phạm vi kết luận

Chỉ một seed mới và một thuốc; không chọn seed theo test, không đổi loss/ngưỡng hay lấy F1 cao nhất để chọn checkpoint. **Không tính test cho seed 7.** Mô hình và kết quả seed 42 giữ nguyên. Kết quả không đủ để xác nhận hoặc loại bỏ hiện tượng ở các thuốc khác.

## Tái lập và tệp

```bash
.venv-gr1/bin/python code/gr1_gcn/seed_pilot.py
# Nếu bị ngắt sau khi đã lưu checkpoint:
.venv-gr1/bin/python code/gr1_gcn/seed_pilot.py --resume
```

`config.json` ghi hash dữ liệu, code và split; `history.csv` đủ 200 epoch; `best.pt` lưu checkpoint chọn bằng validation; `last.pt` lưu trạng thái resume; `predictions_train_val.csv` và `metrics.json` chỉ có train/validation. `validation.json` xác nhận checkpoint, scaler, metrics và dữ liệu gốc không bị thay đổi.
