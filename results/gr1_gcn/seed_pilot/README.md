# Đối chứng RNG của GCN GR1

Lượt thử đã chốt trước: AMP, model seed 7, 200 epoch; kiến trúc, loss, split và thứ tự minibatch giữ như lượt gốc. Chỉ đo train/validation, không tính test cho seed mới. Đọc [kế hoạch](PLAN.md).

Đã hoàn tất 200 epoch. Đọc [báo cáo kết quả](AMP_seed7/SUMMARY_VI.md), [bảng đối chiếu](AMP_seed7/comparison.csv) và [kiểm tra replay](AMP_seed7/verification.json). Tiến độ cuối và lịch sử nằm trong `AMP_seed7/status.json`, `AMP_seed7/history.csv`; checkpoint được chọn là `AMP_seed7/best.pt`.

Seed 7 có 2 unit dương hoạt động trở lại trên train, nhưng validation BCE 0,3397 cao hơn seed 42 (0,2834); validation F1 tại 0,5 bằng 0 dù AUROC 0,9119. Vì vậy việc khôi phục hoạt động của một số unit dương chưa đủ để cải thiện phân loại ở ngưỡng gốc trong đối chứng này. Chưa tách được ảnh hưởng initialization, dropout, thời gian học hoặc đầu vào.

```bash
.venv-gr1/bin/python code/gr1_gcn/seed_pilot.py
# Chỉ dùng sau khi lượt chạy trước đã bị ngắt:
.venv-gr1/bin/python code/gr1_gcn/seed_pilot.py --resume
# Replay checkpoint trong một tiến trình riêng sau khi hoàn tất:
.venv-gr1/bin/python code/gr1_gcn/verify_seed_pilot.py
```

Runner có khóa chống tiến trình trùng, kiểm tra hash config/nguồn khi chạy lại và lưu trạng thái optimizer cùng RNG để resume. Không có lựa chọn đổi seed/epoch hoặc tune ngưỡng trong runner này. Cần môi trường `.venv-gr1` có matplotlib để vẽ biểu đồ cuối lượt.

Không coi đây là đợt kiểm chứng mới hoặc chọn seed tốt nhất để cập nhật kết quả chính. Chẩn đoán trước đó đã xem test seed 42; lượt này kiểm tra một giả thuyết về RNG trên cùng cohort.
