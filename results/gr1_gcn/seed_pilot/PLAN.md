# Đối chứng RNG mô hình, chốt trước khi chạy

Ngày 25/10/2026. Đây là thử nghiệm khám phá sau khi đã xem kết quả seed 42, không phải kiểm chứng độc lập.

Phạm vi cố định: **AMP, model seed 7**, một lượt 200 epoch. AMP là thuốc đầu tiên trong danh sách đã dùng; lượt này chỉ kiểm tra độ nhạy với RNG, không đại diện cho cả 5 thuốc. Không thử tiếp seed khác dựa trên kết quả của lượt này.

Giữ nguyên dữ liệu graph, split seed 42 (816 train, 117 validation, 234 test), ba node feature, kiến trúc GR1, ReLU, dropout 0,3, BCE không trọng số, Adam 0,001, batch 32, scaler train, ngưỡng 0,5 và chọn checkpoint theo validation BCE thấp nhất. Giữ thứ tự minibatch bằng NumPy generator seed 42 như lượt gốc. Torch seed đổi thành 7 cho initialization và dropout; không thể tách riêng hai ảnh hưởng bằng đối chứng này.

Đầu ra chính là best validation BCE so với seed 42 và baseline xác suất train. Đầu ra phụ: F1/recall tại 0,5 trên train/validation, số unit có trọng số cuối dương đang hoạt động trên train, xác suất lớn nhất. Lưu trace mỗi 10 epoch và tại checkpoint được chọn; dropout tắt khi đo activation. Không chọn checkpoint bằng trace activation hay F1.

**Không tính dự đoán hoặc metrics test cho seed mới.** Không đổi mô hình gốc hoặc gói nộp. Hai seed trên cùng split không đủ để kiểm định thống kê hay kết luận seed tốt hơn cho dữ liệu mới. Giữ cả kết quả âm.

Giới hạn: CPU tối đa hai luồng, không GPU, không dữ liệu ngoài, không chi tiền. Code riêng `code/gr1_gcn/seed_pilot.py`, đầu ra `results/gr1_gcn/seed_pilot/AMP_seed7/`. Nếu bị ngắt, chỉ resume trạng thái đã lưu với cùng config và code; không khởi động job trùng.
