# Đối chứng một thay đổi training loss cho AMP, 07/11/2026

Chốt trước khi huấn luyện mới. AMP là thuốc đầu tiên trong danh sách cố định, cũng là thuốc của seed pilot trước; không chọn từ kết quả family/readout mới. Một lượt seed42, 200 epoch. Đây là pilot khám phá trên dữ liệu đã xem trước đó, chưa phải kiểm chứng độc lập.

Giữ nguyên graph gốc, ba feature node, kiến trúc GR1, ReLU, dropout0,3, Adam lr0,001, batch32, seed42, thứ tự minibatch seed42, split816/117/234, scaler train và ngưỡng0,5. Chỉ thay objective trên train thành BCEWithLogitsLoss với pos_weight bằng số nhãn0 chia số nhãn1 trên train AMP.

Giữ **tiêu chí checkpoint là unweighted validation BCE thấp nhất** như bản gốc, để không thay đồng thời cả cách chọn mô hình. Chạy đủ 200 epoch. Lưu train weighted loss, validation unweighted BCE và trace train/validation mô tả. Không chọn checkpoint theo F1, recall hoặc trace. Không thử thêm trọng số/seed dựa trên kết quả.

Đánh giá checkpoint đã chọn trên train và validation: unweighted BCE, AP, AUROC, F1, recall, precision và phân bố xác suất. Baseline là checkpoint AMP seed42 gốc, suy luận lại trên cùng train/validation. Không suy luận hoặc tính metrics test cho pilot mới. Không thay baseline hoặc gói nộp. Probabilities của weighted loss chưa được coi là calibrated posterior.

Lưu config, nguồn/hash, history đủ 200 epoch, checkpoint best và last để resume chính xác, dự đoán và cả kết quả không cải thiện. Dùng lock chống chạy trùng. Tối đa CPU hai luồng, không GPU, không chi tiền. Không chạy song song với tác vụ nặng khác.

Nguồn phương pháp: [PyTorch BCEWithLogitsLoss](https://docs.pytorch.org/docs/stable/generated/torch.nn.BCEWithLogitsLoss.html). Tăng pos_weight có thể thay đổi tradeoff precision/recall, không bảo đảm cải thiện.
