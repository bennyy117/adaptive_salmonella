# Kiểm tra độ nhạy với seed của AMP weighted — 07/11/2026

Chốt sau khi đã biết AMP/AUG seed42 và đối chứng ngưỡng, trước huấn luyện weighted seed7. Chọn seed7 vì đây là **seed duy nhất khác42 đã có baseline AMP unweighted đủ200 epoch**; baseline đó đã biết có F1 validation bằng0. Lựa chọn này phục vụ đối chứng cặp có sẵn, không phải mẫu seed ngẫu nhiên độc lập hoặc xác nhận không thiên lệch.

Chỉ chạy thêm **một model AMP, model/dropout RNG7, minibatch-order RNG42, 200 epoch**. So cặp với checkpoint AMP seed7 unweighted có sẵn. Giữ graph, ba feature node, scaler AMP train, kiến trúc GR1, ReLU/dropout0,3, Adam lr0,001, batch32, split816/117/234 và threshold0,5. Chỉ đổi training loss sang positive-weighted BCE, weight=677/139 từ train AMP. Không retrain baseline cũ.

Checkpoint vẫn chọn bằng **unweighted validation BCE thấp nhất**, không chọn theo F1/recall. Trace train/validation chỉ mô tả. Lưu best/last, optimizer, dropout/batch RNG, config/source hash; lock chống trùng. CPU tối đa2 luồng, không GPU/chi phí, không song song với job nặng. Không đổi seed/weight sau khi thấy điểm.

Replay native seed7 và weighted seed7 trên train/validation, báo BCE/AP/AUROC/precision/recall/F1 và confusion matrix. **Không tạo prediction test**, không thay model/kết quả chính hoặc tài sản AMP/AUG seed42 đã hoàn tất. Kiểm chứng lại checkpoint/argmin/nguồn độc lập.

Lặp đúng ba quy tắc đã dùng ở seed42: native0,5; native ở train prior139/816; weighted0,5. Không dò threshold trên validation, không thêm calibration, ensemble hoặc seed khác. Dùng các prediction train/validation đã lưu, kế hoạch phân tích ở `results/gr1_gcn/loss_seed_recheck_20261107/PLAN.md`.
