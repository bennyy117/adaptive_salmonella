# Baseline hiện diện protein trên cùng split AMP — 08/11/2026

Chốt khi identity GCN đang chạy, đã thấy BCE validation tạm thời giảm khoảng0,1491 nhưng chưa fit hoặc xem score baseline LR này. Đây là đối chứng bổ sung sau quan sát, không phải xác nhận độc lập. Không thay kế hoạch/model GCN đang chạy.

Một Logistic Regression duy nhất, cùng **810 protein presence** gốc, train816/validation117 AMP. OR gene→protein theo mapping gốc và đúng thứ tự STRING. Constant columns chỉ lọc trên train; không scaler cho binary features. L2 C=1, liblinear, class_weight=None (unweighted), max_iter2000, tol1e-4, seed42. Không tune C/seed/feature hoặc dùng validation chọn cấu hình. Dùng helper readout đã đóng băng, chỉ đổi class_weight về None cho objective unweighted.

Chỉ dự đoán train/validation, threshold0,5 và139/816. Báo AP/AUROC/BCE, F1/precision/recall/confusion matrix. Không predict test, fit calibration hoặc ensemble. GCN vẫn chọn checkpoint bằng BCE; LR fit một cấu hình chốt sẵn, không checkpoint theo validation.

Lưu coefficient/intercept và kept-column mask dạngNPZ không pickle; kiểm chứng replay trực tiếp bằng phép nhân matrix và sigmoid, source/hash và mọi metric. Chạy sau GCN, một luồng CPU, không chi phí. So baseline trong báo cáo identity để tránh khẳng định riêng tác dụng STRING; regularization/capacity khác nên chưa phải ablation topology matched-capacity.
