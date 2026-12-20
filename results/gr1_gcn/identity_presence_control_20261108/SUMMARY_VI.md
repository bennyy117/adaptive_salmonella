# Baseline protein presence, cùng split AMP — 08/11/2026

Một LR unweighted L2 C=1, liblinear, seed42, train816/validation117. Dùng810 protein presence gốc; sau lọc constant trên train giữ718 cột. Không scaler binary, chọn C/threshold bằng validation hoặc dự đoán test. Đây là baseline bổ sung chốt sau khi identity GCN đã có loss validation tạm thời, không phải xác nhận độc lập.

| split | threshold | n | n_positive | n_predicted_positive | tp | fp | fn | tn | f1 | precision | recall | average_precision | auroc | bce_from_probabilities |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| train | 0.5000 | 816 | 139 | 123 | 115 | 8 | 24 | 669 | 0.8779 | 0.9350 | 0.8273 | 0.9537 | 0.9858 | 0.1184 |
| train | 0.1703 | 816 | 139 | 159 | 125 | 34 | 14 | 643 | 0.8389 | 0.7862 | 0.8993 | 0.9537 | 0.9858 | 0.1184 |
| val | 0.5000 | 117 | 20 | 18 | 17 | 1 | 3 | 96 | 0.8947 | 0.9444 | 0.8500 | 0.8982 | 0.9335 | 0.1648 |
| val | 0.1703 | 117 | 20 | 23 | 18 | 5 | 2 | 92 | 0.8372 | 0.7826 | 0.9000 | 0.8982 | 0.9335 | 0.1648 |

Metrics đầy đủ ở `metrics.csv`; coefficient/intercept/kept mask ở `model_state.npz`, replay trực tiếp bằng matrix multiply và sigmoid đã khớp. Checkpoint GCN dùng minimum validation BCE; LR chỉ fit một cấu hình, không chọn theo validation. Khác regularization/capacity nên so sánh chưa tách riêng tác động topology.

Xem [báo cáo identity GCN và đối chiếu](../identity_pilot_20261108/SUMMARY_VI.md). Nguồn, kế hoạch và hash giữ trong cùng thư mục. Không có prediction test mới.
