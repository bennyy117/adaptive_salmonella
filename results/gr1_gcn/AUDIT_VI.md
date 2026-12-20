# Kiểm chứng kết quả GCN GR1

Kiểm tra lại 10 checkpoint trên **2.340 lượt dự đoán test** (234 mẫu × 5 thuốc × 2 bài toán). Đây không phải 2.340 genome độc lập hay một tập kiểm chứng mới. Không huấn luyện lại, không chọn cấu hình hoặc ngưỡng theo test.

## Kết quả kiểm chứng

Đạt: hash đầu vào và nhãn gốc, đối chiếu MIC với bảng nguồn, split không trùng accession, scaler chỉ fit train, đủ 200 epoch, checkpoint tại validation loss thấp nhất, dự đoán và metrics khớp các file đã lưu. Chi tiết sai số tính toán và hash checkpoint ở `audit_validation.json`.

## Phân loại và baseline

Baseline là nhãn chiếm đa số **trên train**, đánh giá trên cùng test. Ngưỡng GCN giữ 0,5.

| drug | n_positive | n_predicted_positive | accuracy | majority_accuracy | accuracy_minus_majority | recall | f1 | balanced_accuracy | auroc |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| AMP | 40 | 12 | 0.8547 | 0.8291 | 0.0256 | 0.2250 | 0.3462 | 0.6048 | 0.7891 |
| AUG | 28 | 4 | 0.8803 | 0.8803 | 0.0000 | 0.0714 | 0.1250 | 0.5309 | 0.8346 |
| AXO | 14 | 0 | 0.9402 | 0.9402 | 0.0000 | 0.0000 | 0.0000 | 0.5000 | 0.6692 |
| CHL | 25 | 0 | 0.8932 | 0.8932 | 0.0000 | 0.0000 | 0.0000 | 0.5000 | 0.8478 |
| FOX | 14 | 0 | 0.9402 | 0.9402 | 0.0000 | 0.0000 | 0.0000 | 0.5000 | 0.6494 |

AXO, CHL, FOX không dự đoán nhãn 1 nào. Accuracy cao ở các thuốc này bằng baseline đa số, nên không chứng minh mô hình phát hiện được nhãn 1. AUROC mô tả thứ hạng xác suất và không thay thế recall tại ngưỡng 0,5.

## Hồi quy MIC và baseline

Mean và median đều tính từ **MIC train**. Mean là đối chứng cho MSE/RMSE; median là đối chứng cho MAE. Tất cả sai số dưới đây tính trên đơn vị mg/L như lượt train gốc.

| drug | mae | median_baseline_mae | mae_reduction_vs_median | rmse | mean_baseline_rmse | rmse_reduction_vs_mean | r2 |
| --- | --- | --- | --- | --- | --- | --- | --- |
| AMP | 5.0492 | 5.4060 | 0.3568 | 9.4371 | 11.6268 | 2.1896 | 0.3412 |
| AUG | 3.3697 | 3.1239 | -0.2458 | 6.3052 | 8.1310 | 1.8257 | 0.3986 |
| AXO | 1.2944 | 1.0107 | -0.2837 | 3.9566 | 4.5176 | 0.5610 | 0.2307 |
| CHL | 3.8729 | 3.8632 | -0.0096 | 6.0922 | 7.7697 | 1.6775 | 0.3852 |
| FOX | 2.8495 | 2.2949 | -0.5546 | 5.6798 | 6.7003 | 1.0205 | 0.2814 |

Cột reduction dương nghĩa là GCN có sai số thấp hơn baseline tương ứng. Đây là mô tả một split; chưa có kiểm định khác biệt hay bằng chứng tổng quát hóa sang quần thể mới. MIC nguồn là bảng số được bài báo phân phối; kiểm chứng này không khôi phục dấu censoring hoặc xác nhận cách đo AST. Không suy ra chất lượng lâm sàng từ các metrics này.

## Trùng biểu diễn graph

| drug | n_test | test_graph_seen_in_train |
| --- | --- | --- |
| AMP | 234 | 28 |
| AUG | 234 | 28 |
| AXO | 234 | 37 |
| CHL | 234 | 29 |
| FOX | 234 | 35 |

Accession train/test khác nhau nhưng một số graph sau mapping có cùng signature. Không loại các mẫu này hay thay split sau khi đã xem kết quả; ghi rõ đây là giới hạn của phép đánh giá. Chỉ 812/18.125 gene map vào 810 protein; chưa tái lập bước lọc AMR/VFDB của GR1.

## Chạy lại

```bash
.venv-gr1/bin/python code/gr1_gcn/audit_results.py
```

Script đọc đủ dữ liệu graph trong workspace gốc, phát lỗi nếu phát hiện sai lệch và chỉ ghi bảng audit sau khi cả 10 lượt đạt. Demo 12 mẫu trong `submission_gr1/` minh họa riêng nhánh phân loại AMP.
