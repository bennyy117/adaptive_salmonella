# Kết quả áp dụng kiến trúc GR1 vào dữ liệu bài báo Salmonella

## Phạm vi

Chỉ dùng **1.167 mẫu** và **5 file nhãn nhị phân gốc** (AMP, AUG, AXO, CHL, FOX), commit `e32c4d159772c954339731a35130d67629238d22`. Giữ cách mã hóa nhãn của tác giả. Không dùng dữ liệu huấn luyện/test từ BV-BRC hoặc đầu ra các mô hình trước.

Mỗi mẫu là một graph độc lập. Input node có đúng ba giá trị **degree, average STRING combined score, protein length**. Kiến trúc:

```text
GCN 3→128 → ReLU → GCN 128→128 → ReLU
→ Global Mean Pooling
→ Linear 128→64 → ReLU → Dropout 0.3 → Linear 64→1
```

Adam 0.001, batch 32, 200 epoch, stratified train/validation/test xấp xỉ 70/10/20 (816/117/234), seed 42. Checkpoint chọn theo validation loss thấp nhất, không chọn bằng điểm test. Nhánh phân loại dùng BCEWithLogitsLoss, sigmoid lúc dự đoán và ngưỡng 0.5. Không thêm feature fusion, calibration hoặc ngưỡng tối ưu từ các hướng cũ.

## Điều chỉnh đầu vào

Báo cáo GR1 có protein đã lọc AMR/VFDB cho Klebsiella. Bộ Salmonella được cung cấp dưới dạng ma trận accessory và accession, nên graph ở đây là subgraph STRING suy ra từ **gene hiện diện của từng mẫu**. Có **812 gene → 810 protein** ánh xạ được, khoảng **4.5%** số cột accessory. Mỗi graph trung bình 740.5 node và 17415.7 cạnh.

**Kiến trúc GCN đã chuyển đúng; bước lọc AMR + virulence trong pipeline GR1 chưa được tái lập đầy đủ.** Không coi các protein được map là AMR/VFDB đã xác nhận. Chiều dài protein dùng reference STRING. Degree và average combined score tính lại cho mỗi graph. Chỉ chuẩn hóa theo node thuộc tập train.

## Phân loại trên test

Nhãn 1 là positive class theo đúng file của bài báo; bảng không tái định nghĩa S/I/R.

| Thuốc | Positive test | n test | Accuracy | Precision | Recall | F1 | AUROC | Epoch tốt nhất |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| AMP | 40 | 234 | 0.8547 | 0.7500 | 0.2250 | 0.3462 | 0.7891 | 194 |
| AUG | 28 | 234 | 0.8803 | 0.5000 | 0.0714 | 0.1250 | 0.8346 | 199 |
| AXO | 14 | 234 | 0.9402 | 0.0000 | 0.0000 | 0.0000 | 0.6692 | 23 |
| CHL | 25 | 234 | 0.8932 | 0.0000 | 0.0000 | 0.0000 | 0.8478 | 193 |
| FOX | 14 | 234 | 0.9402 | 0.0000 | 0.0000 | 0.0000 | 0.6494 | 199 |

## Nhánh hồi quy MIC

Cùng backbone, đổi hàm mất mát thành MSE và giữ đầu ra Linear. MIC lấy từ bảng gốc đi kèm bài báo, chuẩn hóa theo train rồi đổi về mg/L khi đánh giá. Không dùng ordinal hoặc phương pháp dự đoán MIC khác.

| Thuốc | n test | MAE (mg/L) | RMSE (mg/L) | R² | Epoch tốt nhất |
| --- | --- | --- | --- | --- | --- |
| AMP | 234 | 5.0492 | 9.4371 | 0.3412 | 199 |
| AUG | 234 | 3.3697 | 6.3052 | 0.3986 | 197 |
| AXO | 234 | 1.2944 | 3.9566 | 0.2307 | 158 |
| CHL | 234 | 3.8729 | 6.0922 | 0.3852 | 197 |
| FOX | 234 | 2.8495 | 5.6798 | 0.2814 | 200 |

## Giới hạn khi đọc kết quả

- Đây là chuyển kiến trúc sang dataset khác, chưa phải tái lập kết quả Klebsiella/Meropenem của báo cáo.
- Đồ thị chỉ phủ một phần các gene gốc; chưa có protein/annotation AMR + virulence cho toàn bộ isolate như đầu vào GR1.
- Graph sau mapping có thể trùng nhau giữa các accession. Có 1045 graph signature khác nhau trên 1.167 mẫu. Split ngẫu nhiên theo báo cáo không chứng minh tổng quát hóa sang dòng mới; kiểm tra trùng graph được lưu riêng.
- Một split, một seed, không tối ưu kiến trúc theo test. Độ chính xác cao vẫn có thể đi kèm recall thấp vì positive class ít.

## Code và đầu ra

- [Hướng dẫn và đối chiếu kiến trúc](../../code/gr1_gcn/README.md).
- `models/`: checkpoint có validation loss tốt nhất, kèm scaler.
- `*_history.csv`, `*_test_predictions.csv`, `*_metrics.json`: quá trình train và kết quả từng thuốc/nhánh.
- `manifest.json`, `splits.csv`, `graph_audit.csv`: nguồn dữ liệu và kiểm tra đầu vào.
- File kiến trúc nguồn: `báo cáo cuối kì gr1.pdf`, trang 42–46.
