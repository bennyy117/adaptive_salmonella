# Chẩn đoán GCN GR1 sau huấn luyện

Phân tích mô tả từ 5 checkpoint phân loại đã cố định và lịch sử 10 lượt train. Giữ nguyên 1.167 mẫu, split, kiến trúc, BCE/MSE và ngưỡng 0,5. Không huấn luyện mới hay chọn ngưỡng theo test. Các suy luận dưới đây được thực hiện **sau khi đã xem kết quả test**, nên không gọi là kiểm chứng độc lập.

## Mô hình đã học được gì?

| drug | best_epoch | best_val_loss | constant_from_train_val_loss | val_loss_reduction_vs_constant |
| --- | --- | --- | --- | --- |
| AMP | 194 | 0.2834 | 0.4574 | 0.1740 |
| AUG | 199 | 0.2314 | 0.3662 | 0.1349 |
| AXO | 23 | 0.2280 | 0.2265 | -0.0015 |
| CHL | 193 | 0.2923 | 0.3489 | 0.0566 |
| FOX | 199 | 0.2155 | 0.2265 | 0.0110 |

Baseline xác suất hằng số là tỷ lệ nhãn 1 trên **train**, đánh giá BCE trên validation. Reduction dương là loss thấp hơn baseline. Thuốc chưa vượt baseline này: **AXO**. Đây là đối chứng mô tả, chưa có kiểm định khác biệt.

![Lịch sử train và validation](learning_curves.png)

Train loss trong lịch sử được ghi khi dropout hoạt động và trọng số đang cập nhật, nên không lấy khoảng cách giữa hai đường để kết luận quá khớp trực tiếp. Mục tiếp theo chạy lại checkpoint ở eval mode trên cả train và validation để so cùng điều kiện. Baseline hồi quy trong hình dự đoán mean MIC train; MSE tính theo scaler MIC train như lượt gốc.

## Phân biệt xếp hạng xác suất và dự đoán nhãn

| drug | n_predicted_positive_train | recall_train | n_predicted_positive_val | recall_val | eval_bce_gap_val_minus_train |
| --- | --- | --- | --- | --- | --- |
| AMP | 58 | 0.2878 | 9 | 0.4000 | -0.0420 |
| AUG | 16 | 0.1031 | 1 | 0.0714 | -0.0124 |
| AXO | 0 | 0.0000 | 0 | 0.0000 | -0.0010 |
| CHL | 0 | 0.0000 | 0 | 0.0000 | 0.0045 |
| FOX | 0 | 0.0000 | 0 | 0.0000 | 0.0028 |

Các thuốc không dự đoán nhãn 1 nào ngay trên **train** tại ngưỡng 0,5: **AXO, CHL, FOX**. Nếu train cũng bỏ sót nhiều nhãn 1 thì không thể chỉ quy kết quả yếu cho quá khớp train/test. BCE không trọng số có thể giảm khi xác suất phân biệt hai lớp tốt hơn mà vẫn nằm dưới 0,5; AUROC và F1 vì vậy trả lời hai câu hỏi khác nhau. Bảng chỉ mô tả checkpoint hiện có, không chứng minh riêng mất cân bằng hay kiến trúc là nguyên nhân.

![Xác suất train và validation](train_validation_probabilities.png)

`classification_by_split.csv` lưu metrics ở ngưỡng gốc cho đủ train, validation, test. `probability_quantiles.csv` lưu phân vị theo nhãn. Không dùng các bảng này để thay ngưỡng trên tập test đã xem.

## Kiểm tra activation của lớp đầu ra

| drug | active_units | active_positive_weight_units | active_negative_weight_units | inactive_positive_weight_units | samples_with_all_zero_head | probability_at_zero_head |
| --- | --- | --- | --- | --- | --- | --- |
| AMP | 23 | 0 | 23 | 22 | 27 | 0.5234 |
| AUG | 28 | 0 | 28 | 22 | 6 | 0.5010 |
| AXO | 25 | 0 | 25 | 22 | 0 | 0.5005 |
| CHL | 26 | 0 | 26 | 22 | 0 | 0.4661 |
| FOX | 25 | 0 | 25 | 23 | 0 | 0.4616 |

Thuốc không có unit hoạt động với trọng số đầu ra dương trên train: **AMP, AUG, AXO, CHL, FOX**. Activation sau ReLU không âm; nếu mọi unit hoạt động có trọng số đầu ra không dương thì logit trên các mẫu đã kiểm tra không vượt bias cuối. `probability_at_zero_head` là sigmoid của bias, không phải ngưỡng được tune. Với AMP/AUG, một số mẫu có toàn bộ 64 activation bằng 0, nên chúng nhận đúng xác suất từ bias và nhiều dự đoán bị gom vào cùng giá trị.

Đã tái dựng logit từ activation × weight + bias và đối chiếu với forward gốc. Đây là mô tả checkpoint trên train hiện tại; không chứng minh các unit bất hoạt với mọi graph có thể có, hoặc xác định chúng đã bất hoạt từ epoch nào. Không thay initialization hoặc huấn luyện lại từ phát hiện này.

## Độ phủ đầu vào cần diễn giải đúng

812/18.125 là **4,5% số cột gene trong toàn bộ pangenome**. Một genome chỉ có một phần các cột đó. Tính trên gene thực sự hiện diện trong từng genome, tỷ lệ có mapping có median **33.2%**, khoảng **26.1%–38.6%**. Hai tỷ lệ có mẫu số khác nhau; không được diễn giải 4,5% thành việc mỗi genome chỉ giữ lại 4,5% gene hiện diện, hoặc thành tỷ lệ tín hiệu dự đoán được giữ lại.

Mapping vẫn chưa tương đương bước chọn protein AMR/VFDB của GR1. Phân tích hiện tại chỉ kiểm tra độ phủ và đặc tính biểu diễn; chưa chứng minh gene bị bỏ nào gây ra lỗi. Model chỉ nhận ba đặc trưng cấu trúc/chiều dài, chưa có danh tính protein hoặc trình tự trong node feature.

![Chẩn đoán đầu vào và trùng graph](graph_input_diagnostics.png)

## Trùng graph có giải thích toàn bộ lỗi không?

| drug | n_conflicting_signatures | n_samples_in_conflicting_signatures | identical_graph_min_errors | n_errors |
| --- | --- | --- | --- | --- |
| AMP | 4 | 16 | 4 | 117 |
| AUG | 2 | 7 | 2 | 93 |
| AXO | 1 | 4 | 1 | 50 |
| CHL | 4 | 9 | 4 | 88 |
| FOX | 1 | 4 | 1 | 50 |

Với mỗi signature train, lấy số nhãn ít hơn rồi cộng lại cho cột `identical_graph_min_errors`. Đây là số lỗi tối thiểu của một bộ phân loại xác định nếu các mẫu có cùng graph thật sự cho cùng đầu ra, khi mô tả chính các nhãn train đã biết; không phải mô hình dự đoán hoặc ước lượng accuracy trên dữ liệu mới. Các lỗi bắt buộc do trùng signature hiện ít hơn nhiều số lỗi GCN trên train. Vì vậy, những trường hợp trùng signature đã tìm được không đủ để giải thích toàn bộ lỗi. Chưa kiểm tra mọi cặp graph đẳng cấu hay các biểu diễn khác nhau nhưng bị pooling cho cùng đầu ra.

`test_graph_strata.csv` tách mô tả test theo graph đã/chưa xuất hiện trong train. Số mẫu và số nhãn 1 khác nhau giữa hai nhóm; không lấy chênh lệch này làm bằng chứng nhân quả về leakage, không lọc lại test hoặc chọn checkpoint từ nhóm có điểm cao hơn.

## Quyết định cho bước tiếp theo

1. Giữ bản GR1 hiện tại làm mốc cố định. Không tự tăng epoch hoặc thay loss/ngưỡng chỉ vì đã thấy test yếu.
2. Ưu tiên xác định đầu vào protein cần thiết để tương đương GR1; ghi nguồn và tiêu chí mapping trước khi dựng lại graph. Không tự gọi bộ gene hiện tại là AMR/VFDB.
3. Mọi thay đổi đầu vào, loss hoặc ngưỡng phải là thí nghiệm riêng có cấu hình chốt trước. Chọn bằng train/validation; test đã xem chỉ còn vai trò so sánh khám phá trên cùng cohort.

## Tái lập

```bash
.venv-gr1/bin/python code/gr1_gcn/diagnose.py
```

Cần matplotlib bên cạnh môi trường PyTorch hiện có. `validation.json` lưu hash các checkpoint và đầu vào đọc trong lần chạy. Đã chạy lại 5.835 lượt dự đoán (1.167 × 5 thuốc), đối chiếu validation loss và dự đoán test với kết quả gốc; đây vẫn là 1.167 genome cũ.
