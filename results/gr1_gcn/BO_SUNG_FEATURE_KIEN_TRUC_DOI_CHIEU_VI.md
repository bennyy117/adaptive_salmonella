# Đặc trưng node, kiến trúc và đánh giá mô hình GCN hiện tại

## 1. Feature khởi tạo của node

Mỗi node biểu diễn một protein. Vector đầu vào có đúng ba giá trị:

`x_i = [degree_i, mean_STRING_score_i, protein_length_i]`

| Feature | Cách tính trong code | Thay đổi giữa các mẫu |
| --- | --- | --- |
| Degree | Số protein láng giềng của node trong graph của genome đang xét, trước khi thêm self loop | Có thể thay đổi vì tập protein hiện diện khác nhau |
| Mean STRING combined score | Tổng combined score của các cạnh kề chia cho degree. Gán bằng 0 nếu degree bằng 0 | Tính lại trong graph của từng genome |
| Protein length | Chiều dài chuỗi amino acid của protein tham chiếu từ STRING protein info | Cùng một protein STRING dùng cùng chiều dài tham chiếu |

Một graph có `n` node sẽ có ma trận feature kích thước `n × 3`. Các feature được chuẩn hóa riêng từng cột bằng mean và độ lệch chuẩn tính từ toàn bộ node thuộc tập train. Validation và test dùng lại thống kê đó. Với node cô lập, degree và mean score bằng 0 trước chuẩn hóa.

Sự hiện diện của gene dùng để xác định protein nào có mặt trong graph. Đây không phải feature thứ tư. Đầu vào hiện chưa chứa embedding trình tự, one hot định danh protein, allele hay đột biến theo từng isolate. Có thể kiểm tra phép tính trực tiếp trong [prepare_graphs.py](../../code/gr1_gcn/prepare_graphs.py) và phần chuẩn hóa trong [train.py](../../code/gr1_gcn/train.py).

## 2. Biểu diễn graph và kiến trúc triển khai

Dữ liệu đang dùng gồm 1.167 genome Salmonella từ repository của You và cộng sự. Trong 18.125 cột gene accessory, 812 cột ánh xạ vào 810 protein STRING Salmonella LT2 phiên bản 12.0. Với mỗi genome, các protein tương ứng với gene hiện diện tạo thành một graph riêng. Nếu nhiều gene cùng ánh xạ một protein, protein có mặt khi ít nhất một gene tương ứng hiện diện.

Mức phủ 4,5% dùng mẫu số là toàn bộ cột pangenome. Nếu chỉ xét gene hiện diện trong từng genome, median tỷ lệ có mapping là 33,2%. Hai tỷ lệ này không cho biết bao nhiêu tín hiệu kháng thuốc đã được giữ lại. Node cô lập vẫn có trong graph. GCN sử dụng adjacency không trọng số, thêm self loop và chuẩn hóa đối xứng. Combined score đi vào feature trung bình của node, không trực tiếp làm trọng số cạnh.

| Bước | Phép xử lý | Kích thước đầu ra |
| --- | --- | --- |
| Đầu vào | Ba feature cho mỗi protein | `n × 3` |
| GCN thứ nhất | GCN và ReLU | `n × 128` |
| GCN thứ hai | GCN và ReLU | `n × 128` |
| Tổng hợp graph | Global Mean Pooling | `128` |
| Lớp ẩn | Linear, ReLU, Dropout 0,3 | `64` |
| Đầu ra | Linear | `1` |

Mỗi mô hình có 25.345 tham số. Adam dùng learning rate 0,001, batch size 32 và 200 epoch. Mỗi thuốc có 816 mẫu train, 117 validation và 234 test. Checkpoint có validation loss thấp nhất là checkpoint dùng để đánh giá.

Phân loại dùng BCEWithLogitsLoss, sigmoid khi suy luận và ngưỡng 0,5. Hồi quy dùng một mô hình độc lập có cùng cấu trúc, tối ưu MSE trên MIC chuẩn hóa theo train rồi đổi dự đoán về mg/L. Hiện có năm mô hình phân loại và năm mô hình hồi quy. Đây không phải mô hình đa nhiệm dùng chung trọng số cho hai đầu ra.

Kiến trúc kế thừa báo cáo GR1, với đầu vào điều chỉnh cho Salmonella. Bước lọc protein AMR và độc lực bằng AMRFinder/VFDB của GR1 chưa hoàn thiện trong pipeline này. Vì vậy, đóng góp hiện tại nên mô tả là triển khai và đánh giá cách biểu diễn graph trên cohort Salmonella, chưa phải một kiến trúc GCN mới hoặc bản tái lập đầy đủ GR1.

## 3. Đối chiếu với bài báo nguồn dữ liệu

Bài báo nguồn là You, Tan, Jiang và Zhang, *Developing a Predictive Platform for Salmonella Antimicrobial Resistance Based on a Large Language Model and Quantum Computing*, Engineering 48 (2025), 174–184, [DOI 10.1016/j.eng.2025.01.013](https://www.engineering.org.cn/engi/EN/1159999449047032553).

SARPLLM sử dụng feature accessory gene và core SNP sau bước chọn feature, kết hợp Qwen2 và LoRA. Các số F1 dưới đây là trung bình ở cấu hình 50 feature. Bài báo mô tả cross validation 3 fold lặp 4 lần. GCN hiện tại dùng graph protein và một split train/validation/test cố định với seed 42. Nhãn 0/1 giữ theo file nguồn, không tái mã hóa S/I/R.

| Thuốc | F1 SARPLLM công bố | F1 GCN hiện tại | Recall GCN | AUROC GCN |
| --- | --- | --- | --- | --- |
| AMP | 0,911 | 0,3462 | 0,2250 | 0,7891 |
| AUG | 0,938 | 0,1250 | 0,0714 | 0,8346 |
| AXO | 0,985 | 0,0000 | 0,0000 | 0,6692 |
| CHL | 0,913 | 0,0000 | 0,0000 | 0,8478 |
| FOX | 0,951 | 0,0000 | 0,0000 | 0,6494 |

AUG, AXO và CHL lấy từ hàng SARPLLM trong Table 1 của bài chính. AMP và FOX lấy từ hàng SARPLLM trong Table S4 của [phụ lục gốc](../../1-s2.0-S209580992500030X-mmc1.docx). Các cột GCN lấy từ [classification_audit.csv](classification_audit.csv), trên 234 mẫu test mỗi thuốc, với ngưỡng 0,5. [Code SARPLLM của tác giả](https://github.com/347251369/Antimicrobial-resistance-prediction-in-Salmonella/blob/e32c4d159772c954339731a35130d67629238d22/code/SARPLLM.py) tính F1 từ precision và recall của nhãn 1.

F1 hiện tại thấp hơn các số bài báo công bố. Tuy nhiên, hai bên khác đầu vào và cách đánh giá, nên đây là bảng tham chiếu, chưa phải đối chứng cùng điều kiện. Không thể từ bảng này kết luận chênh lệch có ý nghĩa thống kê hoặc do riêng kiến trúc GCN. Cần chạy lại các phương pháp trên cùng folds để so sánh có kiểm soát. Phần thực nghiệm phân loại được trích ở đây cũng chưa cung cấp một phép đối chiếu MIC tương ứng.

## 4. Điểm mạnh

Mô hình có cấu trúc gọn và cách dựng đầu vào rõ ràng. Có thể lần ngược từ graph đến các protein đã map, gene hiện diện và ba feature của mỗi node. Các graph trong batch xử lý độc lập, chuẩn hóa chỉ dùng tập train, và checkpoint chọn theo validation loss.

Pipeline đã hoàn thành cả phân loại và hồi quy cho năm thuốc. Việc chạy lại mười checkpoint tái tạo đủ 2.340 lượt dự đoán test đã lưu. Hồi quy có RMSE thấp hơn baseline mean train ở cả năm thuốc, dù chỉ AMP giảm MAE so với baseline median train.

GCN cho phép đưa quan hệ giữa protein vào quá trình học. Đây là ưu điểm về khả năng biểu diễn. Muốn khẳng định các cạnh graph giúp dự đoán tốt hơn, cần so sánh với phiên bản bỏ cạnh hoặc các mô hình đơn giản dùng cùng dữ liệu.

## 5. Điểm yếu

Khả năng phát hiện nhãn 1 còn thấp. AMP chỉ nhận ra 9/40 mẫu nhãn 1 trên test, AUG nhận ra 2/28; AXO, CHL và FOX bỏ sót toàn bộ mẫu nhãn 1 tại ngưỡng 0,5. Accuracy cao ở ba thuốc sau bằng baseline luôn đoán nhãn 0. Hiện tượng bỏ sót cũng xuất hiện trên train, nên chưa thể quy toàn bộ kết quả yếu cho khác biệt train và test.

Đầu vào chỉ phủ một phần các gene và chưa có allele hoặc đột biến theo isolate. Ba feature tổng quát có thể chưa phân biệt tốt những cơ chế kháng cụ thể. Đây là giả thuyết cần kiểm tra bằng ablation. Bước chọn protein AMR và độc lực của GR1 cũng chưa tái lập đầy đủ.

Có 28 đến 37 graph test trùng signature với train tùy thuốc. Một split và một seed chính chưa đo được độ ổn định hoặc khả năng tổng quát hóa sang dòng vi khuẩn mới. Lần thử AMP seed 7 có một số unit dương hoạt động trở lại nhưng F1 validation vẫn bằng 0. Các phân tích hiện tại chưa xác định được một nguyên nhân duy nhất.

Với hồi quy MIC, AXO còn 28/234 dự đoán âm và dữ liệu nguồn chưa khôi phục được các dấu giới hạn của phép đo. Kết quả trên một split chưa đủ để xác nhận chất lượng sử dụng thực tế.

## 6. Đề xuất cho nghiên cứu tiếp theo

Ưu tiên trước hết là hoàn thiện đầu vào protein trên toàn bộ cohort, kiểm tra mapping và đối chiếu chú giải AMR/VFDB. Sau đó thử bổ sung feature gene kháng, allele, đột biến hoặc embedding trình tự. Mỗi hướng cần có đối chứng riêng để xác định thông tin nào có ích.

Về kiến trúc, có thể lần lượt bỏ từng feature, bỏ cạnh, dùng combined score làm trọng số, hoặc so sánh mean pooling với sum và attention pooling. Việc lấy trung bình có thể làm giảm tín hiệu của số ít node, nhưng hiện chưa có ablation chứng minh điều này xảy ra trong mô hình. Các thay đổi ở ReLU và hàm mất mát có trọng số cũng cần kiểm tra riêng, thay vì mặc định chúng sẽ khắc phục lỗi bỏ sót.

Về đánh giá, cần chốt split mới trước khi huấn luyện, gom graph trùng vào cùng fold và bổ sung split theo dòng vi khuẩn nếu có thông tin phù hợp. Lặp nhiều seed và cross validation để báo cáo trung bình, độ dao động và khoảng tin cậy. Baseline, GCN và phương pháp bài báo nếu chạy lại phải dùng cùng folds. Feature selection, cân bằng lớp và chọn ngưỡng chỉ diễn ra trong train/validation của từng fold. Đọc F1, recall, balanced accuracy và AUPRC bên cạnh AUROC.

Với MIC, có thể thử log₂ MIC, đầu ra dương và cách xử lý số đo có dấu giới hạn nếu khôi phục được thông tin gốc. Chỉ kiểm tra dữ liệu ngoài sau khi ổn định pipeline. Tập test hiện tại đã được xem kết quả, vì vậy không xem nó là kiểm chứng độc lập cho các cải tiến tiếp theo. Các hướng trên là đề xuất nghiên cứu, chưa có kết quả huấn luyện mới.

## Nguồn đối chiếu

[Mã dựng graph](../../code/gr1_gcn/prepare_graphs.py), [mã mô hình](../../code/gr1_gcn/train.py), [manifest](manifest.json), [báo cáo kiểm chứng](AUDIT_VI.md), [phân tích lỗi](diagnostics/DIAGNOSIS_VI.md), [bảng hồi quy](regression_audit.csv), [kiến trúc nguồn GR1](<../../báo cáo cuối kì gr1.pdf>) trang 42–46, bài báo You và cộng sự cùng phụ lục Table S4. Các mô hình và kết quả từ những hướng nghiên cứu cũ trong workspace không dùng làm kết quả của GCN hiện tại.
