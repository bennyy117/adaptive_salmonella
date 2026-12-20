# Chẩn đoán đầu vào GCN GR1, ngày 07/11/2026

## Kết quả đáng chú ý

Phần gene chưa vào graph vẫn có tín hiệu dự đoán đáng kể. Trong readout tuyến tính trên các fold của train, khối gene chưa map có average precision từ 0,8614 đến 0,9430. Khối hiện diện protein đã map đạt từ 0,7151 đến 0,8143. Kết quả này ủng hộ việc kiểm tra phần thông tin bị bỏ khi dựng graph trước khi tiếp tục thay kiến trúc.

Nhóm chưa có trình tự đại diện cũng giữ được tín hiệu khi kiểm tra riêng. Đồng thời, protein đã map vẫn có khả năng dự đoán trong readout này, nên cần nghiên cứu cả cách GCN sử dụng đầu vào hiện có. Các con số dưới đây thuộc **Logistic Regression chẩn đoán đầu vào**, không thay thế kết quả phân loại hoặc hồi quy GCN đã công bố trước đó.

## Thiết kế thực nghiệm

Với từng thuốc, chỉ dùng 816 mẫu train gốc. Chia ba fold bằng StratifiedGroupKFold, seed 42; graph có cùng signature luôn ở cùng fold. Giữ cùng folds cho mọi biểu diễn. Các mẫu validation và test gốc của thuốc đó không tham gia fit hoặc đánh giá readout mới.

Mô hình cố định là Logistic Regression L2, C=1, solver liblinear, class weight balanced và ngưỡng 0,5. Loại cột hằng số chỉ bằng dữ liệu fit của fold. Feature hiện diện giữ dạng 0/1; riêng tổng hợp graph dùng StandardScaler fit trong fold. Không chọn feature theo nhãn hoặc thay ngưỡng, C, seed sau khi xem điểm. Kế hoạch chính đã lưu trước khi chạy tại [PLAN.md](PLAN.md).

Các biểu diễn là: số node cùng mean và std của ba feature node (7 giá trị); hiện diện 810 protein đã map; hiện diện 17.313 gene chưa map; và toàn bộ 18.125 gene. Phép tổng hợp graph chỉ là readout mô tả, không tương đương embedding từ hai lớp GCN. Nhãn 0/1 giữ đúng các file của tác giả.

Average precision (AP) là cách tính AUPRC dùng trong báo cáo này, không phải diện tích PR theo nội suy hình thang. Metrics tính từ toàn bộ dự đoán out of fold gộp đủ 816 mẫu cho mỗi thuốc. Đây vẫn là cohort cũ, chưa phải kiểm chứng độc lập trên dữ liệu mới.

## Tín hiệu trong từng biểu diễn

Average precision:

| Thuốc | Tổng hợp graph | Protein đã map | Gene chưa map | Toàn bộ gene |
| --- | --- | --- | --- | --- |
| AMP | 0,5415 | 0,7994 | 0,9019 | 0,9015 |
| AUG | 0,4463 | 0,8143 | 0,9302 | 0,9303 |
| AXO | 0,1812 | 0,7826 | 0,9430 | 0,9424 |
| CHL | 0,4092 | 0,7235 | 0,8614 | 0,8595 |
| FOX | 0,1860 | 0,7151 | 0,9275 | 0,9247 |

F1 tại ngưỡng cố định 0,5:

| Thuốc | Tổng hợp graph | Protein đã map | Gene chưa map | Toàn bộ gene |
| --- | --- | --- | --- | --- |
| AMP | 0,6225 | 0,7596 | 0,8487 | 0,8444 |
| AUG | 0,5606 | 0,8159 | 0,8923 | 0,8866 |
| AXO | 0,2764 | 0,7156 | 0,8750 | 0,8842 |
| CHL | 0,4830 | 0,6765 | 0,8555 | 0,8488 |
| FOX | 0,3118 | 0,6387 | 0,8687 | 0,8687 |

Khối gene chưa map đạt AP cao hơn khối protein đã map ở cả năm thuốc trong thiết kế này. Tuy nhiên, các khối khác số chiều và mức regularization hiệu dụng. Chênh lệch không phải bằng chứng nhân quả rằng loại một gene cụ thể đã gây lỗi GCN. Chênh lệch rất nhỏ giữa toàn bộ gene và riêng gene chưa map cũng chưa chứng minh việc loại các gene đã map giúp mô hình tốt hơn.

Hiện diện protein đã map đạt F1 từ 0,6387 đến 0,8159. Điều này cho thấy đầu vào đang giữ lại vẫn có tín hiệu để readout tuyến tính học. Không so trực tiếp các giá trị CV này với điểm test GCN cũ: loss, mô hình và cách đánh giá khác nhau.

## Tách nguyên nhân chưa có protein

Audit mapping toàn bộ 18.125 cột:

| Trạng thái | Số gene |
| --- | --- |
| no_query_sequence | 16077 |
| no_confident_hit | 1229 |
| ambiguous_homology | 7 |
| accepted | 812 |

Chỉ có 2.048 gene có trình tự đại diện để thử so khớp. Trong số này, 812 gene được chấp nhận mapping. Vì vậy, 4,5% cột được giữ trong graph không chỉ phản ánh mức khớp STRING, mà còn phụ thuộc mạnh vào bước thu thập và nối trình tự đầu vào. Không nên xem mọi gene chưa vào graph là đã được so khớp và bị STRING loại.

Sau khi xem kết quả chính, đặt thêm câu hỏi về hai nhóm gene chưa map và chốt [SECONDARY_PLAN.md](SECONDARY_PLAN.md) trước khi chạy các readout thứ cấp. Đây là phân tích khám phá phát sinh, không được gộp thành giả thuyết đã chốt từ đầu.

| Thuốc | AP chưa có query | AP có query nhưng chưa map | F1 chưa có query | F1 có query nhưng chưa map |
| --- | --- | --- | --- | --- |
| AMP | 0,9019 | 0,8125 | 0,8529 | 0,7466 |
| AUG | 0,9310 | 0,7897 | 0,8866 | 0,7671 |
| AXO | 0,9422 | 0,8519 | 0,8750 | 0,7317 |
| CHL | 0,8644 | 0,7394 | 0,8555 | 0,7463 |
| FOX | 0,9279 | 0,7898 | 0,8687 | 0,7097 |

Nhóm chưa có query giữ được AP cao trên cả năm thuốc. Đây là cơ sở để ưu tiên khôi phục trình tự đại diện cho nhóm này. Nhóm đã có query nhưng chưa được chấp nhận mapping cũng có tín hiệu, nên về sau cần kiểm tra phạm vi tham chiếu và tiêu chí homology. Chưa có cơ sở để tự hạ ngưỡng mapping hoặc gọi các gene này là gene AMR đã xác nhận.

Sáu genome đã lấy protein có tổng cộng 5.489 gene accessory hiện diện theo ma trận gốc:

| Tình huống trong 16.077 gene chưa có query | Số gene |
| --- | --- |
| Có mặt trong sáu genome đã lấy protein | 3441 |
| Chưa có mặt trong sáu genome đó | 12636 |

3.441 gene có mặt theo ma trận nhưng vẫn chưa có query cần được kiểm tra ở bước nối Roary cluster với đúng CDS/protein. Sự hiện diện chưa xác nhận rằng chú giải NCBI hiện tại có cùng identifier với bản Roary gốc. Các nguyên nhân có thể gồm khác cách đặt tên, thiếu chú giải hoặc các bộ lọc trình tự; audit hiện chưa tách được hết. 12.636 gene còn lại chưa xuất hiện trong sáu genome nguồn, nên cần mở rộng dữ liệu đại diện nếu muốn bao phủ chúng. Có 2.034 cột mang tên `group_`, và tất cả hiện chưa có query; đây là vấn đề provenance/identifier, chưa phải một nhóm chức năng sinh học đã được xác nhận.

## Đối chứng và kiểm chứng

Giữ một lần xáo nhãn cố định trong train theo từng thuốc, dùng lại folds và cấu hình. AP ở hai readout đối chứng chính:

| Thuốc | Tỷ lệ nhãn 1 | AP protein, nhãn xáo | AP toàn gene, nhãn xáo |
| --- | --- | --- | --- |
| AMP | 0,1703 | 0,1654 | 0,1877 |
| AUG | 0,1189 | 0,1403 | 0,1179 |
| AXO | 0,0613 | 0,0592 | 0,0585 |
| CHL | 0,1078 | 0,1034 | 0,1102 |
| FOX | 0,0613 | 0,0475 | 0,0461 |

Nhãn xáo không giữ được mức điểm cao của nhãn thật. Một lần xáo chỉ là sanity check, chưa phải phân phối hoán vị hoặc phép kiểm định ý nghĩa thống kê. Negative control của hai nhóm thứ cấp cũng được lưu trong [secondary/metrics.csv](secondary/metrics.csv).

Baseline prior lấy tỷ lệ nhãn 1 trên phần fit của từng fold. Khi gộp OOF, prior có thể khác nhẹ giữa các fold nên AP của baseline không nhất thiết bằng chính xác tỷ lệ nhãn 1 toàn train. Baseline này có F1 bằng 0 ở cả năm thuốc tại ngưỡng 0,5.

Đã kiểm tra lại 55 tổ hợp metrics từ dự đoán lưu, đối chiếu đủ nhãn và accession, và xác nhận không có graph signature qua fold. Có 44.880 lượt dự đoán OOF qua tất cả biểu diễn/đối chứng, cùng sử dụng lại 816 mẫu train mỗi thuốc; đây không phải 44.880 mẫu độc lập. Tổng cộng 150 lượt fit Logistic Regression và 15 lượt baseline prior, không có cảnh báo hội tụ. Sáu kiểm tra counterexample cho pipeline và hai kiểm tra phân hoạch mapping đều đạt. Hash của dữ liệu, checkpoint, split và kết quả GCN gốc được giữ nguyên. Xem [independent_verification.json](independent_verification.json).

## Hướng nghiên cứu có căn cứ hơn sau lượt này

Ưu tiên khôi phục cầu nối từ Roary cluster đến trình tự CDS/protein. Trước hết kiểm tra 3.441 gene đã có mặt trong sáu genome nguồn nhưng thiếu query. Sau đó mở rộng tập đại diện cho 12.636 gene chưa được các genome này bao phủ. Mỗi trình tự cần lưu genome nguồn, identifier, tiêu chí ghép và hash; hiện diện trong ma trận chưa đủ để xác nhận đúng sequence của cluster.

Song song, cần thiết kế ablation phân biệt hai yếu tố: feature node có thêm định danh protein hay không, và loss có cân bằng lớp hay không. Giữ nguyên số lớp GCN, pooling, optimizer, seed và tiêu chí checkpoint để tránh quy một thay đổi đồng thời cho nhiều nguyên nhân. Hiện chưa chạy các GCN mới này, chưa chứng minh embedding protein hoặc thay loss sẽ cải thiện kết quả.

Khi đầu vào ổn định, dùng đánh giá theo dòng vi khuẩn và dữ liệu ngoài. Các folds hiện chỉ chặn graph trùng, chưa loại mọi tương quan dòng vi khuẩn. Mapping cố định cũng dùng genotype của toàn cohort. Không dùng điểm readout hiện tại để tuyên bố vượt bài báo gốc hoặc chất lượng ứng dụng thực tế.

## Nguồn và tái lập

Dữ liệu và nhãn gốc nằm trong `data/gr1_gcn/`, commit nguồn e32c4d159772c954339731a35130d67629238d22. Mã [probe.py](../../../code/gr1_input_probe/probe.py), [secondary_probe.py](../../../code/gr1_input_probe/secondary_probe.py) và [verifier](../../../code/gr1_input_probe/verify_results.py) sử dụng môi trường và phiên bản lưu trong [config.json](config.json).

[StratifiedGroupKFold](https://scikit-learn.org/stable/modules/generated/sklearn.model_selection.StratifiedGroupKFold.html) hỗ trợ giữ các nhóm không giao nhau giữa các fold. [LogisticRegression](https://scikit-learn.org/stable/modules/generated/sklearn.linear_model.LogisticRegression.html) mô tả regularization và cân bằng lớp của readout. [STRING](https://string-db.org/help/scores/) mô tả score là độ tin cậy của liên hệ protein, bao gồm liên hệ chức năng, không phải độ mạnh liên kết vật lý. Kết quả này chưa hoàn thiện bước chọn AMR/VFDB của GR1.
