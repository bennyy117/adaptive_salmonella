# Thử ý tưởng GR1: ánh xạ protein theo trình tự và đặc trưng mạng STRING

Ngày chạy: 17/10/2026. **Chưa có bằng chứng STRING cải thiện dự đoán trong bản thử này:** 0/5 thuốc tăng F1 có ý nghĩa sau Holm dưới split lineage. F1 trung bình thay đổi -0.0632. Giữ pipeline mapping để sử dụng tiếp; chưa có cơ sở đầu tư GCN dựa riêng trên các kết quả này.

## Đã thực hiện

- Khôi phục ma trận **1,167 genome × 18,125 gene** từ repo bài gốc, commit `e32c4d159772c954339731a35130d67629238d22`.
- Chọn **6 genome** bằng thuật toán phủ gene, hoàn toàn không dùng nhãn kháng sinh. Lấy protein và GFF thật từ NCBI Datasets.
- Ghép đúng gene symbol/locus tag, loại symbol không duy nhất trong một isolate và yêu cầu gene **có mặt trong ma trận Roary của isolate nguồn**. Có 208 phép ghép tên bị loại vì không thỏa điều kiện này.
- Thu được trình tự đại diện của **2,048 gene**. Chạy **diamond version 2.2.8**, không thay thế bằng so khớp ID.
- Giữ **812 gene**, tương ứng **810 protein STRING**: identity ≥90%, coverage cả query và subject ≥80%, E-value ≤1e-10. Loại 7 gene có hit paralog gần ngang điểm.
- Mạng chính: STRING **v12.0**, Salmonella Typhimurium LT2, combined score ≥700, **1,679 cạnh**, 20 community, 40 đặc trưng. Mỗi community có tỉ lệ node hiện diện và tỉ lệ trọng số cạnh có cả hai đầu hiện diện.

**Phạm vi mapping:** 4.5% toàn bộ gene, 39.6% các gene lấy được trình tự. Đây là bản thử một phần pangenome, chưa phải mapping đầy đủ. Không so trực tiếp tỉ lệ này với 1/72 của notebook cũ vì tập gene truy vấn khác nhau.

## Thiết kế so sánh

Tất cả cấu hình dùng Logistic Regression C=1, class_weight=balanced và cùng dữ liệu/split:

| Cấu hình | Đầu vào |
| --- | --- |
| baseline | Marker allele đã có + accessory top-200 chọn bằng chi² trên train |
| matched_nodes | Baseline + hiện diện các protein đã map, không dùng cạnh |
| string | Baseline + 40 đặc trưng từ community STRING |
| rewired_0…4 | Baseline + đặc trưng từ 5 mạng xáo cạnh bảo toàn degree |
| string_nontext | Baseline + mạng bỏ cạnh chỉ được hỗ trợ bởi text mining |

3 lần lặp × 5 fold cho từng thuốc, theo cả stratified random và StratifiedGroupKFold trên `cluster_K100` từ core-SNP. Chọn gene và chuẩn hóa đều fit trên train; ngưỡng F1 chọn trên một inner-validation fold rồi refit trên outer train. Khi không có inner split đủ hai lớp, dùng ngưỡng 0.5 và ghi trong fold audit. Không chọn mô hình hay ngưỡng theo outer test.

Đối chứng xáo cạnh đổi khoảng 96.1%–98.0% cạnh, giữ nguyên degree từng node. Cấu hình nontext vẫn giữ các cạnh có ít nhất một bằng chứng khác text mining; không đồng nghĩa chỉ giữ bằng chứng thực nghiệm.

## Kết quả

F1 theo thuốc dưới split lineage, lấy trung bình qua các lần lặp:

| Thuốc | Baseline | + STRING | Δ F1 | 95% cluster-bootstrap CI của Δ | p Holm (5 thuốc) |
| --- | --- | --- | --- | --- | --- |
| AMP | 0.8640 | 0.8551 | -0.0089 | [-0.2984, +0.0580] | 0.6862 |
| AUG | 0.9412 | 0.8808 | -0.0603 | [-0.2649, -0.0341] | 0.0560 |
| AXO | 0.9362 | 0.8549 | -0.0812 | [-0.5360, -0.0240] | 0.0025 |
| CHL | 0.8939 | 0.8429 | -0.0510 | [-0.2500, +0.0102] | 0.4588 |
| FOX | 0.9458 | 0.8312 | -0.1146 | [-0.5085, -0.0031] | 0.0560 |

Trung bình đều theo thuốc và lần lặp; VME = FN / số ca R, ME = FP / số ca S:

| Split | Cấu hình | F1 | AUPRC | VME | ME |
| --- | --- | --- | --- | --- | --- |
| random | baseline | 0.9597 | 0.9701 | 0.0549 | 0.0027 |
| random | matched_nodes | 0.9143 | 0.9505 | 0.0939 | 0.0081 |
| random | string | 0.9367 | 0.9587 | 0.0679 | 0.0050 |
| random | string_nontext | 0.9278 | 0.9559 | 0.0739 | 0.0056 |
| random | rewired (mean 5 graphs) | 0.9339 | 0.9612 | 0.0783 | 0.0049 |
| lineage | baseline | 0.9162 | 0.9595 | 0.0792 | 0.0106 |
| lineage | matched_nodes | 0.7090 | 0.8896 | 0.1805 | 0.0420 |
| lineage | string | 0.8530 | 0.9358 | 0.1238 | 0.0193 |
| lineage | string_nontext | 0.7804 | 0.9339 | 0.1372 | 0.0338 |
| lineage | rewired (mean 5 graphs) | 0.8665 | 0.9449 | 0.0937 | 0.0170 |

CI dùng 2.000 lần bootstrap nguyên cụm core-SNP. p dùng 2.000 lần hoán đổi dự đoán cặp mô hình theo nguyên cụm; các lần lặp CV không bị coi là quan sát độc lập. `holm_p` hiệu chỉnh 5 thuốc trong từng cặp so sánh/split; `holm_p_all` hiệu chỉnh toàn bộ 70 phép so sánh khám phá. Mạng và cấu hình chính được cố định trước khi xem điểm; không chọn seed xáo cạnh có lợi.

## Giới hạn và cách đọc

1. **100 cụm có kích thước rất lệch:** cụm lớn nhất 797/1167 genome, số cụm hiệu dụng theo kích thước ≈2.10. Có 0 test fold chỉ chứa một lớp. Điểm chính được tính từ toàn bộ out-of-fold mỗi lần lặp; CI theo cụm có thể rộng/không ổn định. Đây là thí nghiệm nội bộ, chưa phải kiểm định cross-serovar mới.
2. Mô hình dùng protein đại diện của một gene cluster, **chưa gọi allele/đột biến protein cho từng genome**. Join tên + đối chiếu hiện diện + homology giảm sai ghép, nhưng chưa chứng minh orthology đầy đủ giữa mọi cluster.
3. LT2 có thể thiếu gene kháng thu nhận/plasmid. Gene không map vẫn được giữ trong baseline. Tránh suy rộng kết quả âm tính sang tất cả mạng sinh học hoặc tất cả GNN.
4. Thư viện trình tự đại diện được tạo không dùng nhãn, nhưng có dùng genotype của toàn cohort. Việc áp dụng cho cohort mới cần đóng băng thư viện và kiểm định độc lập.
5. C=1, ngưỡng cạnh 700, Louvain và cách pooling là một cấu hình pilot, không phải tìm kiếm kiến trúc tối ưu. Đặc trưng bổ sung cũng có thể ảnh hưởng regularization và ngưỡng; không thể quy mọi giảm điểm cho cơ chế sinh học.
6. STRING biểu diễn **liên hệ chức năng**; score là độ tin cậy, không phải lực liên kết protein. Kết quả không chứng minh quan hệ nhân quả.

## Tệp và chạy lại

- `mapping_audit.csv`: trạng thái cho toàn bộ 18.125 gene, kể cả không có trình tự/không map/hit mơ hồ.
- `query_provenance.csv`, `query_join_rejections.csv`, `sequence_hits.tsv`: protein nguồn và kiểm tra mapping.
- `string_edges.csv`, `modules.csv`, `network_features.csv`, `graph_audit.csv`: mạng và đặc trưng.
- `oof_predictions.csv.gz`, `fold_audit.csv`, `metrics_by_repeat.csv`, `metrics_summary.csv`, `paired_statistics.csv`: dự đoán và kiểm định.
- `manifest.json`, `environment.json`: phiên bản, SHA256 và cấu hình thực chạy. Input/cache trong `data/string_pilot/`, được giữ tại máy và bỏ qua bởi Git.
- Hướng dẫn: [STRING_PILOT.md](../../code/seqgraph_pipeline/STRING_PILOT.md).

Nguồn chính: [repo dữ liệu gốc](https://github.com/347251369/Antimicrobial-resistance-prediction-in-Salmonella/tree/e32c4d159772c954339731a35130d67629238d22), [NCBI Datasets](https://www.ncbi.nlm.nih.gov/datasets/), [STRING API](https://string-db.org/help/api/), [STRING score](https://string-db.org/help/scores/), [DIAMOND](https://github.com/bbuchfink/diamond).
