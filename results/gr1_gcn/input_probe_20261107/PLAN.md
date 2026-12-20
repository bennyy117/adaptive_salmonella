# Thí nghiệm chẩn đoán đầu vào GCN, chốt ngày 07/11/2026

## Câu hỏi và phạm vi

Kiểm tra tín hiệu dự đoán còn lại ở các protein đã map và phần gene chưa map, trước khi thay kiến trúc hoặc tải thêm protein. Đây là nghiên cứu khám phá sau khi đã biết kết quả GCN cũ. Không gọi là kiểm chứng độc lập hoặc là một bản GCN đã cải tiến.

Chỉ sử dụng dữ liệu gốc trong `data/gr1_gcn/` và nhãn nhị phân do tác giả cung cấp cho AMP, AUG, AXO, CHL, FOX. Không dùng feature, nhãn ngoài, dự đoán hoặc mô hình từ những hướng nghiên cứu cũ. Mapping STRING đã có chỉ dùng như chú giải cố định.

## Thiết kế chốt trước khi chạy readout

Với từng thuốc, chỉ lấy 816 mẫu thuộc **train gốc**. Giữ 117 validation và 234 test gốc ngoài toàn bộ các lượt fit và đánh giá mới. Các graph có cùng signature nằm trong cùng fold. Dùng StratifiedGroupKFold 3 fold, shuffle=True, random_state=42. Dùng cùng phân hoạch cho mọi biểu diễn và đối chứng của cùng thuốc. Lưu các chỉ số fold, nhóm và số lớp để kiểm tra.

Bốn biểu diễn đầu vào:

1. `graph_summary_7`: số node, mean của ba feature node, std của ba feature node. Đây là phép tổng hợp mô tả, không tương đương embedding GCN.
2. `mapped_protein_presence`: vector hiện diện của 810 protein đang có trong graph. Nhiều gene cùng map một protein dùng phép OR.
3. `unmapped_gene_presence`: vector hiện diện của các gene chưa được chấp nhận mapping, gồm cả gene chưa có trình tự truy vấn.
4. `all_gene_presence`: toàn bộ 18.125 cột gene nguồn.

Mỗi biểu diễn dùng Logistic Regression L2, C=1, solver=liblinear, class_weight=balanced, max_iter=2000, tol=1e-4, random_state=42. Bỏ cột hằng số chỉ theo dữ liệu fit của fold. Chỉ `graph_summary_7` dùng StandardScaler fit trong fold; các feature hiện diện giữ giá trị 0/1. Ngưỡng dự đoán cố định 0,5, không chọn ngưỡng, C, feature theo nhãn hoặc seed từ kết quả đánh giá. Baseline hằng số dùng xác suất nhãn 1 trên phần fit của fold.

Đối chứng âm: lặp riêng `mapped_protein_presence` và `all_gene_presence` với nhãn xáo một lần trong 816 mẫu train. Seed xáo bằng 20261107 cộng thứ tự thuốc trong danh sách đã cố định. Giữ cùng folds; không chọn lại phép xáo theo kết quả. Đây là một sanity check, không phải phân phối kiểm định từ nhiều phép hoán vị.

Đọc AUPRC (average precision), AUROC, recall và F1 từ dự đoán out of fold gộp đủ 816 mẫu mỗi thuốc. Lưu thêm metrics theo fold, số feature giữ lại và cảnh báo hội tụ. Không dùng các folds phụ thuộc nhau làm các quan sát độc lập để chạy t-test. Không so trực tiếp readout CV này với điểm test GCN cũ để tuyên bố cải thiện kiến trúc.

## Audit đầu vào

Đối chiếu vector hiện diện protein với signature và số node đã lưu của graph. Kiểm tra bốn trạng thái mapping và nhóm tên `group_` của Roary. Đánh giá riêng mức có trình tự đại diện và mức map được khi đã có trình tự. Không diễn giải tên gene hoặc hệ số readout là bằng chứng sinh học nhân quả.

Nguồn mapping hiện được tạo từ genotype của cả cohort, không dùng nhãn; vì vậy các folds mới trong cùng cohort vẫn không tương đương kiểm chứng trên quần thể mới. Nhóm theo signature tránh graph trùng qua fold nhưng chưa kiểm soát mọi quan hệ dòng vi khuẩn. Đặc trưng đầy đủ và đã map khác số chiều nên regularization cũng có thể ảnh hưởng chênh lệch điểm.

## Đầu ra và tài nguyên

Lưu config, hash nguồn, inventory, folds, dự đoán OOF, metrics, cảnh báo, báo cáo và kiểm chứng trong thư mục thí nghiệm này. Giữ kết quả cả khi âm tính. Không thay checkpoint, metrics, split, slide hoặc gói nộp cũ. Chạy tuần tự, BLAS tối đa một luồng, không GPU và không chi tiền. Dùng môi trường `.venv-string` đã có NumPy, pandas, SciPy và scikit-learn; không cài thêm thư viện.

Tài liệu phương pháp: [StratifiedGroupKFold](https://scikit-learn.org/stable/modules/generated/sklearn.model_selection.StratifiedGroupKFold.html), [LogisticRegression](https://scikit-learn.org/stable/modules/generated/sklearn.linear_model.LogisticRegression.html), [ý nghĩa điểm STRING](https://string-db.org/help/scores/).
