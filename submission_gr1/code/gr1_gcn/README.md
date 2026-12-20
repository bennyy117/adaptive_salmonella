# Áp dụng kiến trúc GR1 cho dữ liệu Salmonella của bài báo gốc

Phạm vi: **chỉ cohort 1.167 mẫu của You et al.**, nhãn nhị phân tác giả phân phối cho AMP, AUG, AXO, CHL, FOX. Không dùng cohort BV-BRC, đặc trưng fusion, mô hình cũ hoặc dự đoán cũ.

## Kiến trúc giữ theo báo cáo GR1, trang 42–46

```text
Mỗi genome → một đồ thị protein độc lập
X_node = [degree, average STRING combined score, protein length]
GCN 3→128 → ReLU → GCN 128→128 → ReLU
Global Mean Pooling → vector 128
Linear 128→64 → ReLU → Dropout 0.3 → Linear 64→1
```

Phân loại: BCEWithLogitsLoss, chỉ sigmoid khi dự đoán, ngưỡng 0.5. Nhánh hồi quy MIC dùng cùng backbone và lớp Linear cuối, MSE. Nhánh hồi quy là mô hình riêng như cách mở rộng mà GR1 mô tả, không phải mô hình ordinal hay fusion.

Adam lr=0.001, batch=32, 200 epoch, split stratified 70/10/20 với seed 42. Chọn checkpoint có validation loss thấp nhất; test chỉ tính sau khi huấn luyện xong. Đầu vào được z-score bằng mean/std của node thuộc **train**. MIC được chuẩn hóa theo train khi tối ưu MSE rồi đổi về mg/L lúc đánh giá.

GCN dùng `D^(-1/2)(A+I)D^(-1/2)` với adjacency không trọng số, bias sau aggregation, tương đương phép toán GCNConv mặc định. Combined score là một **node feature** qua trung bình các cạnh, theo báo cáo. Mỗi batch là block diagonal của các graph, không có cạnh giữa hai genome.

## Điều chỉnh đầu vào bắt buộc do dữ liệu hai bài khác nhau

GR1 dùng Klebsiella, Meropenem, và lọc protein AMR + virulence từ AMRFinder/VFDB. Repo Salmonella không cung cấp bộ đầu vào protein/annotation đó. Vì vậy bản này dùng **gene hiện diện trong ma trận accessory gốc** để xác định node của mỗi mẫu, sau khi ánh xạ protein bằng trình tự vào STRING Salmonella LT2.

Có 812 gene gốc map được vào 810 protein. Mapping là chú giải trình tự từ sáu genome nằm trong chính cohort nguồn, không phải đặc trưng học từ mô hình trước. Mỗi graph lấy subgraph STRING của những protein hiện diện; degree và điểm trung bình được tính lại trong chính graph đó. Chiều dài protein lấy từ STRING protein info. Giữ node cô lập, dùng self-loop trong phép GCN. Dùng tất cả cạnh đã có trong bản STRING v12.0; không dùng community hay ngưỡng 700 của các thí nghiệm trước.

Đây là **chuyển kiến trúc GR1 sang dữ liệu bài báo Salmonella**, chưa phải tái lập đầy đủ bước lọc AMR/VFDB của nhóm GR1. Không gọi các protein đã map là bộ gene AMR + virulence đã được xác nhận. Nhãn giữ nguyên từ 5 CSV của tác giả, không tái mã hóa S/I/R.

## Chạy

Môi trường hiện tại: `.venv-string` cho chuẩn bị dữ liệu (pandas/scipy/sklearn), `.venv-gr1` dùng Python arm64 cho PyTorch CPU. Giới hạn hai luồng CPU.

```bash
.venv-string/bin/python code/gr1_gcn/prepare_graphs.py
.venv-gr1/bin/python -m unittest discover -s code/gr1_gcn -p test_gcn.py -v
.venv-gr1/bin/python code/gr1_gcn/train.py --benchmark --drugs AMP
.venv-gr1/bin/python -u code/gr1_gcn/train.py --task classification
.venv-gr1/bin/python -u code/gr1_gcn/train.py --task regression
```

Script giữ kết quả đã hoàn thành nếu chạy lại; `--force` mới huấn luyện lại. Cấu hình `--epochs` chỉ để kiểm tra kỹ thuật; kết quả chính dùng 200 epoch.

## Tệp

- Dữ liệu/graph riêng: `data/gr1_gcn/`, không dùng pickle để lưu graph.
- Model định nghĩa tại `train.py`; checkpoint `.pt`, lịch sử loss, dự đoán test và metrics trong `results/gr1_gcn/`.
- `manifest.json`: nguồn, SHA256, số graph/node, mapping và giới hạn.
- `splits.csv`: accession từng train/val/test để kiểm tra rò hàng.
- Các mẫu có thể trùng graph sau mapping; split ngẫu nhiên giữ đúng báo cáo GR1 nhưng không chứng minh tổng quát hóa sang dòng mới.

Nguồn: [dữ liệu bài báo](https://github.com/347251369/Antimicrobial-resistance-prediction-in-Salmonella/tree/e32c4d159772c954339731a35130d67629238d22), [GCNConv](https://pytorch-geometric.readthedocs.io/en/latest/generated/torch_geometric.nn.conv.GCNConv.html). Báo cáo kiến trúc nguồn: `báo cáo cuối kì gr1.pdf`, trang 42–46 trong thư mục dự án.
