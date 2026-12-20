# Thử nghiệm GCN trên dữ liệu Salmonella

Đây là bản thử ban đầu để trình bày phương pháp và kết quả, dùng kiến trúc trong báo cáo GR1 và bộ 1.167 mẫu cùng 5 file nhãn gốc của bài báo Salmonella. Bản nộp tập trung vào **phân loại**, đã hoàn thành 200 epoch cho cả 5 kháng sinh. Không cần chạy lại huấn luyện để xem demo.

## Xem và chạy nhanh

1. Mở `Trinh_bay_GCN_Salmonella.pptx` để trình bày. Có 8 slide nền trắng chữ đen và ghi chú thuyết trình trong phần Notes. Báo cáo chi tiết 2 trang ở `Bao_cao_thu_nghiem_GCN.docx`.
2. Chạy demo bằng Python 3.12 trên CPU:

```bash
python3.12 -m venv .venv
source .venv/bin/activate
python -m pip install -r requirements-demo.txt
python demo.py
```

Nếu đang ở workspace gốc đã cài môi trường:

```bash
.venv-gr1/bin/python submission_gr1/demo.py
```

Demo dùng checkpoint AMP tại epoch 194 và scaler đã học trên train. Chương trình dự đoán 12 graph thực thuộc tập test, in xác suất và nhãn ở ngưỡng 0,5, rồi đối chiếu với dự đoán đã lưu. Không có bước huấn luyện mới. Lần kiểm tra đi kèm đã chạy thành công; xem `results/demo_validation.json`.

12 mẫu là 12 phần tử đầu của split AMP test đã lưu, không chọn theo nhãn hoặc kết quả. Chỉ dùng chúng để minh họa chạy mô hình. **Kết quả đánh giá chính tính trên đủ 234 mẫu test mỗi thuốc**, trong `results/classification_summary.csv` và các file metrics, predictions.

## Cấu trúc

- `code/gr1_gcn/train.py`: định nghĩa GCN và huấn luyện gốc.
- `code/gr1_gcn/prepare_graphs.py`: cách chuẩn bị graph từ đầu vào nguồn.
- `code/gr1_gcn/test_gcn.py`: kiểm tra bất biến khi hoán vị node và tính độc lập giữa các graph trong batch.
- `models/classification_AMP_best.pt`: checkpoint thật của lượt đã hoàn tất.
- `data/gr1_gcn/graphs.npz`: graph của 12 mẫu demo, không phải toàn bộ cohort.
- `results/`: kết quả của đủ 5 lượt phân loại, split, manifest và kiểm tra demo.

Gói nhỏ này không chứa toàn bộ dữ liệu graph hay môi trường Python. Các script huấn luyện gốc cần bộ đầu vào đầy đủ, không huấn luyện lại bằng 12 mẫu demo. Trong workspace gốc, dữ liệu đầy đủ ở `data/gr1_gcn/`, kết quả ở `results/gr1_gcn/` và có thể chạy:

```bash
.venv-gr1/bin/python -u code/gr1_gcn/train.py --task classification
```

Lệnh giữ các kết quả đã hoàn tất; chỉ dùng `--force` nếu chủ động muốn huấn luyện lại. Thư mục `code/gr1_gcn/README.md` mô tả chi tiết chuẩn bị dữ liệu và thư viện cần cho huấn luyện đầy đủ.

## Kết quả và giới hạn

AMP đạt AUROC 0,7891, F1 0,3462, recall 0,2250 trên 234 mẫu test. Ba thuốc AXO, CHL, FOX dự đoán toàn nhãn 0 ở ngưỡng 0,5; accuracy cao ở đây đi cùng F1 bằng 0. Baseline luôn dự đoán lớp chiếm đa số được chọn theo train và đánh giá trên cùng test. Không có kết luận vượt mô hình của bài báo.

Đồ thị được xây từ 812 gene ánh xạ vào 810 protein STRING, chỉ phủ khoảng 4,5% số cột accessory gốc. Đây là **chuyển kiến trúc GR1 sang Salmonella**, chưa tái lập đầy đủ lọc protein AMR/VFDB. Có graph trùng giữa train và test; split một seed không chứng minh tổng quát hóa sang dòng vi khuẩn mới. Nhãn 1 giữ nguyên theo tác giả, không tái mã hóa S/I/R.

## Nguồn

- Bộ dữ liệu và 5 file nhãn: [repository của bài báo Salmonella tại commit cố định](https://github.com/347251369/Antimicrobial-resistance-prediction-in-Salmonella/tree/e32c4d159772c954339731a35130d67629238d22).
- Kiến trúc: file `báo cáo cuối kì gr1.pdf` trong workspace nguồn, trang 42–46.
- Mạng tương tác: STRING v12.0, Salmonella LT2, taxon 99287. Nguồn và hash đầu vào lưu trong `results/manifest.json`.

## Gợi ý trình bày với thầy

“Em đã chuyển kiến trúc GCN trong báo cáo GR1 sang dữ liệu Salmonella, xây graph theo từng genome và chạy đủ 5 bài toán phân loại. Em có code và checkpoint chạy lại được. AMP có tín hiệu dự đoán ban đầu, nhưng mô hình còn bỏ sót nhiều mẫu nhãn 1; bước tiếp theo cần hoàn thiện ánh xạ protein và đầu vào AMR/VFDB.”
