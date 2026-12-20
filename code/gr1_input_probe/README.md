# Chẩn đoán tín hiệu đầu vào của GCN GR1

Thí nghiệm ngày 07/11/2026 dùng riêng **train gốc theo từng thuốc**, chia ba fold theo signature graph, để kiểm tra tín hiệu ở các khối feature. Các readout là Logistic Regression cân bằng lớp. Kết quả không phải điểm test của một GCN mới.

`probe.py` chạy bốn biểu diễn đầu vào, baseline prior và hai đối chứng xáo nhãn. `secondary_probe.py` tách tiếp các gene chưa map theo trạng thái có/chưa có trình tự truy vấn. Kế hoạch chính và kế hoạch thứ cấp được lưu riêng trước các lượt fit tương ứng. Phân tích thứ cấp được đề xuất sau khi xem readout chính và được ghi rõ là khám phá.

Đầu ra và kế hoạch ở [input_probe_20261107](../../results/gr1_gcn/input_probe_20261107/). Dùng môi trường `.venv-string` có sẵn, không cần PyTorch cho các readout. Chạy tuần tự, BLAS một luồng:

```bash
env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 .venv-string/bin/python -m unittest discover -s code/gr1_input_probe -p 'test_*.py' -v
env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 .venv-string/bin/python code/gr1_input_probe/verify_results.py
```

Lệnh tạo dữ liệu đã thực chạy:

```bash
env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 .venv-string/bin/python -u code/gr1_input_probe/probe.py
env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 .venv-string/bin/python -u code/gr1_input_probe/secondary_probe.py
```

Các lệnh fit từ chối chạy đè lên kết quả đã có. Trong checkout chứa đầu ra hiện tại, dùng verifier để kiểm tra lại dự đoán, phép tính metrics, folds và hash nguồn. Muốn mở một lượt fit mới cần thư mục kết quả và kế hoạch riêng. Giữ các checkpoint, split và kết quả GCN cũ làm mốc.
