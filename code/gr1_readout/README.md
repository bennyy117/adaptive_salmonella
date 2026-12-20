# Thí nghiệm toán tử readout cho GCN Salmonella

Thí nghiệm này **không** thay kết quả chính trong `results/gr1_gcn/`. Nó giữ nguyên
backbone, split, optimizer, số epoch và seed của `code/gr1_gcn/train.py`, chỉ đổi
**toán tử readout** và cách báo ngưỡng. Kế hoạch được chốt bằng văn bản trước khi
chạy, ở [PLAN.md](../../results/gr1_gcn/readout_20261114/PLAN.md).

## Lý do, đo được trước khi sửa

`measure_collapse.py` đo trên đúng graph và đúng 5 checkpoint đang có. Hai genome
trong cohort chỉ khác nhau trung bình 27,9 node trong khoảng 744 node, nên phép
trung bình đều co thành phần phân biệt lại ρ = 0,0376 lần. Đo trực tiếp vector
pooled 128 chiều cho mean ‖ε‖/‖μ‖ = 0,016–0,116. Hệ quả: 36–41 trong 64 đơn vị
ẩn của head chết với **toàn bộ** 1.167 graph, 0 đơn vị đang hoạt động có trọng số
đầu ra dương, nên logit ≤ bias và xác suất lớn nhất head có thể sinh ra trên toàn
cohort là 0,073 (AXO), 0,152 (FOX), 0,434 (CHL). Ba mô hình đó **không thể** vượt
ngưỡng 0,5 với bất kỳ genome nào. Dẫn giải đầy đủ trong PLAN.md mục 2.

## Ba thay đổi công thức

1. **Chuẩn hóa readout** bằng BatchNorm1d ngay sau pooling. Phép affine khả nghịch,
   không thêm thông tin; nó bỏ μ, thứ ghim mọi ReLU vào một mẫu dấu cố định.
2. **Readout nhiều moment** [mean, std, max] thay vì chỉ mean. Readout trung bình
   không đơn ánh trên multiset, và ở đây mọi genome gần như cùng trung bình.
3. **Pooling theo lượng tin** w_i = p_i(1 − p_i) với p_i là tần suất hiện diện của
   protein i **chỉ trên genome train**. Hệ số co đi từ 0,0376 lên 0,2915, tức
   khuếch đại 7,7 lần. Trọng số không dùng nhãn, nhưng có dùng định danh protein,
   nên phải khai báo cùng họ với pilot protein ID ngày 08/11.

Ngoài ra mọi bảng báo đồng thời tại ngưỡng 0,5 và tại ngưỡng bằng tỷ lệ kháng của
train, để không lẫn hiệu ứng công thức với hiệu ứng ngưỡng.

## Chạy

```bash
# Chẩn đoán (không huấn luyện)
KMP_DUPLICATE_LIB_OK=TRUE .venv-gr1/bin/python code/gr1_readout/measure_collapse.py

# Kiểm tra tương đương backbone với mô hình gốc
cd code/gr1_readout && KMP_DUPLICATE_LIB_OK=TRUE ../../.venv-gr1/bin/python -m unittest test_readout -v

# Mốc so sánh: LR trên vector hiện diện protein, cả 5 thuốc
KMP_DUPLICATE_LIB_OK=TRUE ../../.venv-string/bin/python presence_baseline.py

# Thang 6 cấu hình, một thuốc một tiến trình
KMP_DUPLICATE_LIB_OK=TRUE ../../.venv-gr1/bin/python -u run_ladder.py --drugs AMP --threads 1

# Tổng hợp và replay độc lập
KMP_DUPLICATE_LIB_OK=TRUE ../../.venv-gr1/bin/python summarize_ladder.py
KMP_DUPLICATE_LIB_OK=TRUE ../../.venv-gr1/bin/python verify_ladder.py
```

`test_readout.py` chứng minh rung `M0_native` nạp checkpoint gốc cho ra đúng logit
của `GR1GCN`, và cùng seed cho cùng initialisation, nên thang này thật sự bắt đầu
từ mô hình native.

## Tệp

| Tệp | Nội dung |
| --- | --- |
| `readout_model.py` | Dataset mở rộng, các moment, model, bảng thang cấu hình |
| `run_ladder.py` | Huấn luyện và đánh giá, chọn checkpoint bằng validation BCE |
| `measure_collapse.py` | Các phép đo làm cơ sở cho thay đổi công thức |
| `presence_baseline.py` | Mốc hồi quy logistic trên hiện diện protein |
| `summarize_ladder.py` | Dựng lại bảng tổng hợp từ các bản ghi JSON |
| `verify_ladder.py` | Replay bằng NumPy và tính lại metric từ đầu |
| `test_readout.py` | Test tương đương backbone, trọng số, ablation cạnh |
