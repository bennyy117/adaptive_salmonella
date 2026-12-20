# Graph protein có mang thông tin dự đoán không, và giới hạn nằm ở đâu

Trả lời hai câu hỏi mà [thí nghiệm readout](../gr1_readout/README.md) để lại: sau khi
sửa lỗi toán tử readout, mô hình vẫn dưới mốc hồi quy logistic trên vector hiện diện
protein, vậy **graph có mang gì vượt ra ngoài việc gene nào có mặt**, và **cái gì mới
là giới hạn chi phối**.

Kế hoạch chốt trước ở [PLAN.md](../../results/gr1_gcn/graphfilter_20261115/PLAN.md)
gồm phụ lục A và B; kết quả ở
[SUMMARY_VI.md](../../results/gr1_gcn/graphfilter_20261115/SUMMARY_VI.md).

## Ý tưởng

Với x_G là vector hiện diện 810 chiều và Ŝ = D^(−1/2)(A + I)D^(−1/2) cố định trên
graph STRING của đúng 810 protein đó, đặc trưng bậc k là φ_k(G) = Ŝ^k x_G, rồi một
hồi quy logistic duy nhất. **k = 0 cho lại đúng mốc đã công bố**, và mọi bậc đều có
810 đặc trưng, nên một mức tăng không thể quy cho tăng capacity.

## Kết luận

Graph protein **không** mang thông tin dự đoán đo được, theo ba đường độc lập: tốt
nhất trong 32 toán tử cho ΔAP +0,0196, nhưng CV lồng nhau cho **−0,0020** với 0/5
thuốc có ý nghĩa, và trong 50 lần hoán vị cạnh bảo toàn bậc **không lần nào** kém hơn
graph thật (p thực nghiệm 1,0). Giới hạn chi phối là **độ phủ đầu vào**: dùng đủ
18.125 cột gene hơn 810 protein đã map 0,079 đến 0,263 AP, có ý nghĩa sau Holm ở cả
năm thuốc.

## Chạy

Mọi script dùng `.venv-string` (scikit-learn, scipy, networkx) và không cần torch.

```bash
cd code/gr1_graphfilter

# Thăm dò bậc k trên graph đầy đủ
../../.venv-string/bin/python run_filter.py --max-k 3

# Lưới 32 toán tử (giai đoạn 1) và CV lồng nhau (giai đoạn 2)
../../.venv-string/bin/python run_grid.py --stage 1
../../.venv-string/bin/python run_grid.py --stage 2

# Đối chứng hoán vị cạnh (giai đoạn 3) và đánh giá cuối (giai đoạn 4)
../../.venv-string/bin/python run_null_and_final.py --stage 3 --n-null 50
../../.venv-string/bin/python run_null_and_final.py --stage 4

# Độ phủ đầu vào, và bốn mô hình trên cùng tập validation
../../.venv-string/bin/python run_coverage.py
../../.venv-string/bin/python coverage_validation.py
```

Giai đoạn 3 và 4 lấy cấu hình thắng từ `grid_stage1_summary.csv`, hoặc nhận trực tiếp
qua `--config '{"theta":0,"weight":"unweighted","k":1,"form":"filtered"}'`.

## Tệp

| Tệp | Nội dung |
| --- | --- |
| `run_filter.py` | Dựng graph và toán tử, hàm khớp và đánh giá, lượt thăm dò bậc k |
| `run_grid.py` | 32 cấu hình và cross validation lồng nhau |
| `run_null_and_final.py` | Hoán vị cạnh bảo toàn bậc, và đánh giá validation cùng test |
| `run_coverage.py` | Ba tập đặc trưng: 810 protein đã map, toàn bộ 18.125 cột, phần chưa map |
| `coverage_validation.py` | Bốn mô hình trên cùng một tập validation, quy ước nhị phân thô |

Một chi tiết kỹ thuật đáng ghi: phép chọn cột không đổi phải dùng **ngưỡng dung sai**
chứ không phải so sánh lớn hơn 0, vì numpy có thể trả về đúng 0 hoặc một số denormal
cho cùng một cột gần như không đổi tùy cách bố trí bộ nhớ, và điều đó từng sinh ra
đặc trưng NaN một cách im lặng.
