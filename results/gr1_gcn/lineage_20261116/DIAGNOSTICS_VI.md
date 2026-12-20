# Cấu trúc cohort, đo không dùng mô hình nào

## 1. Mức phân cụm nào dùng được

| Cột | Số cụm | Cụm lớn nhất | Tỉ lệ cohort | Cụm có từ 20 thành viên |
|---|---|---|---|---|
| cluster_K10 | 10 | 1156 | 0.991 | 1 |
| cluster_K20 | 20 | 1131 | 0.969 | 1 |
| cluster_K30 | 30 | 1115 | 0.955 | 1 |
| cluster_K50 | 50 | 1070 | 0.917 | 2 |
| cluster_K100 | 100 | 797 | 0.683 | 4 |
| cluster_K150 | 150 | 411 | 0.352 | 6 |
| cluster_K200 | 200 | 387 | 0.332 | 6 |
| cluster_K300 | 300 | 346 | 0.296 | 6 |

## 2. Kháng thuốc theo dòng, cụm K150 từ 20 thành viên

| Cụm | n | AMP tỉ lệ kháng | AUG tỉ lệ kháng | AXO tỉ lệ kháng | CHL tỉ lệ kháng | FOX tỉ lệ kháng |
|---|---|---|---|---|---|---|
| 90 | 411 | 0.049 | 0.017 | 0.015 | 0.010 | 0.015 |
| 98 | 272 | 0.040 | 0.026 | 0.026 | 0.033 | 0.022 |
| 105 | 76 | 0.842 | 0.553 | 0.579 | 0.434 | 0.566 |
| 75 | 65 | 0.923 | 0.846 | 0.000 | 0.708 | 0.015 |
| 66 | 50 | 0.000 | 0.000 | 0.000 | 0.020 | 0.020 |
| 84 | 43 | 0.000 | 0.000 | 0.000 | 0.023 | 0.000 |

Sáu cụm này phủ 917 trên 1167 bộ gen (78.6%). Tỉ lệ kháng giữa các cụm chênh nhau từ 0 đến trên 0,9, tức nhãn gần như được quyết định bởi dòng.

## 3. Có phải rò rỉ chỉ là bộ gen trùng lặp không

Đo trên 4073 cột trong dải tần suất 1% đến 99%, khoảng cách Hamming tới bộ gen gần nhất khác nó:

| Phân vị | Khoảng cách |
|---|---|
| p0 | 1 |
| p1 | 8 |
| p5 | 19 |
| p10 | 28 |
| p25 | 50 |
| p50 | 93 |
| p75 | 149 |
| p90 | 213 |
| p100 | 475 |

| Có hàng xóm trong vòng | Số bộ gen | Tỉ lệ |
|---|---|---|
| 0 gene khác biệt | 0 | 0.0% |
| 1 gene khác biệt | 2 | 0.2% |
| 2 gene khác biệt | 6 | 0.5% |
| 5 gene khác biệt | 11 | 0.9% |
| 10 gene khác biệt | 23 | 2.0% |
| 20 gene khác biệt | 73 | 6.3% |
| 50 gene khác biệt | 292 | 25.0% |

**Không có một cặp bộ gen nào trùng khít.** Trung vị khoảng cách tới hàng xóm gần nhất là 93 gene, trên khoảng 884 gene có mặt mỗi bộ gen. Nên rò rỉ ở đây **không phải** kiểu nhân bản thô.

Nhưng 77.8% bộ gen có hàng xóm gần nhất nằm trong cùng cụm K150. Cơ chế rò rỉ vì vậy là họ hàng gần bị chia về hai phía của phép chia ngẫu nhiên, chứ không phải cùng một mẫu xuất hiện hai lần.
