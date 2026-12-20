# Graph protein có mang thông tin dự đoán không, và giới hạn thật nằm ở đâu

Thí nghiệm chốt bằng [PLAN.md](PLAN.md) ngày 15/11/2026, gồm phụ lục A và B viết
trước mỗi lượt chạy. Không thay kết quả chính trong `results/gr1_gcn/`, cũng không
thay [thí nghiệm readout](../readout_20261114/SUMMARY_VI.md).

## 1. Hai kết luận

**Một. Graph protein STRING không mang thông tin dự đoán nào đo được.** Ba đường
độc lập cùng nói vậy. Bộ lọc tốt nhất trong 32 toán tử chỉ nâng average precision
trung bình **0,0196**; nhưng khi chọn cấu hình đúng cách bằng cross validation lồng
nhau thì mức tăng thành **−0,0020** và không thuốc nào có ý nghĩa; và trong 50 lần
hoán vị cạnh bảo toàn bậc, **không một lần nào** tệ hơn graph thật, trung bình của
graph hoán vị là **0,0494** với giá trị p thực nghiệm **1,0**.

**Hai. Giới hạn chi phối của nhánh GCN là độ phủ đầu vào, không phải kiến trúc.**
Dùng toàn bộ 18.125 cột gene thay vì 810 protein đã map nâng average precision
**0,0786 đến 0,2626**, có ý nghĩa sau Holm ở **cả năm thuốc**. Phần chưa map một mình
đã ngang toàn bộ, nên 810 protein đã map gần như không góp gì riêng. Đặt bốn mô hình
lên cùng một tập validation (mục 8) thì khoảng cách tách ra rõ: sửa lỗi readout thu
lại **0,2659** average precision, phần còn thiếu do kiến trúc là **0,0567**, còn phần
thiếu do độ phủ là **0,1850**, tức **gấp khoảng ba lần**.

## 2. Vì sao hỏi câu này, và vì sao nó khác các thí nghiệm graph cũ

Thí nghiệm readout đã sửa được một lỗi cụ thể, nhưng cấu hình đã sửa vẫn dưới mốc
hồi quy logistic trên vector hiện diện protein. Nên câu hỏi đúng không còn là "GCN có
chạy được không" mà là **graph có mang thông tin gì vượt ra ngoài việc gene nào có
mặt**.

Mọi thí nghiệm graph trước đây của dự án chạy trên **graph mẫu**, tức đồ thị nối
genome với genome theo độ giống nhau, và chương lý thuyết đã chứng minh đồ thị đó bị
dòng clonal chi phối nên không thể thêm thông tin. **Graph protein là đối tượng khác
hẳn**: node là protein chứ không phải genome, nên lập luận đó không áp dụng và câu
hỏi còn mở. Đợt này đóng nó lại.

## 3. Công thức và vì sao phép so sánh sạch

Với x_G là vector hiện diện 810 chiều, A là adjacency STRING trên đúng 810 protein đó,
Ŝ = D^(−1/2)(A + I)D^(−1/2) cố định dùng chung cho mọi genome, đặc trưng bậc k là
φ_k(G) = Ŝ^k x_G, rồi một hồi quy logistic duy nhất.

Hai tính chất làm phép so sánh sạch. **k = 0 cho lại đúng mốc hiện có**, nên mọi mức
tăng là so với chính mốc trung thực. **Mọi bậc đều có 810 đặc trưng**, nên một mức
tăng không thể quy cho tăng capacity.

Cơ sở: tối thiểu hóa BCE(w) + λ·wᵀLw tương đương đổi biến w = (I + λL)^(−1/2)v rồi
phạt ‖v‖², tức một tiên nghiệm rằng hai protein có tương tác thì có hệ số gần nhau.
Về sinh học, determinant kháng thuốc đi theo cassette và operon, nên làm trơn trên
lân cận tương tác gộp bằng chứng lại, đổi một chút chệch lấy giảm phương sai.

## 4. Lưới 32 toán tử, lặp CV chỉ trong train

Số cạnh còn lại theo ngưỡng tin cậy STRING: θ 0 giữ 19.461 cạnh, θ 400 giữ 3.853,
θ 700 giữ 1.679, θ 900 giữ 812.

| θ | Trọng số | k | Dạng | Mean AP | ΔAP | Thuốc dương | Thuốc có ý nghĩa Holm |
| ---: | --- | ---: | --- | ---: | ---: | ---: | ---: |
| 0 | không | 1 | lọc | **0,7110** | **+0,0196** | 4 | 1 |
| 0 | không | 2 | lọc | 0,7108 | +0,0194 | 5 | 0 |
| 0 | không | 2 | ghép | 0,6837 | −0,0076 | 1 | 1 |
| 0 | score | 1 | lọc | 0,6817 | −0,0096 | 2 | 0 |
| 400 | không | 1 | lọc | 0,6521 | −0,0393 | 0 | 2 |
| 900 | không | 1 | lọc | 0,6400 | −0,0514 | 0 | 1 |
| 700 | score | 2 | lọc | 0,5843 | −0,1070 | 0 | 5 |

Bảng đầy đủ ở [grid_stage1_summary.csv](grid_stage1_summary.csv), chi tiết theo thuốc
ở [grid_stage1.csv](grid_stage1.csv). Mốc k = 0 có mean AP 0,6913.

Hai điều đọc được. **Cấu hình thắng là đơn giản nhất**: toàn bộ cạnh, không trọng số,
một bước lan truyền, và chỉ AMP sống sót hiệu chỉnh Holm (ΔAP +0,0413, p 0,0046,
Holm 0,0231). **Giả thuyết của chính đợt này bị bác**: lọc cạnh theo độ tin cậy, tức
làm graph "sinh học" hơn, lại làm tệ đi ở mọi mức, và θ 700 là tệ nhất. Trọng số theo
combined score cũng làm tệ đi. Ghép [x, Ŝ^k x] làm tệ đi.

## 5. Cross validation lồng nhau: mức tăng ở mục 4 là thiên lệch chọn lọc

Mục 4 là **tốt nhất trong 32 cấu hình**, chọn bằng chính dữ liệu dùng để báo, nên nó
mang thiên lệch chọn lọc. Mục A.3 của kế hoạch đã chốt trước rằng con số dùng để kết
luận phải là con số lồng nhau: vòng ngoài 25 fold trong train, và trong mỗi fold ngoài
cấu hình được **chọn lại** chỉ bằng 3 fold trong của phần train của fold đó.

| Thuốc | AP của k = 0 | AP của quy trình chọn rồi khớp | ΔAP | p | p sau Holm | Cấu hình được chọn nhiều nhất |
| --- | ---: | ---: | ---: | ---: | ---: | --- |
| AMP | 0,7063 | 0,7139 | +0,0076 | 0,626 | 1,000 | θ0, không trọng số, k1 |
| AUG | 0,8087 | 0,7884 | −0,0203 | 0,197 | 0,986 | θ0, không trọng số, k2 |
| AXO | 0,6706 | 0,6979 | +0,0273 | 0,311 | 1,000 | θ0, không trọng số, k1 |
| CHL | 0,6395 | 0,6332 | −0,0064 | 0,741 | 1,000 | θ0, không trọng số, k2 |
| FOX | 0,6315 | 0,6135 | −0,0180 | 0,454 | 1,000 | θ0, không trọng số, k2 |
| **Trung bình** | | | **−0,0020** | | 0/5 | |

**Toàn bộ mức tăng bốc hơi.** Tốt nhất trong 32 cấu hình cho +0,0196; quy trình chọn
rồi khớp, đo không thiên lệch, cho **−0,0020**, và không thuốc nào có ý nghĩa. Cấu
hình được chọn cũng không ổn định: tỷ lệ fold chọn cùng một cấu hình chỉ 0,32 đến
0,56.

Đây đúng dạng winner's curse mà dự án đã ghi lại một lần ở hướng invariant causal
prediction, nơi chọn gene trên toàn dữ liệu cho mức tăng rõ nhưng chọn đúng cách
trong từng fold thì mức tăng bốc hơi với p 0,30. Lần này cùng một hiện tượng, và lần
này nó được bắt **trước khi** mức tăng được đem đi báo.

## 6. Đối chứng hoán vị cạnh, phép thử quyết định

Một bộ lọc thông thấp bất kỳ cũng giảm phương sai, nên k > 0 thắng k = 0 chưa đủ để
nói là nhờ sinh học. Hoán vị cạnh bảo toàn bậc bằng double edge swap, giữ nguyên dãy
bậc của mọi node và giữ nguyên tập trọng số, **50 lần**, rồi lặp lại đúng pipeline.

| Đại lượng | Giá trị |
| --- | ---: |
| Graph thật, ΔAP trung bình năm thuốc | **+0,0196** |
| 50 graph hoán vị, trung bình | **+0,0494** |
| 50 graph hoán vị, độ lệch chuẩn | 0,0109 |
| 50 graph hoán vị, phân vị 95 | +0,0651 |
| 50 graph hoán vị, lớn nhất | +0,0693 |
| **Giá trị p thực nghiệm** | **1,0** |

Không một trong 50 graph hoán vị nào kém hơn graph thật. Graph ngẫu nhiên cùng dãy
bậc **làm tốt hơn** graph STRING thật. Theo đúng quy tắc chốt trước ở mục A.4, kết
luận phải viết là: **làm trơn có ích nhẹ, còn topology chưa chứng minh được**.

Một cách đọc cơ học phù hợp với cả mục 4: graph STRING tập trung việc làm trơn bên
trong các cụm chức năng và quanh các hub, nên chính những protein biến thiên mang
thông tin lại bị trộn mạnh nhất; hoán vị ngẫu nhiên trải việc làm trơn đều hơn nên
hoạt động như một phép co rút toàn cục nhẹ, và ở đây đó là bộ chỉnh hóa tốt hơn. Đây
là cách đọc, không phải một phép đo riêng.

## 7. Độ phủ đầu vào, phụ lục B

Cùng một hồi quy logistic, cùng lặp 5 lần 5 fold chỉ trong train, ba tập đặc trưng.
Bảng là average precision.

| Thuốc | 810 protein đã map | Toàn bộ 18.125 cột | Chỉ phần chưa map | ΔAP toàn bộ so với đã map | Holm |
| --- | ---: | ---: | ---: | ---: | ---: |
| AMP | 0,7063 | 0,9062 | 0,9078 | +0,2000 | 0,0000 |
| AUG | 0,8087 | 0,8873 | 0,8838 | +0,0786 | 0,0006 |
| AXO | 0,6706 | 0,8892 | 0,9021 | +0,2186 | 0,0000 |
| CHL | 0,6395 | 0,8739 | 0,8712 | +0,2344 | 0,0000 |
| FOX | 0,6315 | 0,8942 | 0,8856 | +0,2626 | 0,0000 |
| **Trung bình** | **0,6913** | **0,8902** | **0,8901** | **+0,1988** | 5/5 |

Hai điều. **Cái giá của việc cắt đầu vào là lớn**: 0,0786 đến 0,2626 average
precision, có ý nghĩa sau Holm ở cả năm thuốc. **810 protein đã map gần như không góp
gì riêng**: phần chưa map một mình đạt 0,8901 so với 0,8902 của toàn bộ.

Điều này khớp với readout chẩn đoán ngày 07/11, vốn đã thấy nhóm gene chưa map có
average precision cao hơn nhóm đã map. Nó cũng làm cho phép thử ghép ở mục B.3 trở
nên không cần chạy: nếu phần chưa map một mình đã ngang toàn bộ thì ghép thêm phần
đã map không còn chỗ để cải thiện.

Phải nói đúng phạm vi: bảng này **không** là bằng chứng cho bất cứ kiến trúc nào. Nó
đo cái giá của bước ánh xạ, và cái giá đó thuộc về bước ánh xạ chứ không thuộc về
toán tử readout hay graph.

## 8. Bốn mô hình trên cùng một tập validation

Mục 7 đo bằng lặp CV trong train, còn thí nghiệm readout báo trên split validation cố
định, nên hai bên chưa so trực tiếp được. Bảng dưới đặt cả bốn lên **cùng một tập
validation**, hồi quy logistic dùng đúng quy ước nhị phân thô của mốc đã công bố
ngày 08/11. Số là average precision.

| Thuốc | GCN gốc | GCN đã sửa | Hồi quy, 810 protein | Hồi quy, 18.125 cột |
| --- | ---: | ---: | ---: | ---: |
| AMP | 0,7392 | 0,9143 | 0,8982 | 0,9674 |
| AUG | 0,7679 | 0,8024 | 0,8734 | 0,9812 |
| AXO | 0,0466 | 0,3656 | 0,5295 | 0,9240 |
| CHL | 0,4504 | 0,7178 | 0,6625 | 0,8462 |
| FOX | 0,1767 | 0,7102 | 0,8301 | 1,0000 |
| **Trung bình** | **0,4361** | **0,7021** | **0,7587** | **0,9438** |

Cột thứ ba tái lập đúng mốc đã công bố (F1 trung bình 0,7767, AP 0,7587), nên bảng
này nối được hai thí nghiệm.

Tách thành ba phần:

| Phần | Giá trị |
| --- | ---: |
| Sửa lỗi readout thu lại | **+0,2659** |
| Còn thiếu do kiến trúc, GCN đã sửa so với hồi quy cùng 810 protein | **0,0567** |
| Còn thiếu do độ phủ, 810 protein so với 18.125 cột | **+0,1850** |

Phần thiếu do độ phủ **gấp khoảng ba lần** phần thiếu do kiến trúc. Sau khi sửa, GCN
đã lấy được gần hết những gì một mô hình tuyến tính lấy được từ cùng 810 protein, nên
khoảng cách còn lại tới 0,9438 **nằm ở đầu vào**, không nằm ở mô hình.

## 9. Giới hạn

- Toàn bộ số thuộc một cohort gần như một dòng clonal và một split duy nhất.
- Hồi quy logistic giữ đúng một cấu hình L2 C = 1, không dò siêu tham số, nên đây là
  phép so sánh giữa các **biểu diễn** ở capacity cố định, không phải cuộc thi mô hình.
- Graph protein chỉ phủ 810 node suy ra từ 812 trong 18.125 cột gene, nên kết luận về
  topology giới hạn trong phần đã map đó. Nó không nói gì về một graph protein đầy đủ
  hơn nếu sau này dựng được.
- Hoán vị bảo toàn bậc giữ dãy bậc nhưng phá cấu trúc cụm; nó là null đúng cho câu hỏi
  "topology có quan trọng hơn mức độ liên kết không", không phải cho mọi câu hỏi về
  graph.

## 10. Tệp

| Tệp | Nội dung |
| --- | --- |
| [PLAN.md](PLAN.md) | Kế hoạch gốc cùng phụ lục A và B, chốt trước mỗi lượt chạy |
| [grid_stage1.csv](grid_stage1.csv) và [grid_stage1_summary.csv](grid_stage1_summary.csv) | 32 toán tử theo từng thuốc và bảng tổng hợp |
| [NULL_REWIRE.json](NULL_REWIRE.json) và [null_rewire.csv](null_rewire.csv) | Đối chứng 50 lần hoán vị cạnh |
| [coverage.csv](coverage.csv) và [coverage_summary.csv](coverage_summary.csv) | Thí nghiệm độ phủ đầu vào |
| [same_split_comparison.csv](same_split_comparison.csv) | Bốn mô hình trên cùng tập validation |
| [nested_summary.csv](nested_summary.csv) và [nested_folds.csv](nested_folds.csv) | Cross validation lồng nhau, con số không thiên lệch |
| [cv_folds.csv](cv_folds.csv) và [delta_vs_k0.csv](delta_vs_k0.csv) | Lượt thăm dò bậc k ban đầu |
| [operator_sizes.json](operator_sizes.json) | Số cạnh còn lại theo ngưỡng tin cậy |
| `code/gr1_graphfilter/` | Toàn bộ script, chạy bằng `.venv-string` |

## 11. Đính chính nhỏ 17/11/2026

Hai ô của mục 7 bị làm tròn xuống thay vì làm tròn đúng: AMP là **+0,2000** chứ không
phải +0,1999 (giá trị gốc trong `coverage.csv` là 0,199953), và FOX là **+0,2626** chứ
không phải +0,2627 (giá trị gốc 0,262648). Mọi kết luận không đổi, 5/5 thuốc vẫn có ý
nghĩa sau Holm, và trung bình +0,1988 vẫn đúng. Phát hiện khi
`code/gr1_graphfilter/test_chapter_numbers.py` tính lại từng số trong chương graph của
khoá luận từ chính các tệp CSV.
