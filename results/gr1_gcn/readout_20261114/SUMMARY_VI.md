# Sửa toán tử readout của GCN Salmonella — kết quả

Thí nghiệm chốt bằng [PLAN.md](PLAN.md) ngày 14/11/2026, chạy xong 15/11/2026.
Giữ nguyên backbone, split 816/117/234, Adam lr 0,001, batch 32, 200 epoch, seed 42
và cách chọn checkpoint bằng validation BCE không trọng số. **Chỉ toán tử readout
đổi.** Kết quả chính cũ trong `results/gr1_gcn/` không bị thay thế.

## 1. Kết quả một dòng

Trên tập test chưa từng dùng, đánh giá **đúng một lượt** cho cấu hình được validation
chọn, F1 trung bình năm thuốc đi từ **0,0942 lên 0,6767**, recall từ **0,0593 lên
0,6619**, average precision từ **0,3586 lên 0,6559**. Thay đổi duy nhất là chuẩn hóa
vector readout, và nó thêm **256 tham số** trên 25.345.

Cần nói chính xác về chữ "không thêm thông tin". Lúc suy luận, lớp này là một **phép
affine cố định** ước lượng từ batch huấn luyện, nên hàm mà mô hình thực thi trên một
genome **không nhận thêm bất kỳ thông tin đầu vào nào**: cùng graph, cùng ba đặc
trưng node, cùng tập train. Lúc huấn luyện, nó dùng thống kê của batch nên có thêm
một lượng nhiễu ngẫu nhiên nhỏ, tức cũng là một phép chỉnh hóa. Vậy phát biểu đúng
là: **đầu vào không đổi**, cái đổi là điều kiện số của bài toán tối ưu và một chút
nhiễu theo batch. Mục 2 cho thấy điều kiện số mới là phần quyết định, vì nó giải
thích trực tiếp các đơn vị chết và trần xác suất.

## 2. Lỗi đã được đo trước khi sửa

`measure_collapse.py` đo trên đúng graph và đúng 5 checkpoint đang có.

| Đại lượng | Giá trị |
| --- | --- |
| Protein trong vũ trụ node | 810 |
| Node mỗi graph: min / trung vị / max | 663 / 744 / 757 |
| Protein hiện diện ở ≥95% genome | 660 |
| Protein biến thiên trong khoảng 5% đến 95% | 100 |
| Hiệu đối xứng giữa hai genome: mean / median / p95 | 27,9 / 26 / 53 |
| **Hệ số co của trung bình đều** ρ = E\|Δ\| / E n | **0,0376** |

Vì hai genome dùng chung khoảng 96% node, phép trung bình đều co thành phần phân
biệt lại còn khoảng ρ. Đo trực tiếp trên vector pooled 128 chiều:

| Thuốc | ‖ε‖/‖μ‖ | Đơn vị ẩn chết trên toàn bộ 1.167 graph | Đơn vị dương còn hoạt động | Trần xác suất toàn cohort |
| --- | ---: | ---: | ---: | ---: |
| AMP | 0,0272 | 41 / 64 | 0 | 0,5234 |
| AUG | 0,0272 | 36 / 64 | 0 | 0,5010 |
| AXO | 0,0162 | 39 / 64 | 0 | **0,0732** |
| CHL | 0,0311 | 38 / 64 | 0 | **0,4344** |
| FOX | 0,1160 | 39 / 64 | 0 | **0,1522** |

Ba thuốc có trần xác suất **dưới 0,5**, nên ba mô hình đó không thể gán nhãn kháng
cho bất kỳ genome nào, kể cả genome trong tập train. Dẫn giải đầy đủ ở
[PLAN.md](PLAN.md) mục 2 và [derivation.tex](derivation.tex), gồm mệnh đề về mẫu dấu
ReLU bị đóng băng, về việc đơn vị chết nhận gradient đúng bằng 0 nên Adam không cứu
được, và về trần logit ≤ bias.

## 3. Thang sáu cấu hình trên validation

Mọi dòng là lượt 200 epoch seed 42, chọn checkpoint bằng validation BCE.

| Thuốc | Cấu hình | BCE | AUROC | AP | F1 tại 0,5 | Recall | F1 tại ngưỡng train | Đơn vị chết | Trần xác suất |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| AMP | Gốc | 0,2834 | 0,9062 | 0,7392 | 0,5517 | 0,400 | 0,7660 | 41 | 0,5234 |
| AMP | Chuẩn hóa | **0,1311** | 0,9485 | 0,9143 | **0,9231** | 0,900 | 0,9000 | 0 | 0,9991 |
| AMP | Ba moment | 0,1514 | 0,9459 | 0,8775 | 0,8947 | 0,850 | 0,9000 | 0 | 0,9904 |
| AMP | Trọng số | 0,1512 | 0,9479 | 0,9122 | 0,8333 | 0,750 | 0,8372 | 0 | 0,9894 |
| AUG | Gốc | 0,2314 | 0,9112 | 0,7679 | 0,1333 | 0,071 | 0,5532 | 36 | 0,5010 |
| AUG | Chuẩn hóa | 0,1527 | 0,9709 | 0,8024 | 0,7200 | 0,643 | 0,6857 | 0 | 0,9784 |
| AUG | Ba moment | **0,1427** | 0,9736 | 0,8016 | **0,8148** | 0,786 | 0,6500 | 0 | 0,9787 |
| AXO | Gốc | 0,2280 | 0,2870 | 0,0466 | 0,0000 | 0,000 | 0,0952 | 39 | 0,0732 |
| AXO | Chuẩn hóa | **0,1978** | 0,7571 | 0,3656 | 0,3636 | 0,286 | 0,3077 | 0 | 1,0000 |
| AXO | Ba moment | 0,2019 | 0,7156 | 0,4074 | 0,5000 | 0,429 | 0,3200 | 0 | 0,9554 |
| CHL | Gốc | 0,2923 | 0,8328 | 0,4504 | 0,0000 | 0,000 | 0,5128 | 38 | 0,4344 |
| CHL | Chuẩn hóa | **0,1904** | 0,9112 | 0,7178 | **0,7200** | 0,692 | 0,5556 | 0 | 0,9998 |
| FOX | Gốc | 0,2155 | 0,7286 | 0,1767 | 0,0000 | 0,000 | 0,1905 | 39 | 0,1522 |
| FOX | Chuẩn hóa | 0,1117 | 0,8610 | 0,7102 | 0,8000 | 0,857 | 0,6000 | 1 | 0,9920 |
| FOX | Ba moment | **0,1060** | 0,8597 | 0,7576 | 0,8000 | 0,857 | 0,7059 | 0 | 0,9829 |

Bảng đầy đủ 30 dòng ở [ladder_validation.csv](ladder_validation.csv). Đáng ghi
riêng: AXO của mô hình gốc có **AUROC 0,2870** trên validation, tức kém hơn ngẫu
nhiên, phù hợp với việc mô hình đó đã suy biến.

Xếp hạng theo quy tắc đã chốt, tức validation BCE trung bình năm thuốc:

| Cấu hình | BCE trung bình |
| --- | ---: |
| **Chuẩn hóa** | **0,1568** |
| Ba moment | 0,1618 |
| Ba moment bỏ cạnh | 0,1685 |
| Trọng số | 0,1697 |
| Trọng số bỏ cạnh | 0,1879 |
| Gốc | 0,2501 |

## 4. Đánh giá test, đúng một lượt

| Thuốc | F1 gốc | F1 chuẩn hóa | Recall gốc | Recall chuẩn hóa | AUROC gốc | AUROC chuẩn hóa | VME gốc | VME chuẩn hóa |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| AMP | 0,3462 | **0,7143** | 0,225 | 0,625 | 0,7891 | 0,8937 | 0,775 | 0,375 |
| AUG | 0,1250 | **0,6538** | 0,071 | 0,607 | 0,8346 | 0,9003 | 0,929 | 0,393 |
| AXO | 0,0000 | **0,7879** | 0,000 | 0,929 | 0,6692 | 0,9435 | 1,000 | 0,071 |
| CHL | 0,0000 | **0,7660** | 0,000 | 0,720 | 0,8478 | 0,9163 | 1,000 | 0,280 |
| FOX | 0,0000 | **0,4615** | 0,000 | 0,429 | 0,6494 | 0,8305 | 1,000 | 0,571 |
| Trung bình | 0,0942 | **0,6767** | 0,059 | 0,662 | 0,7580 | 0,8969 | 0,941 | 0,338 |

Cột gốc khớp đúng kết quả chính đã công bố, nên rung "Gốc" thật sự là mô hình native.
AXO đi từ bỏ sót 14/14 ca kháng xuống bỏ sót 1/14.

Một hệ quả phụ đáng ghi: **mô hình đã sửa không còn cần hạ ngưỡng.** Trên test, F1
trung bình của mô hình gốc tại ngưỡng 0,5 là 0,0942 và phải hạ ngưỡng xuống tỷ lệ
kháng của train mới lên 0,3987. Mô hình đã sửa đạt **0,6767 ngay tại 0,5**, còn hạ
ngưỡng lại **giảm** xuống 0,5678. Nói cách khác, việc hạ ngưỡng ở các đợt trước là
cách bù cho đúng cái trần xác suất đã mô tả ở mục 2, và khi trần đó mất thì không cần
bù nữa.

## 5. Tách theo S/I/R, theo yêu cầu của báo cáo 45

Báo cáo 45 yêu cầu: chỉ được nói nhận diện R tốt hơn khi số R→1 tăng. Ở hai thuốc
có mẫu trung gian trên validation:

| Thuốc | Cấu hình | R→1 | I→1 | S→1 | F1 trên I/R | VME R/S |
| --- | --- | ---: | ---: | ---: | ---: | ---: |
| AUG | Gốc | **0** / 7 | 1 / 7 | 0 / 103 | 0,1333 | 1,000 |
| AUG | Chuẩn hóa | **3** / 7 | 6 / 7 | 2 / 103 | 0,7200 | 0,571 |
| AUG | Ba moment | **5** / 7 | 6 / 7 | 2 / 103 | 0,8148 | 0,286 |
| CHL | Gốc | **0** / 10 | 0 / 3 | 0 / 104 | 0,0000 | 1,000 |
| CHL | Chuẩn hóa | **8** / 10 | 1 / 3 | 3 / 104 | 0,7200 | 0,200 |

Khác hẳn đợt cân trọng số lớp ngày 07/11, nơi báo cáo 45 chỉ ra phần tăng F1 đến
toàn bộ từ nhóm I và R→1 vẫn bằng 0. Lần này R→1 tăng thật. Chi tiết và cả năm
thuốc ở [báo cáo 46](../../../reports/46_sir_readout_20261114/NGHIEN_CUU_TIEP_VI.md).

## 6. So sánh ghép đôi trên validation

Paired bootstrap 2000 lần, seed 12345, khoảng percentile, cộng McNemar chính xác
trên quyết định tại ngưỡng 0,5. Cấu hình chuẩn hóa so với mô hình gốc:

| Thuốc | ΔAP | Khoảng 95% | Có ý nghĩa | ΔF1 | Khoảng 95% | Có ý nghĩa | McNemar p |
| --- | ---: | --- | :---: | ---: | --- | :---: | ---: |
| AMP | +0,1311 | −0,0002 đến 0,3214 | không | +0,3730 | 0,1662 đến 0,6094 | **có** | 0,0063 |
| AUG | +0,0354 | −0,1709 đến 0,2420 | không | +0,5834 | 0,2782 đến 0,8388 | **có** | 0,1094 |
| AXO | +0,3549 | 0,0582 đến 0,7203 | **có** | +0,3386 | 0,0000 đến 0,6667 | không | 1,0000 |
| CHL | +0,2489 | 0,0311 đến 0,4653 | **có** | +0,7108 | 0,4706 đến 0,9000 | **có** | 0,1460 |
| FOX | +0,5175 | 0,1445 đến 0,8519 | **có** | +0,7847 | 0,4444 đến 1,0000 | **có** | 0,2891 |

ΔF1 có ý nghĩa ở 4 trong 5 thuốc, ΔAP ở 3 trong 5. Validation đã được dùng để chọn
checkpoint, nên các khoảng này mô tả phép so sánh trên chính split đó, không phải một
tuyên bố ngoài mẫu.

## 7. Phép loại trừ quyết định: bỏ toàn bộ cạnh graph

Hai rung A thay adjacency bằng ma trận đơn vị, tức backbone suy biến thành một MLP
theo node cộng pooling. Average precision trên validation:

| Thuốc | Ba moment có cạnh | Ba moment bỏ cạnh | Trọng số có cạnh | Trọng số bỏ cạnh |
| --- | ---: | ---: | ---: | ---: |
| AMP | 0,8775 | **0,9289** | 0,9122 | 0,8749 |
| AUG | **0,8016** | 0,7563 | 0,7372 | 0,7558 |
| AXO | **0,4074** | 0,3888 | 0,4748 | 0,4637 |
| CHL | **0,7262** | 0,5859 | 0,6377 | 0,6501 |
| FOX | 0,7576 | **0,8457** | 0,7895 | 0,7420 |
| Trung bình | 0,7141 | 0,7011 | 0,7103 | 0,6973 |

Bỏ **toàn bộ** 19.461 cạnh làm AP trung bình giảm 0,013, và giữ cạnh chỉ tốt hơn ở 3
trong 5 thuốc. Bản bỏ cạnh còn chạy nhanh gấp đôi, 817 giây so với 1.621 giây. Kết
luận phải viết đúng như vậy: **mức tăng của thí nghiệm này không đến từ graph.** Nó
đến từ việc sửa điều kiện số của toán tử readout.

## 8. Mốc so sánh trung thực

Hồi quy logistic một cấu hình trên vector hiện diện 810 protein, cùng split, không
chọn gì theo validation. Trung bình năm thuốc trên validation:

| Mô hình | F1 tại 0,5 | Average precision |
| --- | ---: | ---: |
| GCN gốc | 0,1370 | 0,4362 |
| GCN chuẩn hóa | 0,7053 | 0,7021 |
| GCN ba moment | 0,7292 | 0,7141 |
| **Hồi quy logistic trên hiện diện** | **0,7767** | **0,7587** |

Cấu hình đã sửa **vẫn dưới mốc** này trên trung bình, cao hơn chỉ ở AMP và CHL. Vì
vậy không được nói graph protein hay kiến trúc GCN mang thêm giá trị dự đoán. Điều
được chứng minh là một lỗi cụ thể đã được định vị và sửa.

## 9. Độ ổn định theo seed

Dự án đã ghi lại rằng mô hình gốc **rất nhạy với seed**: lượt
[AMP seed 7](../seed_pilot/AMP_seed7/SUMMARY_VI.md) của mô hình gốc có validation
BCE 0,3397 và **F1 bằng 0**, so với 0,2834 và 0,5517 của seed 42. Vì vậy cấu hình
được chọn phải được chạy lại với một seed thứ hai trước khi nói bất cứ điều gì.

Chạy lại cấu hình chuẩn hóa với seed 7, giữ nguyên mọi thứ khác, 200 epoch:

| Thuốc | BCE seed 42 | BCE seed 7 | F1 seed 42 | F1 seed 7 | AP seed 42 | AP seed 7 |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| AMP | 0,1311 | 0,1304 | 0,9231 | 0,8947 | 0,9143 | 0,9275 |
| AUG | 0,1527 | 0,1624 | 0,7200 | 0,6364 | 0,8024 | 0,7874 |
| AXO | 0,1978 | 0,1976 | 0,3636 | 0,4615 | 0,3656 | 0,5121 |
| CHL | 0,1904 | 0,2002 | 0,7200 | 0,7273 | 0,7178 | 0,7549 |
| FOX | 0,1117 | 0,1149 | 0,8000 | 0,8000 | 0,7102 | 0,6773 |
| **Trung bình** | **0,1568** | **0,1611** | **0,7053** | **0,7040** | **0,7021** | **0,7318** |

Hai seed cho F1 trung bình chênh **0,0013** và BCE chênh 0,0043. Tổng số đơn vị ẩn
chết trên cả năm thuốc là **1** ở cả hai seed, so với **193** của mô hình gốc. Vậy
phép chuẩn hóa không chỉ nâng kết quả mà còn **làm mất luôn độ nhạy với seed** đã
được ghi nhận trước đó. Hai seed vẫn chưa phải một phân phối; đây là phép kiểm tối
thiểu mà dự án yêu cầu, không phải một ước lượng phương sai.

## 10. Kiểm chứng

- `test_readout.py`: 7 test đạt, gồm việc rung "Gốc" nạp **checkpoint gốc đã công bố**
  cho ra đúng logit của `GR1GCN`, và cùng seed cho cùng initialisation.
- `verify_ladder.py`: **30/30** lượt replay lại bằng một đường tính NumPy riêng, tự
  tay áp batch norm và head, khớp logit tới 2e-4 và khớp mọi metric tới 1e-9.
- Dự đoán test của rung "Gốc" khớp **từng chữ số** với file dự đoán đã công bố:
  1.170 dòng trên năm thuốc, sai khác xác suất lớn nhất **0,00e+00**, không một nhãn
  nào lệch. Vậy cột "trước" trong mọi bảng ở trên đúng là mô hình đã công bố, không
  phải một lượt chạy lại gần giống.
- Checkpoint còn sót của một lượt kiểm tra kỹ thuật 3 epoch đã bị phát hiện và xóa;
  bộ đối chiếu nay từ chối mọi checkpoint không phải lượt 200 epoch seed 42.

## 11. Giới hạn

- Một split, và quy tắc chọn dùng validation nên validation không còn là ngoài mẫu.
- Đầu vào vẫn chỉ 812 trong 18.125 cột gene, và ba đặc trưng node đều là đại lượng
  tham chiếu dùng chung, chưa có allele hay đột biến riêng từng chủng. Cái giá của
  giới hạn này được đo riêng ở [thí nghiệm độ phủ](../graphfilter_20261115/PLAN.md).
- Cohort gần như một dòng. Không có kết luận nào về dòng hay serovar mới.
- Trọng số theo lượng tin có cơ sở hình học đúng, hệ số co đi từ 0,0376 lên 0,2915,
  nhưng **kém hơn** phép chuẩn hóa ở bốn trong năm thuốc. Đây là một kết quả âm và
  được ghi là kết quả âm.
