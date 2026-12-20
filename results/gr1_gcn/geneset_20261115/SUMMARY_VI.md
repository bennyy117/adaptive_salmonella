# Kiến trúc mới: biểu diễn genome bằng tập gene, pooling có học, độ phủ đầy đủ

Chạy ngày 2026-11-15 theo pipeline gr1, kế hoạch chốt trước ở `PLAN.md`.
Cùng split 816/117/234, cùng Adam lr 1e-3, batch 32, 200 epoch, seed 42,
checkpoint theo BCE validation thấp nhất, test đánh giá **đúng một lần**.

## 1. Ba kết luận

**Một. Dự đoán của kế hoạch đã đúng: nút thắt là độ phủ đầu vào, không phải
kiến trúc đồ thị.** Đổi từ graph trên 810 protein STRING sang tập gene trên
4.000 cột accessory làm F1 test trung bình đi từ 0,6767 lên **0,8543**, recall
từ 0,6619 lên **0,8363**, tỉ lệ bỏ sót ca kháng từ 0,338 xuống **0,164**,
AUROC từ 0,8969 lên **0,9607**.

**Hai. So với mốc trung thực nhất thì chỉ ngang bằng, không hơn.** Hồi quy
logistic trên đủ 18.125 cột cho AP test 0,9010 và F1 0,8475; mô hình mới cho
0,9055 và 0,8543. Chênh lệch trung bình AP là **+0,0045**, F1 là **+0,0068**.
McNemar p từ 0,5 đến 1,0 ở cả 5 thuốc. Khoảng tin cậy duy nhất không chứa 0 là
CHL, và nó **ngược chiều** (âm 0,0322). Không được nói là vượt hồi quy logistic.

**Ba. Embedding PPMI không đóng góp gì.** Rung ablation xáo gán gene với vector
(`A1_shuffle`) cho BCE validation 0,0673 so với 0,0662 của bản thật, F1 0,9060
so với 0,8979. Theo quy tắc 4 của kế hoạch, phải ghi nhận cấu trúc đồng xuất
hiện gene không mang thêm thông tin nào đo được. Hệ số tập trung attention chỉ
1,10 đến 2,13 lần so với đều, tức attention học được một phép tái trọng số nhẹ
chứ không chọn ra một nhóm determinant thưa.

## 2. Số đo làm cơ sở cho thiết kế

Đo trên ma trận accessory gốc trước khi chạy bất cứ mô hình nào:

| Số đo | Giá trị |
|---|---|
| Hệ số co của mean pooling trên 810 protein STRING | ρ = 0,0376 |
| Hiệu đối xứng trung bình trên dải accessory 1% đến 99% | 563,6 trên 884, ρ ≈ 0,64 |
| Cột chỉ xuất hiện ở đúng một genome, đã loại | 7.504 trên 18.125 |
| Từ vựng còn lại sau lọc, tính trên train từng thuốc | 3.956 đến 4.018 |
| Số gene có mặt mỗi genome trong từ vựng đó | trung vị 900 |

ρ nhảy 17 lần khi đổi đối tượng biểu diễn. Đó là lý do thay graph bằng tập gene.

## 3. Thang cấu hình, chọn trên validation

| Rung | BCE val | AP val | F1 val | Recall val | Ca kháng nhận đúng |
|---|---|---|---|---|---|
| **G3_wide_attn** | **0,0662** | 0,9566 | 0,8979 | 0,8856 | **54 / 61** |
| A1_shuffle (ablation) | 0,0673 | 0,9544 | 0,9060 | 0,8899 | 53 / 61 |
| G2_wide | 0,0754 | 0,9406 | 0,8641 | 0,8602 | 52 / 61 |
| G1_attn | 0,0821 | 0,9425 | 0,8820 | 0,8502 | 51 / 61 |
| G0_mean | 0,0958 | 0,9114 | 0,8434 | 0,8074 | 49 / 61 |

Quy tắc chốt trước chọn **G3_wide_attn**, tức đường rộng cộng pooling theo
attention. Thứ tự này cũng xác nhận hai điều của phần dẫn giải: pooling đều
(G0) kém nhất, và thêm attention vào đường rộng (G2 lên G3) có cải thiện.

Mô hình có 10.154 đến 10.278 tham số, bằng khoảng 40% của GCN gốc.

## 4. Test, đánh giá một lần

| Thuốc | F1 mới | F1 mốc LR 18.125 | F1 GCN đã sửa | AP mới | AP mốc LR |
|---|---|---|---|---|---|
| AMP | 0,8718 | 0,8919 | 0,7143 | 0,9422 | 0,9258 |
| AUG | 0,8727 | 0,8727 | 0,6538 | 0,9086 | 0,8858 |
| AXO | 0,8387 | 0,8571 | 0,7879 | 0,9393 | 0,9564 |
| CHL | 0,8085 | 0,8333 | 0,7660 | 0,8223 | 0,8545 |
| FOX | 0,8800 | 0,7826 | 0,4615 | 0,9153 | 0,8828 |
| **Trung bình** | **0,8543** | 0,8475 | 0,6767 | **0,9055** | 0,9010 |

Trung bình các chỉ số khác của cấu hình mới trên test: recall 0,8363 so với
0,7964 của mốc LR và 0,6619 của GCN đã sửa; AUROC 0,9607; bỏ sót ca kháng
0,1637 so với 0,3381 của GCN đã sửa.

Rung `G2_wide` chạy trong cùng vòng lặp cho F1 test 0,8358 và AP 0,8914, tức
nhánh attention đóng góp thêm 0,0185 F1 trên test.

## 5. Quy tắc 3 của kế hoạch: ca kháng thật nhận đúng, trên validation

| Thuốc | Số ca kháng | GCN đã sửa | LR 18.125 | Kiến trúc mới |
|---|---|---|---|---|
| AMP | 20 | 18 | 18 | 19 |
| AUG | 14 | 9 | 13 | 13 |
| AXO | 7 | 2 | 4 | 6 |
| CHL | 13 | 9 | 9 | 9 |
| FOX | 7 | 6 | 7 | 7 |
| **Tổng** | **61** | 44 | 51 | **54** |

Không thuốc nào giảm, nên lần này được phép nói là nhận diện ca kháng tốt hơn
so với nhánh GCN. So với mốc LR thì hơn 3 ca, chưa đủ để là một tuyên bố thống kê.

## 6. Accuracy đọc kèm mức sàn, không đọc kèm bài báo gốc

**Đã sửa ngày 17/11/2026.** Bảng ở mục này trước đây có tiêu đề "đối chiếu với
bài báo gốc, trên chính thang của họ" và hai dòng cho bài báo. Cả hai đã bị gỡ:
bài báo gốc **không công bố accuracy**, và hai con số 0,911 với 0,951 của bảng S4
là một **chỉ số không nêu tên**, chỉ cho hai thuốc AMP và FOX. Xem
[CORRECTION_20261117.md](../CORRECTION_20261117.md).

| | accuracy trung bình 5 thuốc |
|---|---|
| Đoán tất cả là nhạy | 0,8966 |
| GCN đã sửa | 0,9402 |
| Hồi quy logistic 18.125 cột | 0,9726 |
| **Kiến trúc mới** | **0,9709** |

Balanced accuracy của kiến trúc mới là 0,9114, tức con số accuracy không đến
từ việc đoán tất cả là nhạy. Theo từng thuốc: AMP 0,9573, AUG 0,9701, AXO
0,9786, CHL 0,9615, FOX 0,9872.

## 7. Kiểm chứng

Mười một kiểm tra đơn vị đều đạt, trong đó có: từ vựng không
đổi khi đảo toàn bộ nhãn và giá trị của validation và test; công thức PPMI khớp
tính tay; attention là phân phối và bỏ qua phần đệm; trọng số đều bằng đúng
trung bình; hàm đo trùng khớp từng chữ số với nhánh readout.

Replay độc lập bằng NumPy cho cả **25 trên 25** lượt: sai khác AP, AUROC, F1 và
BCE đều **bằng 0**, sai khác logit lớn nhất 5,3e-5 do float32 với float64.

Mốc LR 18.125 cột tái lập đúng số đã công bố trước đây (AP validation AMP
0,9674, AUG 0,9812, AXO 0,9240, CHL 0,8462, FOX 1,0000).

## 8. Giới hạn

Thứ nhất, ngang bằng chứ không vượt hồi quy logistic, nên chưa có cơ sở nói
kiến trúc này đáng dùng thay mô hình tuyến tính. Thứ hai, embedding PPMI là
null, nên phần "học biểu diễn gene" của đề xuất đã bị dữ liệu bác. Thứ ba, toàn
bộ kết quả vẫn trên split ngẫu nhiên của một cohort gần như một dòng, tức vẫn
chịu rò rỉ cấu trúc quần thể giống như bài báo gốc; giai đoạn 2 theo cụm dòng
chưa chạy. Thứ tư, 816 genome huấn luyện là ít, train loss xuống tới 0,0009 ở
các rung có đường rộng, nên chỉ có checkpoint theo validation giữ cho kết quả
dùng được.

## 9. Tệp

`PLAN.md` kế hoạch chốt trước. `ladder_validation.csv` và `ladder_summary.csv`
thang validation. `test_evaluation.csv` và `TEST_SELECTION.json` đánh giá test
một lần. `full_matrix_baseline.csv` mốc LR 18.125 cột. `comparison_G3_wide_attn_vs_lr18125_*.csv`
so sánh ghép cặp. `verification.csv` replay độc lập. Mã nguồn ở `code/gr1_geneset/`.
