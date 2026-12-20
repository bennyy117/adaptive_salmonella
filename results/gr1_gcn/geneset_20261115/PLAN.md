# Kế hoạch: biểu diễn genome bằng TẬP GENE, pooling có học, độ phủ đầy đủ

Viết **trước** khi chạy bất kỳ cấu hình nào. Ngày 2026-11-15.
Chạy theo pipeline gr1: cùng `data/gr1_gcn/accessory_original.npz`, cùng
`data/gr1_gcn/splits.json` (816/117/234, phân tầng riêng theo từng thuốc),
cùng Adam lr 1e-3, batch 32, 200 epoch, seed 42, checkpoint theo BCE validation
thấp nhất, test đánh giá đúng một lần sau khi validation đã chọn xong.

## 1. Vì sao làm, và vì sao không nhắm vào accuracy

Trên split này, mô hình đoán tất cả là nhạy đã đạt accuracy trung bình 0,897.
Bài báo gốc công bố 0,951 ở FOX trong khi sàn FOX là 0,940. Baseline chi2 của
dự án đã 0,9855. Accuracy là thang đã bão hòa, không còn là mục tiêu.

Hai kết quả đã đo của dự án định ra chỗ còn trống:

| Số đã đo | Giá trị | Nguồn |
|---|---|---|
| Hệ số co của mean pooling trên 810 protein STRING | ρ = 0,0376 | `readout_20261114/collapse_measurements.json` |
| Graph protein STRING mang thông tin dự đoán | không, 3 đường kiểm chứng | `graphfilter_20261115/SUMMARY_VI.md` |
| Khoảng cách tới mốc do độ phủ | 0,1850 AP, gấp ~3 lần khoảng cách do kiến trúc | `graphfilter_20261115/same_split_comparison.csv` |

Số đo mới, thực hiện ngày 2026-11-15 trên ma trận accessory gốc:

| Số đo mới | Giá trị |
|---|---|
| Số gene có mặt mỗi genome (toàn bộ 18.125 cột) | trung vị 2.238, trung bình 2.251 |
| Cột chỉ xuất hiện ở đúng 1 genome | 7.504 trên 18.125 |
| Cột có tần suất trong dải 1% đến 99% | 4.073 |
| Số gene có mặt mỗi genome, trong dải đó | trung vị 884 |
| Hiệu đối xứng trung bình giữa hai genome, trong dải đó | 563,6 trên 884, tức ρ ≈ 0,64 |

Kết luận dẫn tới thiết kế: ρ nhảy từ 0,0376 lên khoảng 0,64 khi đổi từ 810
protein STRING sang dải accessory biến thiên. Phần tín hiệu phân biệt nằm ở
dải đó, và nhánh GCN chưa bao giờ nhìn thấy nó. Vậy việc cần làm là đổi **đối
tượng biểu diễn** (tập gene thay cho graph protein) chứ không phải đổi lớp
tích chập.

## 2. Công thức

Genome g được biểu diễn bằng **tập hợp** S_g các gene đang có mặt, trên từ
vựng V đã lọc, không phải bằng vector 18.125 chiều cũng không phải bằng graph.

**2.1 Từ vựng.** V = các cột có tần suất trong dải (0,01 ; 0,99) tính **chỉ
trên 816 genome train của đúng thuốc đó**. Loại 7.504 cột singleton vì chúng
chỉ cho phép học thuộc. Kích thước V phụ thuộc thuốc, khoảng 4.000.

**2.2 Embedding gene, học không cần nhãn.** Trên ma trận train X_tr (816 × |V|):

    C = X_tr^T X_tr                      (đồng xuất hiện gene với gene)
    p_ij = C_ij / ΣC,  p_i = Σ_j p_ij
    PPMI_ij = max(0, log(p_ij / (p_i p_j)))
    PPMI = U Λ U^T  (eigh, PPMI đối xứng)
    e_i = hàng thứ i của U_64 sqrt(Λ_64⁺), chuẩn hóa về chuẩn 1

Cơ sở: PPMI cộng phân rã trị riêng tương đương word2vec SGNS (Levy và Goldberg
2014). Ở bài toán này cấu trúc đồng xuất hiện chính là cấu trúc đồng mang trên
plasmid và yếu tố di động, tức đúng cơ chế gene kháng thuốc di chuyển theo cụm.
Bước này **không dùng nhãn** và **chỉ dùng train**, nên không rò rỉ.

**2.3 Readout có học.** Với u_i là một vô hướng học được cho mỗi gene:

    α_i = exp(u_i) / Σ_{j∈S_g} exp(u_j)      (softmax TRONG genome)
    z_g = Σ_{i∈S_g} α_i e_i

Cơ sở, nối tiếp Mệnh đề 1 ở `readout_20261114/derivation.tex`: với pooling đều,
độ nhạy của vector gộp theo hiệu đối xứng bị chặn trên bởi |Δ|/n, đúng hệ số co
đã đo. Với pooling theo attention, khối lượng đặt lên các phần tử khác nhau là
Σ_{i∈Δ} α_i, không bị ràng buộc phải bằng |Δ|/n, nên cận dưới độ nhạy là khối
lượng attention chứ không phải 1/n. Đây là lý do thay mean bằng attention.

**2.4 Đường rộng.** Logit cuối:

    logit(g) = w · x_V(g) + f(BatchNorm(z_g))

với x_V là vector hiện diện nhị phân trên V, f là Linear(64,32) → ReLU →
Dropout(0,3) → Linear(32,1). Đường rộng chứa hồi quy logistic như trường hợp
riêng, nên nhánh attention chỉ phải học phần dư. Đường rộng dùng weight decay
1e-3, chọn trước, không dò.

## 3. Thang cấu hình

| Rung | Pooling | Đường rộng | Embedding | Hỏi điều gì |
|---|---|---|---|---|
| G0_mean | trung bình đều | không | PPMI | tập gene có tín hiệu không, với pooling đã biết là yếu |
| G1_attn | attention | không | PPMI | attention có gỡ được phần co không |
| G2_wide | không có nhánh tập | có | — | mốc tuyến tính dựng trong cùng vòng lặp |
| G3_wide_attn | attention | có | PPMI | đề xuất đầy đủ |
| A1_shuffle | attention | có | PPMI đã xáo gán gene | cấu trúc đồng xuất hiện có đóng góp gì không |

A1 là ablation, không được phép chọn.

## 4. Quy tắc chốt, không sửa sau khi thấy số

1. Cấu hình đem đánh giá test là cấu hình trong G0 đến G3 có **BCE validation
   trung bình trên 5 thuốc thấp nhất**, chọn **một lần**.
2. Test chỉ chạy một lần, cho cấu hình được chọn và cho G2_wide làm mốc.
3. Chỉ được nói là cải tiến nếu đồng thời: F1 test trung bình vượt 0,6767 của
   GCN đã sửa, **và** số ca kháng thật nhận đúng trên validation không giảm ở
   bất kỳ thuốc nào. Quy tắc thứ hai kế thừa từ báo cáo 45.
4. Nếu A1_shuffle ngang G3_wide_attn thì phải ghi rõ là embedding PPMI không
   đóng góp, dù kết quả chung có tốt.
5. Nếu G2_wide thắng G3_wide_attn thì kết luận là nhánh attention không thêm
   gì, và phải viết ra như một kết quả âm.
6. Mốc ngoài, không được chỉnh: hồi quy logistic trên đủ 18.125 cột, AP
   validation trung bình 0,9438, F1 0,8613; GCN đã sửa, AP validation 0,7021,
   F1 test 0,6767. Nguồn `graphfilter_20261115/same_split_comparison.csv` và
   `readout_20261114/test_evaluation.csv`.

## 5. Rủi ro đã lường trước

816 genome train là ít so với sức chứa của mô hình; chống bằng embedding đóng
băng, 64 chiều, dropout 0,3, weight decay trên đường rộng, dừng sớm theo BCE
validation. Mốc LR 18.125 cột rất cao (AP 0,9438) nên dư địa trên split ngẫu
nhiên gần như bằng không; nếu không vượt thì phải nói thẳng, và giá trị còn lại
là độ bền chéo dòng, sẽ đo ở giai đoạn 2 với phụ lục riêng viết trước.

## 6. Giai đoạn 2, chỉ chạy nếu giai đoạn 1 không thua

Leave lineage out theo cụm `cluster_K20` trong
`results/seqgraph_data/lineage_clusters.csv`, so cấu hình được chọn với mốc
tuyến tính trên cùng fold, kiểm định ghép cặp cộng hiệu chỉnh Holm trên 5 thuốc.
Phụ lục A sẽ được viết trước khi chạy giai đoạn 2.
