# Chốt trước đợt HAT: mở rộng đặc trưng sang mức allele và đưa danh mục vào trong mô hình cho bài toán MIC thứ tự có kiểm duyệt

Viết ngày 27/12/2026 (lệnh `date` chạy lúc 20:06:12 +0700), TRƯỚC mọi lần khớp mô hình của đợt này. Không sửa tệp này sau khi chạy.

## Vì sao đợt này tồn tại

Hai khoảng trống khoa học mở trực tiếp từ đợt HAL và phần Giới hạn của Bản thảo 2:

1. **Hạn chế về biểu diễn đặc trưng:** Phần Giới hạn của Bản thảo 2 ghi rõ *"Representations that do not start from the thirty families, at the level of alleles, k-mers or sequence, remain untested for the ordinal problem."* Đợt HAL cho thấy trên 10 serovar mới, đường ống 30 họ (`P1a`) bỏ sót **70 / 2.172** ca kháng — kém hơn quy tắc danh mục allele một mình (**49 / 2.172**), và **18 trên 29** ca mà phép ghép bắt thêm là gentamicin mang `grdA` (17 ca) hoặc `armA` (1 ca), những gene không có trong 30 họ. Phép đếm khả thi cho thấy `grdA` có **13 bộ gen huấn luyện** (và 21 bộ gen ở 10 serovar mới), `ant(2'')-Ia` có 57 huấn luyện, `aac(3)-VIa/IId/IVa` phân tách rõ với `aac(6')-Ib`, `sul3` có 3 huấn luyện (10 mới), `cmlA1` có 3 huấn luyện (7 mới), `qnrB` có 13 huấn luyện (19 mới). Ngược lại, `armA` và `catA1/catA2` có **0 bộ gen huấn luyện**.
2. **Đưa danh mục vào trong mô hình so với giữ ở tầng quyết định:** Ở mục 6 (đợt HQ), đưa điểm của một bộ phân loại học được vào mô hình thứ tự làm đặc trưng đã thất bại, trong khi giữ nó làm chốt chặn tầng quyết định thì thắng. Câu hỏi song song ở đây: nếu đưa thẳng **7 cột chỉ báo danh mục allele theo thuốc** (`alB`) vào trong mô hình thứ tự (nhờ đó các allele có 0 mẫu huấn luyện như `armA`, `catA2` được gom chung cột với `aac(3)`, `floR`), mô hình một mình có đánh bại được phép ghép tầng quyết định (`A + quy tắc`) hay không?
3. **Tác dụng phụ chiều cao lên trọng số tỉ số mật độ:** Tăng từ 30 lên 67 đặc trưng vừa giúp phân biệt (`grdA`, tách `aac(3)` khỏi `aac(6')`), vừa có thể làm bộ phân biệt miền trong `conformal_trong_so` tách serovar mới dễ hơn nữa → làm sụp cỡ mẫu hiệu dụng Kish và tụt tỉ lệ dám quyết. Vì vậy đợt này chạy thêm biến thể chẩn đoán **`B_w30`** (mô hình thứ tự dùng 67 đặc trưng allele, nhưng trọng số tỉ số mật độ giữ trên 30 họ `P1a`) để tách bạch hai cơ chế.

## Thiết kế và bốn nhánh

Dùng đúng khung của đợt **HAL** (7 thuốc có điểm gãy CLSI: `amoxicillin/clavulanic acid`, `cefoxitin`, `chloramphenicol`, `ciprofloxacin`, `gentamicin`, `nalidixic acid`, `sulfisoxazole`), nhãn kháng đúng theo CLSI (`nhan_khang(..., "kiem_duyet")`), và đúng `BoDuDoanMIC(alpha=0.10, can_bang=True, cheo_dong=True, trong_so=True)`.

- **Nhánh A (`P1a`, 30 đặc trưng):** ma trận 30 họ gene của HAG/HAL. Phải tái lập y nguyên `hal_theo_bo_gen.csv` (Cổng G0).
- **Nhánh B (`P1a + allele`, 67 đặc trưng):** ghép `P1a` (30 cột) với mọi ký hiệu NDARO (từ `hal_allele.ky_hieu` trên `hag_sp_gene_ndaro.csv`) hiện diện ở **3 đến $N-3$ bộ gen huấn luyện** (37 cột, lọc hoàn toàn trên tập huấn luyện 1.677 bộ gen, không nhìn tập test, không dùng ánh xạ thuốc hay nhãn MIC).
- **Nhánh `B_w30` (chẩn đoán tách cơ chế):** mô hình thứ tự khớp trên 67 cột của nhánh B, nhưng trọng số tỉ số mật độ `ti_so_mat_do` tính trên 30 cột của nhánh A.
- **Nhánh C (`P1a + 7 cột danh mục`, 37 đặc trưng):** ghép `P1a` (30 cột) với 7 cột nhị phân `alB` (`AUG, FOX, CHL, CIP, NAL, GEN, FIS`) từ `hal_allele_bo_gen_B.csv`.

Đánh giá trên **hai bối cảnh** (đều với nhãn CLSI đúng và cùng nguồn chú giải BV-BRC NDARO cho công bằng giữa A, B, C):
1. **Chính — Kiểm định ngoài trên 10 serovar mới** (`tap == "moi"`, 14.683 quan sát, 2.172 ca kháng, 62 ô có ≥ 20 đọc chính xác), kèm đối chứng 3 serovar cohort (`doi_chung`, 6.001 quan sát, 502 ca kháng).
2. **Phụ — Cohort bỏ một serovar (LOSO, 8 serovar)** trên 7 thuốc có điểm gãy (11.563 quan sát, 868 ca kháng, 51 ô độ phủ).

## Cổng nhất quán (G0)

- Trên tất cả 20.684 dòng của `hal_theo_bo_gen.csv`, nhánh **A** phải khớp tuyệt đối (`0` dòng lệch) về `muc_tren_R`, `chac_R`, và `chac_ghep`. Trượt cổng này thì dừng, không chấm.

## Tám dự đoán (mỗi cái một độ tin %)

- **HAT1** (tin 75) Trên 10 serovar mới (`moi`), nhánh **B** (mức allele, 67 cột) giảm bỏ sót **gentamicin** xuống **≤ 12 ca** (so với 23 ca của nhánh A, tức bắt được ít nhất quá nửa số ca `grdA`).
- **HAT2** (tin 70) Trên 10 serovar mới (`moi`), nhánh **B** giảm tổng số ca bỏ sót xuống **dưới 70** (so với 70/2.172 của nhánh A).
- **HAT3** (tin 65) Trên 10 serovar mới (`moi`), mở rộng 30 → 67 cột làm tăng độ bảo thủ của trọng số tỉ số mật độ: nhánh **B** có tỉ lệ gọi chắc **thấp hơn** nhánh A (`chac_B < 0,6826`) VÀ trung vị tỉ số cỡ mẫu hiệu dụng Kish (`ESS / n_hc`) trên 70 lô (10 serovar × 7 thuốc) của B **thấp hơn** của A.
- **HAT4** (tin 75) Trên 10 serovar mới (`moi`), nhánh **C** (đưa 7 cột danh mục vào trong mô hình) giảm tổng số ca bỏ sót xuống **≤ 55** (so với 70 của nhánh A).
- **HAT5** (tin 65) Trên 10 serovar mới (`moi`), nhánh **C một mình** vẫn **không** vượt được phép ghép tầng quyết định `A + quy tắc` về bỏ sót (`sot_C > 41`, tức vẫn bỏ sót nhiều hơn 41/2.172 ca).
- **HAT6** (tin 70) Trên 10 serovar mới (`moi`), ghép thêm quy tắc tầng quyết định vẫn giảm (hoặc giữ) bỏ sót cho cả B và C (`sot(B+qt) < sot(B)` và `sot(C+qt) <= sot(C)`), VÀ số ca bỏ sót của `B + quy tắc` nằm trong khoảng **[38, 44]** (sát 41 của `A + quy tắc`, vì mọi ca còn sót đều không mang allele danh mục).
- **HAT7** (tin 70) Trên 10 serovar mới (`moi`), độ phủ hai phía trung bình qua 62 ô có ≥ 20 đọc chính xác giữ **≥ 0,90** ở **cả ba nhánh A, B, C**.
- **HAT8** (tin 60) Trên **cohort LOSO** (8 serovar, 7 thuốc, 868 ca kháng), nhánh **B** có số ca bỏ sót **≤ nhánh A**, nhưng tỉ lệ gọi chắc của B giảm ít nhất 1 điểm phần trăm so với A (`chac_loso_B <= chac_loso_A - 0,01`).

Dự báo số lần trượt: `0,25 + 0,30 + 0,35 + 0,25 + 0,35 + 0,30 + 0,30 + 0,40 = 2,50` trên 8 phép thử thật (độ tin trung bình 68,8%).

## Quy tắc rỗng

- Mọi nhánh (A, B, `B_w30`, C) phải khớp hội tụ và không sinh NaN trên tất cả 7 thuốc; nếu một nhánh thiếu thuốc thì dự đoán liên quan là `khong_phai_phep_thu`.
- Nếu số ô có ≥ 20 đọc chính xác dưới 50 thì HAT7 là `khong_phai_phep_thu`.

## Quy tắc đọc

- Nếu **HAT1 và HAT2 cùng ĐẠT**, Bản thảo 2 được viết rằng bổ sung đặc trưng mức allele đóng được phần lớn lỗ hổng gentamicin (`grdA`) trên serovar mới mà không cần quy tắc ngoài, kèm giá trả về tỉ lệ dám quyết (HAT3) và đối chứng `B_w30` để chỉ rõ giá đó đến từ trọng số mật độ hay từ mô hình.
- Nếu **HAT5 ĐẠT**, câu kết luận của mục 6 và mục 8 mở rộng mạnh hơn: ngay cả khi đưa thẳng **danh mục allele** vào làm đặc trưng trong mô hình thứ tự, phép ghép tầng quyết định vẫn an toàn hơn mô hình một mình.
- Nếu **HAT5 TRƯỢT** (`sot_C <= 41`), phải ghi thẳng rằng đưa danh mục vào trong mô hình đuổi kịp hoặc vượt phép ghép tầng quyết định, và so sánh thêm tỉ lệ dám quyết giữa `C` và `A + quy tắc`.
- In đủ bảng theo từng thuốc và từng serovar cho cả bốn nhánh (A, B, `B_w30`, C) cùng bản ghép quy tắc, chống chọn lọc.
