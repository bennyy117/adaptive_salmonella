# Chốt trước, đợt CN: GCN của GR1 sau khi chữa đầu ra có còn xếp ngược trong dòng không (08/12/2026, đêm thứ hai mươi)

## Chuyện gì đang treo

Đêm nay em mới đọc các thí nghiệm GCN tháng 11 trong `results/gr1_gcn/` (một agent đọc, em tự kiểm lại các số chính). Thí nghiệm
`readout_20261114` đã cho thấy bản GCN đã công bố có **đầu ra sụp**: 36 tới 41 trên 64 đơn vị ẩn của đầu phân loại chết trên toàn cohort, ba
thuốc có trần xác suất dưới 0,5. Chỉ thêm chuẩn hóa vector readout (256 tham số, gọi là bản chuẩn hóa) thì diện tích ROC tập kiểm, đánh giá một
lượt, lên **0,8937; 0,9003; 0,9435; 0,9163; 0,8305** (trung bình 0,8969), so với 0,758 của bản đã công bố. Dự đoán tập kiểm của bản chuẩn hóa nằm
trên đĩa (`test_predictions_M1_norm_{thuốc}.csv`), nhưng chưa ai đo nó **bên trong dòng**. Mọi câu của em ở đợt BZ và CD ("GCN xếp ngược trong
dòng", 0,397 và 0,454) là về bản đã sụp. Câu hỏi: chuyện xếp ngược thuộc về chỗ sụp, hay về kiến trúc.

## Những gì em đã biết trước khi chạy

- Bản đã công bố: trong dòng 0,397 (đợt BZ, cụm k150); cụm giải thích 0,604 phương sai điểm (BZ4).
- Bản chuẩn hóa: năm con số diện tích ROC ở trên; bỏ toàn bộ cạnh chỉ làm AP validation giảm 0,013 (tháng 11).
- Đối chứng cùng split: bảng tra dòng 0,872; L1 trên nút có định danh 0,886, trong dòng 0,649; L1 accessory 0,966, trong dòng 0,900 (đợt BW, BZ).
- Từ việc theo dõi tiến độ huấn luyện đêm nay: bản có định danh (CF) đã xong AMP với diện tích ROC 0,886; bản có định danh cộng họ gene (CL) đang
  ở AMP với BCE validation chừng 0,06, thấp hơn nhiều mức 0,1311 của bản chuẩn hóa ở AMP. Em chưa thấy số nào khác của CF hay CL.
- Em **chưa** mở tệp dự đoán của bản chuẩn hóa.

## Định nghĩa, chốt trước khi chạy

- **Trong dòng:** như đợt BZ: cặp (kháng, không kháng) cùng cụm k150, gộp năm thuốc, hòa tính một nửa.
- **Phương sai cụm giải thích (eta bình phương):** đúng như BZ4 trong `part_bz.py`: trên xác suất của dự đoán tập kiểm, chỉ các cụm k150 có ít
  nhất hai bộ gen tập kiểm, tính riêng từng thuốc rồi lấy trung bình không trọng số qua năm thuốc. (Bản đầu của tệp này viết "trên logit, trung
  bình có trọng số"; em sửa cho khớp BZ4 trước khi tính bất cứ gì, vì CN2 so với con số 0,604 của BZ4.)
- **So với CL:** trung bình diện tích ROC năm thuốc trên cùng 234 bộ gen tập kiểm mỗi thuốc.

## Dự đoán, viết trước khi chạy

**CN1.** Diện tích ROC trong dòng của bản chuẩn hóa **ít nhất 0,60**. Tin chừng 60 phần trăm.

**CN2.** Cụm k150 giải thích **ít hơn 0,604** phương sai điểm của bản chuẩn hóa. Tin chừng 65 phần trăm.

**CN3.** Trung bình diện tích ROC năm thuốc của CL **cao hơn bản chuẩn hóa ít nhất 0,03**. Tin chừng 75 phần trăm (đã biết BCE validation AMP của CL).

## Luật đọc kết quả, chốt trước

- CN1 đạt: chuyện xếp ngược trong dòng là của bản đã sụp; đợt BZ và CD phải nói hẹp lại thành "bản đã công bố".
- CN1 trượt: kể cả khi đầu ra không sụp, ba đặc trưng cấu trúc vẫn chủ yếu mang dòng.
- CN3 đạt: thông tin gene kháng là thứ GCN thiếu, không chỉ điều kiện số của đầu ra.

## Không được nói

- Bản chuẩn hóa là của thí nghiệm tháng 11, một hạt, một split; em chỉ đo lại trên dự đoán đã lưu.
- Trong dòng chỉ dùng được các cụm có cả hai lớp trong tập kiểm.
