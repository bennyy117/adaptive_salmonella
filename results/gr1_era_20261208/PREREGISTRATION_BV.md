# Chốt trước, đợt BV: GCN của bài báo, khi được trao đúng ngân sách gọi kháng của luật (08/12/2026, đêm thứ mười lăm)

## Chuyện gì đang treo

Đợt Q kết luận GCN của dự án hỏng ở ngưỡng 0,5 (ba thuốc không bao giờ gọi kháng) nhưng diện tích ROC 0,65
tới 0,85 nói thứ tự nó xếp có thông tin, và khuyến nghị: báo GCN bằng bỏ sót ở **ngưỡng khớp ngân sách**
như mục AB đã làm cho hồi quy logistic. Việc ấy **chưa từng làm**. Câu hỏi: cho GCN gọi kháng đúng bằng số
bộ gen mà luật gọi, nó bỏ sót bao nhiêu so với luật, và so với L1.

## Những gì em đã biết trước khi chạy

- Dự đoán từng bộ gen của GCN đã công bố (chia ngẫu nhiên, 234 bộ gen tập kiểm, năm thuốc AMP, AUG, AXO,
  CHL, FOX) ở `results/gr1_gcn/`; của GCN huấn luyện lại vượt thời kỳ (đợt Q, mỗi thuốc mỗi chiều một lần
  chạy, toàn bộ thời kỳ kiểm, 454 và 713 bộ gen) ở `gcn_train_*`.
- Diện tích ROC đã công bố: AMP 0,789, AUG 0,835, AXO 0,669, CHL 0,848, FOX 0,649; vượt thời kỳ trung bình
  0,727 và 0,708. Ở 0,5, GCN gọi kháng 0 lần ở chiều thứ nhất và 20 lần ở chiều thứ hai.
- Nhãn của GCN gộp trung gian vào kháng cho AUG, CHL, FOX. Mọi đợt khác bỏ mức trung gian.
- Điểm chia ngẫu nhiên của L1 cho mọi bộ gen có nhãn của hai thời kỳ đã lưu ở `br_diem.pkl` (đợt BR).
- Em **chưa** đếm luật hay L1 trên đúng 234 bộ gen ấy, và chưa cắt GCN ở ngân sách của luật.

## Định nghĩa, chốt trước khi chạy

- **Nhãn chính:** nhãn chỉ R của dự án (bỏ mức trung gian), cho cả luật, GCN và L1. Nhãn của GCN (gộp trung
  gian vào kháng) báo kèm, không chấm.
- **Ngân sách của luật:** với mỗi thuốc và mỗi tập kiểm, số bộ gen có nhãn mà luật (danh mục sửa) gọi kháng.
  GCN và L1 gọi kháng đúng chừng ấy bộ gen điểm cao nhất, nhóm điểm hòa chia đều. Vì cùng số lần gọi, hơn
  kém về bỏ sót bằng đúng hơn kém về báo nhầm.
- **Ba tập kiểm:** 234 bộ gen đã công bố; thời kỳ cũ trọn vẹn (GCN học trên thời kỳ mới); thời kỳ mới trọn
  vẹn (GCN học trên thời kỳ cũ).

## Dự đoán, viết trước khi chạy

**BV1.** Trên 234 bộ gen đã công bố, ở ngân sách của luật, GCN bỏ sót **nhiều hơn** luật ở **cả năm** thuốc.
Tin chừng 85 phần trăm.

**BV2.** Gộp năm thuốc trên 234 bộ gen ấy, GCN bỏ sót **ít nhất gấp ba** luật. Tin chừng 60 phần trăm.

**BV3.** Trên trọn hai thời kỳ (GCN vượt thời kỳ, mười ô thuốc nhân chiều), ở ngân sách của luật, GCN bỏ sót
nhiều hơn luật ở **cả mười** ô. Tin chừng 85 phần trăm.

**BV4.** Trên 234 bộ gen ấy, ở ngân sách của luật, L1 (điểm chia ngẫu nhiên của đợt BR) bỏ sót **ít hơn** GCN,
gộp năm thuốc. Tin chừng 80 phần trăm.

## Luật đọc kết quả, chốt trước

- BV1 và BV3 đạt: kể cả khi sửa xong chỗ cắt, mô hình của bài báo vẫn thua bảng tra ở mọi thuốc; câu "chỉ là
  chuyện ngưỡng" của đợt Q phải nói hẹp lại thành "F1 bằng không là chuyện ngưỡng, còn thua luật thì không".
- BV1 trượt ở thuốc nào: ở thuốc ấy GCN có thể thay luật ở ngân sách bằng nhau, và phải ghi rõ.

## Không được nói

- Một lần chạy GCN mỗi thuốc mỗi chiều; không có biên độ hạt.
- 234 bộ gen là một tập kiểm nhỏ; mỗi thuốc chỉ vài chục ca kháng.
