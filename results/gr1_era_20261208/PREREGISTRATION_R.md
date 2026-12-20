# Chốt trước đợt R, viết sau khi có P, trước khi đo R

Viết sau khi đã thấy toàn bộ kết quả P, và trước khi chạy bất kỳ phép đo nào của R. Đây là một câu
hỏi mới sinh ra từ P, nên nó có chốt trước riêng chứ không gộp vào chốt trước của P.

## Câu hỏi

P cho thấy mô hình 4.073 cột accessory mất 0,173 tỉ lệ bỏ sót khi phải vượt ranh giới thời kỳ, còn
mô hình 30 cột họ gene chỉ mất 0,010 và luật tra gene không mất gì. P5 lại trượt: chỉ 3 trên 7
thuốc có tỉ lệ kháng khác nhau giữa hai thời kỳ, nên giả thuyết "nhận ra thời kỳ thì được một mức
nền miễn phí" không phủ được bốn thuốc còn lại.

Giả thuyết thay thế: mô hình nhiều chiều đang **nhớ dòng**. Nội dung accessory gần như là chữ ký
của dòng, nên dưới phép chia ngẫu nhiên, mỗi bộ gen trong tập kiểm gần như chắc có họ hàng gần
trong tập huấn luyện, và mô hình chỉ cần tra "dòng này có kháng không". Khi đổi thời kỳ thì tập
dòng đổi, và cái tra cứu đó hết dùng được. Luật tra gene miễn nhiễm vì nó đọc cơ chế chứ không đọc
dòng.

## Đã biết trước khi viết

- `cluster_K150` và `cluster_K300` có sẵn trong `results/gr1_gcn/lineage_20261116/folds.csv`.
- Dự án đã dùng GroupKFold theo dòng ở nhiều chỗ, nhưng **chưa** ai chạy một mô hình **chỉ** có
  danh tính dòng làm đặc trưng, để xem mô hình nhiều chiều hơn được bao nhiêu so với nó.
- CHƯA xem: bất kỳ con số nào của R.

## Dự đoán

- **R1.** Mô hình chỉ dùng danh tính dòng (một nóng theo `cluster_K150`), chia ngẫu nhiên, có tỉ lệ
  bỏ sót nằm trong **0,05** của mô hình 4.073 cột accessory cũng chia ngẫu nhiên, trung bình 7
  thuốc chính. Nếu đúng thì phần lớn thứ mô hình lớn làm dưới phép chia ngẫu nhiên là tra dòng.
- **R2.** Mô hình chỉ dùng dòng mất **ít nhất bằng** mô hình accessory khi vượt thời kỳ, tức khoảng
  cách của nó từ 0,173 trở lên ở thời kỳ cũ.
- **R3.** Với **bốn** thuốc không chênh tỉ lệ kháng (AUG, AXO, CHL, FOX): tỉ lệ bộ gen kháng ở thời
  kỳ cũ mà dòng của nó **không chứa** một bộ gen kháng nào ở thời kỳ mới, từ **0,25** trở lên,
  trung bình bốn thuốc. Tức dòng mang kháng đã thay, dù mức kháng chung không đổi.

## Không được nói

- "Nhớ dòng" ở đây là một phép đo về đặc trưng, không phải lời buộc tội mô hình. Một mô hình tra
  dòng vẫn có ích khi dòng ổn định; vấn đề chỉ xuất hiện khi ta báo con số chia ngẫu nhiên như thể
  nó đo khả năng tổng quát hoá.
- `cluster_K150` là một cách cắt cây, không phải định nghĩa sinh học của dòng. Phải báo kèm K300.
