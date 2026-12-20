# Chốt trước, đợt CF: cho GCN của GR1 biết nút nào là protein nào thì nó có khá lên không (08/12/2026, đêm thứ mười chín)

## Chuyện gì đang treo

Đợt BW, BZ, CD chẩn đoán GCN của GR1 trên dữ liệu Salmonella có hai chỗ yếu: đồ thị không chứa gene kháng thu nhận (hệ quả của
cách chuyển dữ liệu) và nút không có định danh (thiết kế của GR1). Hồi quy L1 trên đúng tập 810 protein ấy, khi biết protein nào
là protein nào, đạt diện tích ROC 0,886 so với 0,758 của GCN. Đợt này sửa đúng chỗ thứ hai trong chính kiến trúc GR1: thêm cho mỗi
nút một vector định danh học được, giữ nguyên mọi thứ khác, và xem GCN có lại gần 0,886 không. Đây là một thay đổi đề xuất được cho
đồ án GR1.

## Những gì em đã biết trước khi chạy

- GCN của GR1 đã công bố: diện tích ROC trung bình 0,758 (AMP 0,789, AUG 0,835, AXO 0,669, CHL 0,848, FOX 0,649); trong cụm `k150`
  0,397.
- L1 trên 810 protein có định danh: 0,886, trong cụm 0,649. L1 trên accessory: 0,966, trong cụm 0,900.
- Em **chưa** huấn luyện GCN nào có định danh nút.

## Định nghĩa, chốt trước khi chạy

- Bản sao `code/gr1_gcn/train_identity.py`; tệp gốc không đổi. Lớp GCN thứ nhất nhận thêm vector định danh 16 chiều của nút (một
  bảng nhúng 810 dòng học cùng mô hình), gộp qua đúng ma trận kề chuẩn hóa như ba đặc trưng cũ. Mọi thứ khác giữ nguyên: lớp thứ hai,
  gộp trung bình, đầu ra, Adam 0,001, lô 32, 200 epoch, hạt 42, phép chia đã công bố, chọn checkpoint theo mất mát tập kiểm tra.
- Định danh nút dựng lại theo đúng thứ tự của `prepare_graphs.py` và phải khớp đặc trưng độ dài protein đã lưu.
- Chấm diện tích ROC trên 234 bộ gen tập kiểm và trong cụm `k150` như đợt BZ.

## Dự đoán, viết trước khi chạy

**CF1.** Diện tích ROC trung bình năm thuốc **ít nhất 0,85**. Tin chừng 60 phần trăm.

**CF2.** Hơn GCN gốc ở **ít nhất 4 trên 5** thuốc. Tin chừng 75 phần trăm.

**CF3.** Diện tích ROC trong cụm `k150` **ít nhất 0,60**. Tin chừng 55 phần trăm.

**CF4.** Vẫn **thấp hơn** 0,886 của L1 trên cùng tập protein. Tin chừng 60 phần trăm.

## Luật đọc kết quả, chốt trước

- CF1 và CF2 đạt: chỗ yếu chính của GR1 trên dữ liệu này là bỏ định danh nút, và thêm định danh là một sửa đổi đáng làm.
- CF2 trượt: định danh không cứu được; chỗ yếu nằm ở đầu vào (thiếu gene kháng) hoặc ở cách gộp.

## Không được nói

- Một lần chạy mỗi thuốc, một phép chia; không có biên độ hạt.
- Đầu vào vẫn không có gene kháng thu nhận, nên kể cả khá lên, mô hình này vẫn không thấy cơ chế.
