# Chốt trước, đợt EC: gộp nhiều dấu hiệu không cần nhãn lại thì có cờ không (13/12/2026, đêm thứ hai mươi sáu)

## Chuyện gì đang treo

Đợt EB thử từng thông số lắp ráp một. Nếu không cái nào đủ thì câu tiếp theo là: gộp chúng lại, cộng thêm vài dấu hiệu khác cũng **không cần nhãn** (cỡ
nhóm sinh đôi, độ hiếm của dòng), thì có cờ dùng được không.

## Những gì em đã biết trước khi chạy

- Mọi con số của đợt A11 và EA, EB (EB chạy trước EC trong cùng đêm; em ghi rõ EC là phép thử **sau khi** đã thấy EB).
- 21 bộ gen dương trên gần 1.100 bộ gen luật gọi âm.

## Định nghĩa, chốt trước khi chạy

- Đặc trưng, tất cả tính được **không cần nhãn nào**: độ dài lắp ráp, số contig, N50, ba thứ ấy ở bản chuẩn hóa trong cụm k150, cỡ nhóm sinh đôi của bộ
  gen, cỡ cụm k150 của nó, và số allele nó mang.
- Hồi quy L1 (`liblinear`, `tol` 1e-6), C chọn bằng CV năm lớp phân tầng **trong tập huấn luyện của mỗi vòng**, đánh giá bằng CV năm lớp phân tầng lồng
  nhau, hạt 0. Số báo là diện tích ROC gộp của các vòng ngoài.
- Và một đối chứng hoán vị: xáo nhãn 200 lần, hạt 20261213, lấy phân vị 95 của diện tích ROC.

## Dự đoán, viết trước khi chạy

**EC1.** Diện tích ROC CV lồng nhau **dưới 0,75**. Tin chừng 70 phần trăm.

**EC2.** Nó **cao hơn** phân vị 95 của đối chứng hoán vị. Tin chừng 55 phần trăm.

**EC3.** Nó **không** cao hơn đặc trưng tốt nhất của đợt EB quá 0,05. Tin chừng 60 phần trăm.

**EC4.** Ở ngân sách bằng 5 phần trăm số bộ gen luật gọi âm, mô hình bắt được **dưới một nửa** số ca bỏ sót. Tin chừng 65 phần trăm.

## Luật đọc kết quả, chốt trước

- EC1 và EC4 đạt: không có cờ không cần nhãn nào dùng được, và câu kết của dự án là cờ hậu kiểm của đợt DS.
- EC1 trượt: có cờ, và phải đo giá của nó rồi so với cờ hậu kiểm.

## Không được nói

- EC chạy sau khi đã thấy EB, nên nó **không** phải phép thử độc lập với EB; em ghi rõ ở đây.
