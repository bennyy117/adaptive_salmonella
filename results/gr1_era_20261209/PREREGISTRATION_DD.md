# Chốt trước, đợt DD: mô hình học được họ gene nào gây thuốc nào không (09/12/2026, đêm thứ hai mươi hai)

## Chuyện gì đang treo

Đợt CV bỏ từng nút và thấy `blaCMY` đứng đầu ở AXO và FOX, `blaCARB` thứ hai ở AUG. Phép bỏ nút chỉ nói nút nào quan trọng, không nói mô hình có xếp các họ
cùng cơ chế gần nhau không. Nếu nhúng của 30 họ tự gom theo thuốc thì mô hình học được một thứ giống danh mục; nếu không thì nó chỉ học trọng số từng cột.

## Những gì em đã biết trước khi chạy

- Danh mục đã sửa gán họ nào cho thuốc nào (dùng chung với đợt CQ).
- Em chưa mở bảng nhúng của lần chạy nào.
- **Một chỗ phải chặn trước:** họ nào không xuất hiện ở bộ gen huấn luyện nào thì hàng nhúng của nó giữ nguyên giá trị khởi tạo ngẫu nhiên, nên mọi phép đo
  dưới đây chỉ chạy trên các họ có mặt ở **ít nhất 5** bộ gen huấn luyện.

## Định nghĩa, chốt trước khi chạy

- Lấy checkpoint của đợt CX hạt 42, năm thuốc. Với từng mô hình, lấy 30 hàng nhúng họ gene (`e.weight` từ hàng 810).
- Phép đo một: cosin giữa từng cặp họ đủ điều kiện. Cặp "cùng danh mục" là cặp mà cả hai họ đều nằm trong danh mục đã sửa của **chính thuốc ấy**. So trung
  bình cosin cặp cùng danh mục với trung bình các cặp còn lại; phép hoán vị một phía 10.000 lần, hạt 20261209.
- Phép đo hai, phép dò một họ: dựng bộ gen tổng hợp chỉ mang đúng một họ, chạy qua mô hình, lấy xác suất. Xếp 30 họ theo xác suất ấy.

## Dự đoán, viết trước khi chạy

**DD1.** Ở **ít nhất 3 trên 5** mô hình thuốc, trung bình cosin cặp cùng danh mục cao hơn trung bình cặp còn lại. Tin chừng 55 phần trăm.

**DD2.** Gộp năm mô hình, phép hoán vị một phía cho **p dưới 0,05**. Tin chừng 40 phần trăm.

**DD3.** Ở **ít nhất 4 trên 5** thuốc, họ đứng đầu theo phép dò một họ nằm trong danh mục đã sửa của thuốc ấy. Tin chừng 65 phần trăm.

**DD4.** Ở **cả năm** thuốc, trung vị xác suất dò của các họ trong danh mục cao hơn trung vị của các họ ngoài danh mục. Tin chừng 55 phần trăm.

## Luật đọc kết quả, chốt trước

- DD3 và DD4 đạt: nói được rằng mô hình học đúng họ cơ chế, và đó là một câu tích cực về nó, dù đợt CO đã cho thấy một hồi quy cũng học được.
- DD1 và DD2 trượt: nói rằng nhúng không gom theo thuốc, nên không được vẽ bản đồ nhúng như một phát hiện sinh học.

## Không được nói

- Phép dò một họ là bộ gen tổng hợp, không có thật; nó đo mô hình, không đo sinh học.
- Năm mô hình dùng chung một bảng nhúng khởi tạo nên năm phép đo không độc lập hoàn toàn.
