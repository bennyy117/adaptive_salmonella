# Chốt trước, đợt CL: cho GCN của GR1 cả định danh nút lẫn họ gene kháng làm nút (08/12/2026, đêm thứ mười chín)

## Chuyện gì đang treo

Đợt CF sửa chỗ yếu thuộc thiết kế GR1 (nút không định danh). Chỗ yếu kia thuộc cách chuyển dữ liệu: đồ thị Salmonella không có gene kháng
thu nhận, vì bước lọc protein kháng thuốc và độc lực của bản GR1 trên Klebsiella không làm được ở đây. Đợt này làm gần nhất với bản gốc mà dữ
liệu cho phép: thêm vào mỗi đồ thị 30 họ gene kháng của AMRFinderPlus mà bộ gen mang, như những nút có định danh, đứng riêng vì không có cạnh
STRING. Ma trận accessory không dùng được cho việc này vì gần như không có cột beta lactamase nào.

## Những gì em đã biết trước khi chạy

- GCN của GR1 đã công bố: diện tích ROC trung bình 0,758. L1 trên accessory 0,966; L1 trên 30 họ gene, trên đúng phép chia này, em chưa tính.
- Đợt CF đang chạy; em **chưa** thấy diện tích ROC tập kiểm nào của nó. Mất mát tập kiểm tra của AMP ở epoch 40 là 0,19, so với chừng 0,45 của
  bản gốc, nên em biết định danh có giúp ít nhất trên AMP.

## Định nghĩa, chốt trước khi chạy

- Bản sao `code/gr1_gcn/train_identity_amr.py`, dựng trên `train_identity.py` của đợt CF. Mỗi đồ thị thêm một nút cho mỗi họ gene trong 30 họ
  mà bộ gen mang; nút ấy có định danh riêng (810 cộng 30 dòng nhúng), ba đặc trưng cũ bằng 0 trước chuẩn hóa, và chỉ có cạnh tự nối. Mọi thứ
  khác giữ nguyên như đợt CF.
- Chấm diện tích ROC trên 234 bộ gen tập kiểm và trong cụm `k150`.

## Dự đoán, viết trước khi chạy

**CL1.** Diện tích ROC trung bình năm thuốc **ít nhất 0,95**. Tin chừng 60 phần trăm.

**CL2.** Hơn bản CF (chỉ định danh) ở **ít nhất 4 trên 5** thuốc. Tin chừng 65 phần trăm.

**CL3.** Diện tích ROC trong cụm `k150` **ít nhất 0,85**. Tin chừng 55 phần trăm.

## Luật đọc kết quả, chốt trước

- CL1 đạt: khi được cho đúng thứ bản GR1 gốc vốn có (protein kháng thuốc làm nút, có định danh), kiến trúc GR1 lên ngang mô hình tuyến tính tốt
  nhất; chỗ thua trên Salmonella là do đầu vào và do bỏ định danh, không phải do bản thân phép tích chập đồ thị.
- CL1 trượt: kể cả có đủ thông tin, kiến trúc ấy vẫn kém một mô hình tuyến tính.

## Không được nói

- Một lần chạy mỗi thuốc. Họ gene đứng riêng không có cạnh, nên phần "đồ thị" không đóng góp gì cho chúng.
