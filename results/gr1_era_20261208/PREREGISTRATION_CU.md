# Chốt trước, đợt CU: lợi thế của bảng tra khi triển khai từng năm có vượt qua dao động ngẫu nhiên không (08/12/2026, đêm thứ hai mươi)

## Chuyện gì đang treo

Câu đầu đề của sổ cái (A1): triển khai từng năm, 2017 tới 2022, bảng tra bỏ sót 9 và báo nhầm 7, L1 trên 30 họ gene bỏ sót 16 và báo nhầm 6, L1 trên accessory
64 và 30 (đợt BU, CA). Chưa ai đặt một khoảng tin cậy quanh các hiệu ấy. Với số đếm nhỏ như 16 so với 22 ô sai, chênh lệch có thể nằm trong dao động.

## Những gì em đã biết trước khi chạy

- Các tổng ở trên. Em **chưa** có dự đoán từng bộ gen của các đợt BU và CA (chúng chỉ lưu số đếm theo năm), nên phải khớp lại.

## Định nghĩa, chốt trước khi chạy

- Khớp lại đúng `part_ca.py` (gốc lăn, C chọn bằng CV 5 phần theo F1 ở 0,5 trên mọi năm trước năm kiểm), cho L1 trên 30 họ gene và L1 trên ma trận accessory,
  lưu dự đoán từng ô. Trước khi dùng phải khớp đúng tổng của BU và CA: bảng tra 9 và 7, L1 họ gene 16 và 6, L1 accessory 64 và 30.
- **Tổng lỗi** = bỏ sót cộng báo nhầm ở 0,5, gộp bảy thuốc, sáu năm. Bootstrap theo bộ gen (rút lại bộ gen có hoàn lại, giữ mọi ô của bộ gen ấy), 2.000 lần,
  hạt 20261223; khoảng 95 phần trăm theo phân vị của hiệu tổng lỗi.

## Dự đoán, viết trước khi chạy

**CU1.** Khoảng 95 phần trăm của (tổng lỗi L1 họ gene trừ tổng lỗi bảng tra) **chứa 0**. Tin chừng 65 phần trăm.

**CU2.** Khoảng 95 phần trăm của (tổng lỗi L1 accessory trừ tổng lỗi bảng tra) **không chứa 0**. Tin chừng 95 phần trăm.

## Luật đọc kết quả, chốt trước

- CU1 đạt: sổ cái phải nói "bảng tra ngang mô hình họ gene trong dao động, hơn hẳn mô hình accessory", không nói bảng tra thắng mọi mô hình học khi triển khai.
- CU1 trượt: lợi thế của bảng tra trước cả mô hình tốt nhất là thật, ở cỡ mẫu này.

## Không được nói

- Bootstrap theo bộ gen không tính dao động của chính việc chọn C và khớp mô hình; khoảng là cho tập bộ gen này, với các mô hình đã khớp.
