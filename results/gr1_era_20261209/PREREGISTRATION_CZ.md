# Chốt trước, đợt CZ: cần bao nhiêu bộ gen có nhãn để mô hình bằng được bảng tra (09/12/2026, đêm thứ hai mươi hai)

## Chuyện gì đang treo

Bảng tra cần 0 nhãn. Mô hình họ gene cần 816 bộ gen có nhãn để đạt 0,969. Con số đáng đưa vào báo cáo là: bao nhiêu nhãn thì mô hình bắt kịp, vì đó là giá
thật của việc chọn mô hình thay vì luật.

## Những gì em đã biết trước khi chạy

- CL hạt 42 với đủ 816: 0,969. L1 trên 30 cột: 0,965.
- Em chưa chạy bản nào với tập huấn luyện nhỏ hơn.

## Định nghĩa, chốt trước khi chạy

- Dùng `train_families.py` (đợt CX). Chỉ cắt nhỏ **tập huấn luyện**; validation 117 và tập kiểm 234 giữ nguyên.
- Cỡ 50, 100, 200, 400 và đủ 816. Cách lấy mẫu: `np.random.default_rng(hat).choice(train, n, replace=False)`, **không** phân tầng theo nhãn.
- Hạt 42, 7, 2026. Số báo là trung bình năm thuốc, rồi trung bình ba hạt.
- Mọi thứ khác giữ nguyên: 200 epoch, checkpoint ở BCE validation thấp nhất.

## Dự đoán, viết trước khi chạy

**CZ1.** Ở 100 bộ gen, trung bình ba hạt **ít nhất 0,90**. Tin chừng 50 phần trăm.

**CZ2.** Ở 50 bộ gen, trung bình ba hạt **dưới 0,90**. Tin chừng 60 phần trăm.

**CZ3.** Ở 400 bộ gen, trung bình ba hạt nằm **trong vòng 0,01** của bản đủ 816. Tin chừng 55 phần trăm.

**CZ4.** Đường cong năm điểm **không giảm** theo cỡ (tính trên trung bình ba hạt). Tin chừng 40 phần trăm.

**CZ5.** Cỡ nhỏ nhất mà trung bình ba hạt nằm trong vòng 0,01 của bản đủ là **nhiều nhất 200**. Tin chừng 50 phần trăm.

## Luật đọc kết quả, chốt trước

- CZ5 đạt: báo cáo được nói "chừng hai trăm bộ gen có nhãn là đủ", kèm biên độ ba hạt.
- CZ4 trượt: không được vẽ đường cong như một đường trơn; phải báo từng điểm với biên độ.
- Nếu ngay ở 50 bộ gen đã bằng bản đủ: nói rằng bài toán này gần như không cần học, và đó là lý lẽ mạnh nhất cho luật.

## Không được nói

- Ba hạt không phải phân phối. Và đây là cỡ tập huấn luyện, không phải cỡ cohort cần để triển khai.
