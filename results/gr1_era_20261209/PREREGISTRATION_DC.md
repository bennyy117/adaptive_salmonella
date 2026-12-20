# Chốt trước, đợt DC: phép chia đã công bố chỉ là một lần rút, biên độ của nó rộng bao nhiêu (09/12/2026, đêm thứ hai mươi hai)

## Chuyện gì đang treo

Mọi con số GCN của dự án đứng trên **một** phép chia 816 trên 117 trên 234 lưu trong `splits.json`. Điều treo số 10 đã ghi rằng con số chia ngẫu nhiên phải
báo kèm biên độ hạt, và đợt AY đo biên độ ấy bằng 0,034 qua năm hạt cho mô hình tuyến tính. Với GCN thì chưa ai đo, vì mỗi lần chạy mất chừng nửa giờ một
thuốc. Bản chỉ có nút họ gene của đợt CX chạy trong một phút, nên đêm nay đo được.

## Những gì em đã biết trước khi chạy

- Biên độ **hạt** của CL qua hai hạt: 0,007. Biên độ hạt của bản định danh: 0,022.
- Em chưa rút phép chia mới lần nào, nên chưa biết biên độ **chia**.

## Định nghĩa, chốt trước khi chạy

- Với từng thuốc, lấy hợp ba phần của phép chia đã công bố (1.167 bộ gen có nhãn của thuốc ấy), rồi rút lại 816 trên 117 trên 234 **phân tầng theo nhãn**
  bằng `train_test_split` hai lần với hạt ghi rõ (2026090, 2026091, 2026092, 2026093, 2026094: năm phép chia).
- Huấn luyện bản chỉ có nút họ gene (đợt CX) trên từng phép chia, hạt mô hình giữ 42 cho mọi phép chia, để tách biên độ chia khỏi biên độ hạt.
- Số báo: trung bình năm thuốc của diện tích ROC tập kiểm, từng phép chia; và biên độ lớn nhất trừ nhỏ nhất.

## Dự đoán, viết trước khi chạy

**DC1.** Biên độ của trung bình năm thuốc qua năm phép chia **ít nhất 0,01**. Tin chừng 70 phần trăm.

**DC2.** Biên độ ấy **rộng hơn** biên độ ba hạt của đợt CX. Tin chừng 65 phần trăm.

**DC3.** Phép chia đã công bố **không** phải phép chia cho con số cao nhất trong sáu phép chia (năm mới cộng bản đã công bố). Tin chừng 70 phần trăm.

**DC4.** Có ít nhất một ô thuốc lệch **ít nhất 0,05** giữa phép chia cao nhất và thấp nhất. Tin chừng 65 phần trăm.

## Luật đọc kết quả, chốt trước

- DC1 và DC2 đạt: mọi con số GCN trong báo cáo phải làm tròn hai chữ số thập phân hoặc kèm biên độ chia, và biên độ chia là con số phải báo, không phải
  biên độ hạt.
- DC3 trượt: phải nói thẳng rằng phép chia đã công bố là phép chia thuận lợi nhất trong sáu phép chia đã thử, và con số của nó là chặn trên.

## Không được nói

- Năm phép chia không phải phân phối; và đây là biên độ của bản chỉ có nút họ gene, không chứng minh gì cho bản đầy đủ nếu đợt CX cho thấy hai bản khác nhau.
