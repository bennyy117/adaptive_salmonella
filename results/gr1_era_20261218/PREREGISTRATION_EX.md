# Chốt trước, đợt EX (18/12/2026): một cờ dành riêng cho ô báo nhầm

## Câu hỏi

Phép hậu kiểm sinh đôi tìm **mâu thuẫn trong nhãn**, nên nó mù với ô báo nhầm khi cả nhóm cùng được gọi không kháng. Một cờ dành riêng cho loại lỗi ấy
phải tìm thứ khác: **họ gene mà trong kho của chính serovar ấy thường đi cùng nhãn không kháng**. Đợt này dựng cờ ấy và so với cờ sinh đôi ở cùng ngân
sách.

## Định nghĩa, chốt trước khi chạy

- **Cờ gene yếu**: với mỗi năm được chấm, mỗi thuốc, mỗi serovar và mỗi họ gene trong danh mục, tính trên **kho** (cùng serovar, năm nhỏ hơn) tỉ lệ bộ
  gen mang họ ấy mà nhãn là kháng. Gọi tỉ lệ ấy là `p`. Một ô được đánh dấu khi luật gọi nó kháng và **mọi** họ gene của thuốc ấy mà bộ gen mang đều có
  `p` **dưới 0,5**, tính trên kho có **ít nhất 10** bộ gen mang họ ấy. Họ có kho dưới 10 bộ gen không được tính là bằng chứng và được bỏ qua; nếu mọi họ
  của ô đều bị bỏ qua thì ô không được đánh dấu.
- **Cờ sinh đôi**: như đêm thứ ba mươi.
- **Ngân sách**: số ô bị đánh dấu.

## Luật đọc, chốt trước khi chạy

- Hai cờ chạy trên đúng cùng tập ô và cùng danh mục chung.
- Phép so chính: số ô sai bắt được, và giá, cho từng loại lỗi riêng (bỏ sót và báo nhầm).
- Cờ gene yếu chỉ có thể đánh dấu ô mà luật gọi kháng, nên nó chỉ có cơ hội bắt ô báo nhầm. Điều ấy phải nói rõ khi so.

## Luật rỗng

Phép so cần từ 20 ô báo nhầm trở lên (hiện có 71). Dưới ngưỡng thì ghi "không phải phép thử".

## Dự đoán

1. **EX1 (tin 65)**: Cờ gene yếu bắt được **ít nhất 20** trong 71 ô báo nhầm.
2. **EX2 (tin 70)**: Nó bắt được **nhiều ô báo nhầm hơn** cờ sinh đôi (vốn bắt 4).
3. **EX3 (tin 55)**: Giá của nó, tính riêng trên ô báo nhầm, **tốt hơn** giá 12,6 của cờ sinh đôi tính trên mọi ô sai.
4. **EX4 (tin 50)**: Hợp hai cờ bắt được **ít nhất 40 phần trăm** tổng số ô sai, so với 21 phần trăm của riêng cờ sinh đôi.

## Không được nói gì

- Không được nói cờ gene yếu là một phép kiểm độc lập với danh mục; nó đọc chính những họ gene mà danh mục liệt kê.
- Không được gộp nó vào khuyến nghị nếu ngân sách của nó lớn hơn hẳn cờ sinh đôi mà không nói rõ.
- Không được dùng nhãn của năm đang chấm để tính `p`.
