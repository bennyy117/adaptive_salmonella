# Chốt trước, đợt EW (18/12/2026): danh mục riêng theo serovar có sửa được ô báo nhầm không

## Câu hỏi

Nếu ô báo nhầm tập trung vào vài cặp (thuốc, họ gene) và vài serovar, thì một danh mục **riêng cho từng serovar** có thể bỏ đúng những cặp ấy ở đúng
những serovar ấy mà giữ chúng ở nơi khác. Đó là cách sửa rẻ nhất có thể nghĩ ra, và nó không cần dữ liệu mới. Đợt này đo xem nó sửa được bao nhiêu, và
mất bao nhiêu.

## Định nghĩa, chốt trước khi chạy

- **Danh mục chung**: như đêm thứ ba mươi, soát trên cohort nội bộ.
- **Danh mục riêng theo serovar, học theo thời gian**: với mỗi năm được chấm và mỗi serovar, soát lại trên **kho của chính serovar ấy** (bộ gen ngoài
  cùng serovar, năm nhỏ hơn năm đang chấm) theo đúng thủ tục `K.revise(K.audit(...))`. Serovar có kho dưới **50 bộ gen** thì dùng danh mục chung, và số
  ô ấy được đếm riêng.
- **Ô sai**: như các đợt trước, không kể cờ hậu kiểm.

## Luật đọc, chốt trước khi chạy

- Phép so chính là **tổng ô sai** trên cùng tập ô, tách thành bỏ sót và báo nhầm.
- "Sửa được" nghĩa là tổng ô sai giảm; "mất" nghĩa là ô bỏ sót tăng.
- Danh mục riêng theo serovar chỉ dùng dữ liệu quá khứ của chính serovar ấy, nên đây vẫn là phép đo chuyển tiếp.

## Luật rỗng

Phép so cần từ 20 ô sai trở lên dưới danh mục chung (hiện có 100). Phát biểu riêng cho một serovar cần từ 5 ô sai trở lên.

## Dự đoán

1. **EW1 (tin 68)**: Danh mục riêng theo serovar làm **tổng ô sai giảm** so với danh mục chung.
2. **EW2 (tin 72)**: Nó làm **số ô báo nhầm giảm ít nhất một phần tư**.
3. **EW3 (tin 60)**: Nó làm **số ô bỏ sót tăng**, tức có đánh đổi.
4. **EW4 (tin 52)**: Sau khi dùng danh mục riêng, phép hậu kiểm sinh đôi lấy lại được **tỉ lệ cao hơn** trong số ô sai còn lại, vì phần còn lại nghiêng
   về ô bỏ sót.

## Không được nói gì

- Không được nói danh mục riêng theo serovar là khuyến nghị mới nếu nó chỉ thắng sít sao; phải nói cả hai con số và cả chi phí vận hành.
- Không được quên rằng serovar kho nhỏ phải rơi về danh mục chung, và số ô ấy phải được báo riêng.
