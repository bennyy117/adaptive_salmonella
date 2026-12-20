# Chốt trước, đợt DE: vì sao diện tích ROC qua được serovar khác mà chỗ cắt thì không (09/12/2026, đêm thứ hai mươi hai)

## Chuyện gì đang treo

Đợt DA vừa cho hai con số ngược nhau: ngoài cohort mô hình đạt diện tích ROC trung bình 0,9834, **cao hơn** nội bộ, nhưng ở đúng ngân sách gọi kháng của
luật nó bỏ sót 88 so với 24 của luật, và chỗ lệch dồn ở AMP (60 so với 11). Xếp hạng qua được, chỗ cắt thì không. Câu hỏi: mô hình bỏ sót vì bộ gen ấy mang
họ gene nào.

## Những gì em đã biết trước khi chạy

- Con số DA ở trên, và bảng dò một họ của đợt DD: ở mỗi thuốc chỉ một tới ba họ có xác suất dò gần 1, mọi họ khác gần 0.
- Em **chưa** xem bộ gen ngoài nào bị bỏ sót, cũng chưa xem chúng mang họ nào.

## Định nghĩa, chốt trước khi chạy

- Với từng thuốc, trên bộ gen ngoài có nhãn: tập mô hình gọi là k điểm cao nhất, đồng điểm phá bằng khóa tăng dần, k là ngân sách của luật (đúng như DA).
- Bộ gen kháng không nằm trong tập ấy là "bị bỏ sót". Với từng bộ gen bỏ sót, liệt kê các họ nó mang, và lấy **xác suất dò lớn nhất** trong các họ ấy
  (bảng dò của đợt DD, cùng thuốc, cùng mô hình hạt 42) làm "lý do tốt nhất mô hình có".
- So số bộ gen huấn luyện nội bộ mang họ ấy, giữa nhóm họ giải thích các ca bỏ sót và nhóm họ mô hình cho điểm cao.

## Dự đoán, viết trước khi chạy

**DE1.** Trung vị của xác suất dò lớn nhất trong các ca bỏ sót **dưới 0,50**. Tin chừng 65 phần trăm.

**DE2.** **Ít nhất một nửa** các ca bỏ sót mang ít nhất một họ nằm trong danh mục của thuốc ấy, tức luật bắt được chúng. Tin chừng 70 phần trăm.

**DE3.** Họ gene hay gặp nhất trong các ca bỏ sót có xác suất dò **dưới 0,50** ở mô hình của thuốc ấy. Tin chừng 60 phần trăm.

**DE4.** Các họ giải thích ca bỏ sót có **trung vị số bộ gen huấn luyện thấp hơn** các họ mô hình cho điểm cao. Tin chừng 60 phần trăm.

## Luật đọc kết quả, chốt trước

- DE1 và DE3 đạt: nói được rằng mô hình hỏng đúng ở những họ gene nó gặp ít khi huấn luyện, và đó là lý do xếp hạng qua được mà chỗ cắt thì không.
- DE2 đạt: nói rằng các ca ấy không phải "kháng không giải thích được"; luật đọc gene bắt được, mô hình thì không.
- DE1 trượt: phải tìm lý do khác, và không được nói "mô hình mù với họ gene lạ".

## Không được nói

- Phép dò một họ là bộ gen tổng hợp; dùng nó làm "lý do" là một phép quy, không phải phép đo nhân quả.
