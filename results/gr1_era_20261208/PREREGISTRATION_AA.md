# Chốt trước đợt AA, viết sau Y, trước khi đo AA

## Vì sao

Y cho thấy 75 phần trăm mức phạt thời kỳ là chỗ cắt, nhưng đo bằng **ngưỡng thần**, tức ngưỡng chọn
trên chính tập kiểm có nhãn. Đó là chặn trên, không dùng được thật. Câu hỏi thực dụng: có cách nào
**không nhìn nhãn tập kiểm** mà lấy lại phần lớn chỗ đó không.

Có một cách cổ điển: **hiệu chỉnh tiên nghiệm bằng EM** (Saerens, Latinne, Decaestecker, 2002). Nó
chỉ dùng điểm của mô hình trên tập kiểm **không nhãn** để ước lượng tỉ lệ kháng của tập kiểm, rồi
chỉnh posterior theo tỉ lệ ước lượng đó. Lặp:

    p_i(t) = (pi_t/pi_0 * p_i(0)) / (pi_t/pi_0 * p_i(0) + (1-pi_t)/(1-pi_0) * (1-p_i(0)))
    pi_(t+1) = trung bình p_i(t)

với `pi_0` là tỉ lệ kháng của **tập huấn luyện**. Không có nhãn nào của tập kiểm đi vào đây.

## Đã biết trước khi viết

- Khoảng cách ở ngưỡng 0,5 là +0,1162 ở thời kỳ cũ, ở ngưỡng thần là +0,0291.
- Mô hình gọi kháng 0,1024 trên thời kỳ cũ, tỉ lệ thật 0,1312; trên thời kỳ mới 0,1029 so với 0,1023.
- CHƯA chạy EM lần nào trên dữ liệu này.

## Dự đoán

- **AA1.** EM lấy lại được **ít nhất một nửa** phần mà ngưỡng thần lấy được: khoảng cách ở thời kỳ
  cũ tụt xuống **dưới 0,0727** (tức dưới nửa đường từ 0,1162 về 0,0291).
- **AA2.** Tỉ lệ EM ước lượng gần tỉ lệ thật của tập kiểm hơn là tỉ lệ của tập huấn luyện, ở **cả
  hai** chiều, trung bình 7 thuốc.
- **AA3.** Ở chiều ngược (kiểm trên thời kỳ mới, nơi mô hình vốn đã đúng nền), EM làm khoảng cách
  **xấu đi dưới 0,02**. Tức dùng nó không gây hại ở chỗ không cần.

## Không được nói

- EM giả định phân phối của đặc trưng **trong từng lớp** không đổi, chỉ tỉ lệ lớp đổi. Giả định đó
  chắc chắn không đúng hoàn toàn ở đây. Nếu AA1 đạt thì đó là bằng chứng giả định ấy đủ tốt, không
  phải bằng chứng nó đúng.
- Không được trình bày EM như "cách chữa mức phạt thời kỳ". Nó chữa phần ngưỡng; phần 0,029 còn lại
  thì nó không chạm tới, theo định nghĩa.
