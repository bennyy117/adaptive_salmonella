# Chốt trước, đợt FB (19/12/2026): sau khi thu hẹp thì cả quy trình còn lại gì

## Câu hỏi

Nếu thu hẹp danh mục chuyển được, thì bản giao đổi: luật khác, và phần việc của phép hậu kiểm cũng khác, vì thành phần lỗi đổi. Đợt này chạy lại cả quy
trình để lấy con số cuối.

## Định nghĩa, chốt trước khi chạy

- **Danh mục dùng ở đây**: `hẹp_nội` của đợt FA, chấm trên tập ô ngoài. Chọn chiều này vì nó là chiều duy nhất không rò rỉ: danh mục học ở cohort nội bộ,
  chấm ở cohort ngoài.
- **Cờ hậu kiểm**: đúng như đêm thứ ba mươi, cùng serovar, cùng tập allele, kho là các năm trước, chỉ chạy trên bộ gen mang ít nhất một allele. Cờ này
  **không** đọc danh mục, nên tập ô bị đánh dấu không đổi khi danh mục đổi.
- **Nền so sánh** (đêm thứ ba mươi, danh mục nền): 100 ô sai trước, 265 lần đo lại, 21 ô sai bắt được, 79 ô sai còn lại, giá 12,6.
- **Giá**: số ô bị đánh dấu chia cho số ô sai bắt được.

## Luật đọc, chốt trước khi chạy

- Ô sai còn lại vẫn giả định đo lại cho ra nhãn đúng, nên là chặn dưới, đúng như các đêm trước.
- Vì cờ không đọc danh mục, ngân sách giữ nguyên 265; mọi thay đổi của giá đến từ **số ô sai bắt được**, không từ ngân sách.

## Luật rỗng

Cần từ 20 ô sai trở lên dưới danh mục hẹp. Nếu thu hẹp làm ô sai xuống dưới 20 thì phát biểu về giá ghi "không phải phép thử".

## Dự đoán

1. **FB1 (tin 65)**: Sau khi thu hẹp và chạy phép hậu kiểm, số ô sai còn lại ở cohort ngoài **dưới 79**.
2. **FB2 (tin 55)**: Tỉ lệ ô sai mà phép hậu kiểm lấy lại được **tăng trên 0,2100**, vì phần còn lại nghiêng về ô bỏ sót.
3. **FB3 (tin 62)**: **Giá tăng trên 12,6**. Lý do: ngân sách của cờ không đổi vì cờ không đọc danh mục, trong khi thu hẹp xóa bớt đúng loại lỗi mà cờ
   thỉnh thoảng bắt được, nên số ô sai bắt được giảm.
4. **FB4 (tin 50)**: Số ô sai còn lại ở cohort ngoài vẫn **hơn gấp đôi** con số 9 của cohort nội bộ.

## Không được nói gì

- Không được so số ô sai của hai cohort mà không nhắc rằng danh mục và tập ô khác nhau.
- Không được nói quy trình "tốt lên" nếu chỉ tổng ô sai giảm mà giá xấu đi; phải nói cả hai.
- Không được quên rằng `hẹp_nội` học trên một cohort một serovar.
