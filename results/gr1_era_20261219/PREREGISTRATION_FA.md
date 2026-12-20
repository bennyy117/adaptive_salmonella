# Chốt trước, đợt FA (19/12/2026): thu hẹp học ở cohort này có dùng được ở cohort kia không

## Câu hỏi

Đợt EY và EZ chọn cặp để bỏ trên chính dữ liệu đang chấm, nên con số của chúng là chặn trên. Câu hỏi thật là: **học cách thu hẹp ở một cohort rồi đem
sang cohort kia thì còn lại bao nhiêu**. Đây là phép thử duy nhất trong đêm nay có quyền đi vào khuyến nghị.

## Định nghĩa, chốt trước khi chạy

- **Thu hẹp học ở cohort nội bộ**: chạy đúng thuật toán tham lam của đợt EZ nhưng trên **cohort nội bộ** (1.167 bộ gen, nhãn dự án, chính sách vứt ô
  trung gian), xuất phát từ danh mục nền nội bộ. Danh mục thu được gọi là `hẹp_nội`.
- **Thu hẹp học ở cohort ngoài**: danh mục tham lam của đợt EZ, gọi là `hẹp_ngoài`.
- **Phép chuyển**: chấm `hẹp_nội` trên tập ô ngoài của đợt EQ, và chấm `hẹp_ngoài` trên tập ô nội bộ (8.078 ô có nhãn, 49 ô sai dưới danh mục nền ngoài
  đã dùng ở các đêm trước).
- **Lãi chuyển**: số ô sai dưới danh mục nền trừ số ô sai dưới danh mục chuyển sang, trên chính cohort đang chấm.

## Luật đọc, chốt trước khi chạy

- Mỗi chiều chuyển dùng danh mục nền của chính cohort đang chấm làm mốc so sánh, để không trộn hai thứ thay đổi cùng lúc.
- "Chuyển được" nghĩa là lãi chuyển **dương** ở chiều ấy.
- Lãi chuyển phải được so với lãi trong mẫu của chính cohort ấy, và chênh lệch phải được báo cáo.

## Luật rỗng

Mỗi chiều cần từ 20 ô sai trở lên dưới danh mục nền. Cohort ngoài có 100, cohort nội bộ có 49, cả hai đều đủ.

## Dự đoán

1. **FA1 (tin 55)**: `hẹp_nội` làm **giảm** ô sai ở cohort ngoài.
2. **FA2 (tin 45)**: `hẹp_ngoài` làm **giảm** ô sai ở cohort nội bộ.
3. **FA3 (tin 70)**: Lãi chuyển **nhỏ hơn** lãi trong mẫu ở cả hai chiều.
4. **FA4 (tin 58)**: Có **ít nhất một** cặp mà cả hai phép thu hẹp độc lập cùng bỏ.

## Không được nói gì

- Không được khuyến nghị thu hẹp nếu lãi chuyển âm ở một chiều mà không nói rõ chiều ấy.
- Không được gộp hai cohort vào một bảng mà không ghi danh mục nền của từng bên.
- Không được quên rằng cohort nội bộ chỉ có một serovar, nên `hẹp_nội` học từ một quần thể hẹp hơn nhiều.
