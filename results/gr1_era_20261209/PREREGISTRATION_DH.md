# Chốt trước, đợt DH: có phải mô hình hỏng ở các tổ hợp họ gene nó chưa từng thấy (09/12/2026, đêm thứ hai mươi hai)

## Chuyện gì đang treo

Đợt DE tìm ra tương quan âm giữa số họ gene mang và điểm, và quy cho phép gộp trung bình. Đợt DG đổi sang gộp tổng: tương quan ở AMP gần như biến mất
(âm 0,673 thành âm 0,051) nhưng diện tích ROC ngoài cohort của AMP **tụt** từ 0,956 xuống 0,839 và bỏ sót đi từ 60 lên 115. Vậy pha loãng là một cơ chế
thật nhưng không phải cơ chế duy nhất, đúng như luật đọc của DG đã chốt. Giả thuyết còn lại: mô hình hỏng ở những **tổ hợp** họ gene chưa từng xuất hiện
trong 816 bộ gen huấn luyện.

## Những gì em đã biết trước khi chạy

- Các con số DE và DG ở trên. Số họ trung bình mỗi bộ gen: nội bộ 0,86 và ngoài cohort 1,77; trong nhóm mang ít nhất một họ thì nội bộ 3,98 và ngoài 2,91.
- Em **chưa** đếm có bao nhiêu tổ hợp họ gene khác nhau trong tập huấn luyện, cũng chưa xem tổ hợp của bộ gen nào bị bỏ sót.

## Định nghĩa, chốt trước khi chạy

- "Tổ hợp" của một bộ gen là **tập đúng** các họ trong 30 họ nó mang, so sánh theo tập (không theo số lượng).
- Với từng thuốc: tập huấn luyện là 816 bộ gen của phép chia đã công bố; "tổ hợp đã thấy" là tổ hợp xuất hiện ở ít nhất một bộ gen huấn luyện.
- Ngân sách, tập mô hình gọi và tập bỏ sót lấy đúng như đợt DE (mô hình gộp trung bình, đợt CX hạt 42, danh mục `cat_sua`).
- Tỉ lệ bỏ sót tính trên **bộ gen kháng** ngoài cohort, chia hai nhóm: tổ hợp đã thấy và tổ hợp chưa thấy.

## Dự đoán, viết trước khi chạy

**DH1.** **Ít nhất một nửa** các ca bỏ sót ngoài cohort có tổ hợp **chưa từng** xuất hiện trong tập huấn luyện của thuốc ấy. Tin chừng 60 phần trăm.

**DH2.** Trong nhóm tổ hợp **đã thấy**, tỉ lệ bỏ sót của mô hình **dưới 0,10**. Tin chừng 65 phần trăm.

**DH3.** Tỉ lệ bỏ sót của nhóm tổ hợp **chưa thấy** cao **gấp ít nhất ba lần** nhóm đã thấy. Tin chừng 60 phần trăm.

**DH4.** Số tổ hợp khác nhau trong tập huấn luyện **dưới 60** (trên 2 lũy thừa 30 tổ hợp có thể). Tin chừng 70 phần trăm.

## Luật đọc kết quả, chốt trước

- DH1 và DH3 đạt: nói được rằng mô hình hỏng đúng ở tổ hợp lạ, và đó là lý do nó không thay được bảng tra ở cohort khác; bảng tra đọc từng gene nên không
  có khái niệm tổ hợp lạ.
- DH2 đạt mà DH1 trượt: tổ hợp lạ không phải lời giải thích chính, và phải báo rằng cơ chế còn lại chưa tìm ra.
- DH4 đạt: con số ấy phải vào báo cáo như một giới hạn của dữ liệu huấn luyện, không phải của kiến trúc.

## Không được nói

- Tổ hợp lạ và số họ nhiều là hai chuyện dính nhau; đợt này không tách được chúng, nên không được nói "nguyên nhân là tổ hợp lạ, không phải số họ".
