# Chốt trước, đợt DL: bỏ ngẫu nhiên họ gene khi huấn luyện có bắt mô hình học gene không (10/12/2026, đêm thứ hai mươi ba)

## Chuyện gì đang treo

Nếu mô hình hỏng vì dựa vào thói đi kèm (đợt DK đang đo), thì phép chữa chuẩn là **bỏ ngẫu nhiên họ gene khi huấn luyện**, để không tổ hợp nào đáng tin.
Đây là phép chữa thứ hai em thử trong dự án; phép thứ nhất (gộp tổng, đợt DG) làm tệ hơn vì chẩn đoán sai, nên lần này em đặt độ tin thấp hơn.

## Những gì em đã biết trước khi chạy

- Đợt DI, bỏ một serovar ra ngoài trên cohort ngoài: AMP bỏ sót kỳ vọng 12,0 so với 11 của luật; CHL 26,0 so với 2, trong đó 19 ô là Infantis, diện tích
  ROC Infantis 0,579.
- Đợt DG cho thấy một phép chữa nhắm sai chỗ làm tệ hơn.

## Định nghĩa, chốt trước khi chạy

- Thêm tham số `--drop p` vào `train_external_loso.py`: **khi huấn luyện**, mỗi họ gene mà bộ gen mang bị bỏ độc lập với xác suất `p`, rút lại mỗi epoch.
  Lúc đánh giá thì không bỏ gì. `p` bằng **0,3**, chốt trước, không dò.
- **Không dùng danh mục** để chọn họ nào bị bỏ: bỏ đều mọi họ, nên đây là phép tăng cường dữ liệu thật, không phải phép dùng đáp án.
- Chạy đúng mười sáu ô của đợt DI (AMP và CHL, tám serovar), hạt 42, 100 epoch; so thẳng với đợt DI.

## Dự đoán, viết trước khi chạy

**DL1.** CHL, bỏ sót kỳ vọng gộp **dưới 26,0** của đợt DI. Tin chừng 65 phần trăm.

**DL2.** CHL ở Infantis, diện tích ROC **cao hơn 0,579**. Tin chừng 70 phần trăm.

**DL3.** AMP, bỏ sót kỳ vọng gộp nằm **trong vòng 5 ô** của 12,0. Tin chừng 55 phần trăm.

**DL4.** Bản có bỏ ngẫu nhiên **vẫn** bỏ sót nhiều hơn 13 của luật, gộp hai thuốc. Tin chừng 70 phần trăm.

## Luật đọc kết quả, chốt trước

- DL1 và DL2 đạt: báo cáo nói được rằng bỏ ngẫu nhiên họ gene khi huấn luyện là phép chữa có hiệu lực đo được cho chuyện học băng gene.
- DL4 trượt: lần đầu một mô hình hơn luật ở chỗ cắt; phải kiểm lại rất kỹ, kể cả chuyện rò nhãn, trước khi viết câu ấy.
- DL3 trượt theo chiều xấu: phép chữa đổi chỗ hỏng chứ không chữa, đúng như đợt DG; phải nói thế.

## Không được nói

- Bỏ ngẫu nhiên cũng bỏ cả gene cơ chế, nên nó thêm nhiễu nhãn; nếu kết quả khá lên thì không được quy hết cho chuyện "học gene thay vì băng".
- Một giá trị `p` không phải một phép dò; không được nói 0,3 là tốt nhất.
