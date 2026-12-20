# Chốt trước, đợt DG: đổi phép gộp từ trung bình sang tổng có chữa được chỗ cắt không (09/12/2026, đêm thứ hai mươi hai)

## Chuyện gì đang treo

Đợt DE vừa tìm ra cơ chế: ngoài cohort, điểm của mô hình **tụt khi bộ gen mang thêm họ gene kháng**, tương quan Spearman âm 0,59 tới âm 0,95 ở cả năm
thuốc, p gần 0. Đó đúng chiều ngược với sinh học. Lý do nằm ở kiến trúc: phép gộp **trung bình** chia cho số nút, nên một bộ gen mang mười họ thì mỗi họ bị
chia mười. Nội bộ gần như không thấy vì 78 phần trăm bộ gen không mang họ nào và nhóm mang thì trung bình 3,98 họ; ngoài cohort thì 60,7 phần trăm mang ít
nhất một họ và đuôi lên tới 12 họ. Phép sửa hiển nhiên là gộp bằng **tổng**. Đáng thử vì nó biến một lời chẩn đoán thành một phép sửa cho báo cáo GR1.

## Những gì em đã biết trước khi chạy

- CX (gộp trung bình, chỉ nút họ gene): nội bộ 0,9609; ngoài cohort 0,9834; ở ngân sách của luật ngoài cohort bỏ sót kỳ vọng 87,96 so với 24 của luật
  (85,00 so với 24 với danh mục ngoài mẫu, đính chính DA2).
- Cơ chế pha loãng ở trên. Vì thế **DG1 là dự đoán đã có thông tin**, không mù; em ghi rõ như thế.

## Định nghĩa, chốt trước khi chạy

- Thêm tham số `--pool sum` vào `train_families.py`; mặc định giữ `mean` nên mọi kết quả cũ không đổi. Khác đúng một chỗ: gộp bằng tổng thay vì trung bình.
  Bộ gen không mang họ nào vẫn gộp ra vector không.
- Hạt 42, 7, 2026. Đúng phép chia đã công bố, 200 epoch, mọi thứ khác như đợt CX.
- Đo: diện tích ROC tập kiểm nội bộ; diện tích ROC ngoài cohort; bỏ sót kỳ vọng ngoài cohort ở ngân sách của luật; tương quan Spearman giữa số họ mang và
  điểm, chỉ trên bộ gen kháng, như đợt DE.

## Dự đoán, viết trước khi chạy

**DG1.** Tương quan Spearman thành **dương ở ít nhất 4 trên 5** thuốc. Tin chừng 70 phần trăm. *(đã có thông tin: cơ chế đã biết)*

**DG2.** Bỏ sót kỳ vọng ngoài cohort ở ngân sách của luật **dưới 40** (từ 88). Tin chừng 60 phần trăm.

**DG3.** Diện tích ROC tập kiểm nội bộ nằm **trong vòng 0,02** của 0,9609. Tin chừng 55 phần trăm.

**DG4.** Diện tích ROC ngoài cohort **cao hơn** 0,9834. Tin chừng 45 phần trăm.

**DG5.** Bản gộp tổng **vẫn bỏ sót nhiều hơn** 24 của luật, ngoài cohort. Tin chừng 65 phần trăm.

## Luật đọc kết quả, chốt trước

- DG1 và DG2 đạt: báo cáo GR1 phải ghi rằng phép gộp trung bình là một lỗi kiến trúc đo được ở cohort nhiều gene, và phép sửa là gộp tổng; đây là phép sửa
  thứ hai sau chuẩn hóa readout.
- DG2 trượt: pha loãng là cơ chế thật nhưng không phải cơ chế duy nhất, và phải tìm tiếp.
- DG5 trượt: lần đầu tiên trong hai mươi hai đêm một mô hình hơn luật ở chỗ cắt; phải kiểm lại rất kỹ trước khi nói câu ấy.

## Không được nói

- Gộp tổng làm điểm phụ thuộc số nút, nên không được so điểm giữa hai bộ gen có số họ khác nhau như một xác suất; chỉ dùng để xếp hạng.
