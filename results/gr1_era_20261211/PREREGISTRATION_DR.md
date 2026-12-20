# Chốt trước, đợt DR: GCN với nút allele có hơn GCN với nút họ gene không (11/12/2026, đêm thứ hai mươi tư)

## Chuyện gì đang treo

Đợt CL và CX dựng GCN của GR1 với 30 nút họ gene và đạt 0,969 rồi 0,961, đúng bằng bảng tra ở ngân sách gọi kháng. Nếu mức allele mang thêm thông tin thì
cùng kiến trúc ấy với nút allele phải hơn. Đây cũng là cách đọc thứ hai cho điều treo số 26, đi bằng mô hình thay vì bằng hồi quy.

## Những gì em đã biết trước khi chạy

- CX (chỉ nút họ gene, 30 họ): trung bình năm thuốc 0,9609, trong dòng k150 0,8964, bỏ sót kỳ vọng 5 trên 103 ở ngân sách của luật, biên độ ba hạt 0,0005.
- CL (có thêm 810 nút protein): 0,9691; chỗ hơn ấy đổi dấu theo phép chia (đợt DF).
- Đợt O đã đo **hồi quy** trên ma trận allele và thấy gộp mọi ô nó không hơn luật; chưa ai chạy **GCN** với nút allele.

## Định nghĩa, chốt trước khi chạy

- Giữ đúng kiến trúc và quy trình của đợt CX (`train_families.py`), đổi đúng một chỗ: thay 30 nút họ gene bằng các nút **allele** của ma trận allele đã
  định nghĩa ở đợt DQ (allele có ở ít nhất 10 bộ gen, bỏ `mdsA`, `mdsB`). Mỗi bộ gen thành k nút cô lập, k là số allele nó mang.
- Đúng phép chia đã công bố, 200 epoch, batch 32, Adam 0,001, checkpoint ở BCE validation thấp nhất, hạt 42, 7 và 2026.
- Đo: trung bình diện tích ROC tập kiểm năm thuốc; trong dòng k150; bỏ sót kỳ vọng ở ngân sách của luật.

## Dự đoán, viết trước khi chạy

**DR1.** Trung bình năm thuốc **ít nhất 0,95**. Tin chừng 80 phần trăm.

**DR2.** Nó nằm **trong vòng 0,02** của 0,9609 (mức họ). Tin chừng 65 phần trăm.

**DR3.** Ở ngân sách của luật, bỏ sót kỳ vọng **nhiều nhất 7** (mức họ là 5, luật là 5). Tin chừng 60 phần trăm.

**DR4.** Biên độ ba hạt **nhiều nhất 0,02**. Tin chừng 70 phần trăm.

## Luật đọc kết quả, chốt trước

- DR2 đạt: mức allele không thêm gì cho GCN, và cùng với đợt DQ thì điều treo số 26 chốt được rằng allele **không** phải bậc đầu vào cần tìm.
- DR2 trượt theo chiều cao hơn: mức allele mang thêm thông tin, và phải đo tiếp xem nó đến từ allele nào.

## Không được nói

- Nút allele vẫn là nút cô lập, chỉ có tự vòng, nên đây không phải phép thử về đồ thị; đợt CX và DF đã đóng chuyện đồ thị.
