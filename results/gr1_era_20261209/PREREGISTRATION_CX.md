# Chốt trước, đợt CX: bỏ hết 810 nút protein thì mô hình CL còn lại gì (09/12/2026, đêm thứ hai mươi hai)

## Chuyện gì đang treo

Đợt CL thêm 30 họ gene AMRFinderPlus làm nút vào GCN của GR1 và đạt diện tích ROC trung bình 0,969, ngang bảng tra. Đợt CO cho thấy một hồi quy L1 trên
đúng 30 cột ấy đạt 0,965, nên phần thắng là thông tin chứ không phải đồ thị. Nhưng chưa ai bỏ hẳn nút protein ra. Đọc lại mã `train_identity_amr.py` cho
thấy **nút họ gene chỉ có tự vòng**, không nối vào đồ thị protein, nên nó là một túi họ gene gộp trung bình cùng 810 nút protein. Phép gộp trung bình vì
thế pha loãng tín hiệu họ gene chừng 810 trên 811, và câu hỏi thành: nếu bỏ hết nút protein, mô hình tốt hơn hay tệ hơn.

## Những gì em đã biết trước khi chạy

- CL hạt 42: trung bình năm thuốc 0,969, trong dòng k150 0,918, ở ngân sách gọi kháng của luật bỏ sót chừng 5 trên 103.
- CO: L1 trên 30 cột họ gene, cùng phép chia, 0,965.
- Đợt tháng 11 đã trả lời hai phép thử họ hàng mà em **không** chốt lại ở đây: bỏ toàn bộ cạnh gần như không đổi gì (readout 14/11), và một null đảo cạnh
  giữ nguyên bậc cho thấy đồ thị thật không hơn đồ thị đảo (graphfilter 15/11, p thực nghiệm bằng 1,0). Vì thế đêm nay em không hỏi lại chuyện topo.
- Ma trận họ gene nội bộ: 1.167 bộ gen, 30 cột, trung bình 0,86 họ mỗi bộ gen, **916 bộ gen không mang họ nào**.
- **Em đã chạy một phép thử khói ba epoch trên riêng AMP** và thấy diện tích ROC tập kiểm 0,976. Vậy CX1 là dự đoán **đã có thông tin**, không mù; em ghi
  rõ như thế và tính nó vào nhóm "có thông tin" khi hiệu chỉnh.

## Định nghĩa, chốt trước khi chạy

- Script mới `code/gr1_gcn/train_families.py`, giữ đúng kiến trúc của `train_identity_amr.py`: GCN hai lớp 128 chiều, nhúng định danh 16 chiều, gộp trung
  bình, đầu Linear(128,64) ReLU Dropout(0,3) Linear(64,1), Adam 0,001, batch 32, 200 epoch, checkpoint ở BCE validation thấp nhất, đúng phép chia đã công
  bố (816 huấn luyện, 117 validation, 234 kiểm).
- Khác CL đúng một chỗ: **bỏ hết 810 nút protein và mọi cạnh STRING**. Mỗi bộ gen thành k nút cô lập (chỉ tự vòng, trọng số 1), k là số họ trong 30 họ nó
  mang. Vector đặc trưng ba chiều của nút họ gene và cỡ bảng nhúng (810 cộng 30) giữ nguyên, nên hai bản chỉ khác chuyện có hay không có nút protein.
- Bộ gen k bằng 0 gộp ra vector không, tức mô hình cho mọi bộ gen như thế cùng một điểm. Luật này chốt trước.
- Hạt 42, 7 và 2026. Đo: trung bình diện tích ROC tập kiểm năm thuốc; diện tích ROC trong cụm k150 (cặp trong cùng cụm, đồng điểm tính nửa, gộp qua năm
  thuốc); bỏ sót kỳ vọng ở ngân sách gọi kháng của luật qua `fn_q` như đợt CQ.

## Dự đoán, viết trước khi chạy

**CX1.** Trung bình năm thuốc ở hạt 42 **ít nhất 0,95**. Tin chừng 75 phần trăm. *(đã có thông tin: phép thử khói AMP)*

**CX2.** Trung bình ấy nằm **trong vòng 0,02** của CL (0,969). Tin chừng 60 phần trăm.

**CX3.** Trong cụm k150 **ít nhất 0,85**. Tin chừng 55 phần trăm.

**CX4.** Trung bình ấy **lớn hơn hẳn** 0,969 của CL, tức bỏ nút protein làm mô hình khá lên. Tin chừng 45 phần trăm.

**CX5.** Ở ngân sách của luật, bỏ sót kỳ vọng gộp **nhiều nhất 10** trên 103 ca kháng. Tin chừng 70 phần trăm.

**CX6.** Qua ba hạt, biên độ của trung bình năm thuốc (lớn nhất trừ nhỏ nhất) **nhiều nhất 0,02**. Tin chừng 65 phần trăm.

## Luật đọc kết quả, chốt trước

- CX1 và CX2 đạt: nói được rằng trong cấu hình CL, 810 nút protein và mọi cạnh STRING **không góp gì đo được**, và con số 0,969 là một túi 30 đặc trưng
  nhị phân bọc trong một GCN.
- CX4 đạt: thêm một câu rằng phép gộp trung bình trên 811 nút pha loãng chính tín hiệu duy nhất có ích.
- CX2 trượt theo chiều thấp hơn: nút protein có góp, và phải đo lại xem góp ở bộ gen nào (916 bộ gen không mang họ nào là nhóm duy nhất nó có thể góp).
- CX6 trượt: mọi con số của đợt này phải báo kèm biên độ ba hạt.

## Không được nói

- Đợt này không nói đồ thị STRING vô dụng nói chung, chỉ nói trong kiến trúc này với ba đặc trưng nút này.
- Không nói "GCN không học được gì": nó học, chỉ là học đúng cái một hồi quy trên 30 cột cũng học được.
