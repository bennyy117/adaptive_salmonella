# Chốt trước, đợt EB: có cờ nào **không cần nhãn** báo được chỗ luật sẽ hỏng không (13/12/2026, đêm thứ hai mươi sáu)

## Chuyện gì đang treo

Cờ của đợt DS cần **chính nhãn** của ô ấy, nên nó là hậu kiểm. Thứ đáng giá hơn là một cờ chỉ cần bộ gen: nếu thông số lắp ráp báo trước được chỗ luật sẽ
bỏ sót thì phòng xét nghiệm biết trước nên cẩn thận với mẫu nào.

## Những gì em đã biết trước khi chạy

- Đợt A11: nhóm bỏ sót có bản lắp ráp ở phía nhạy, ngắn hơn nhóm kháng có gene 131 kb; nhóm ấy cũng **ít** contig hơn.
- 21 bộ gen bị bỏ sót, trong 978 tới 1.097 bộ gen luật gọi âm tùy thuốc.
- Em **chưa** đo khả năng xếp hạng của thông số lắp ráp.

## Định nghĩa, chốt trước khi chạy

- Mục tiêu: trong nhóm bộ gen **luật gọi âm** (gộp bảy thuốc chính, một bộ gen tính một lần nếu nó bị bỏ sót ở ít nhất một thuốc), phân biệt 21 bộ gen bị
  bỏ sót với phần còn lại.
- Ba đặc trưng, mỗi cái một mình: độ dài lắp ráp, số contig, N50. Và bản **chuẩn hóa trong dòng**: trừ trung vị và chia độ lệch tuyệt đối trung vị của
  cụm k150 của chính bộ gen ấy.
- Đo diện tích ROC của từng đặc trưng, cả hai chiều dấu, lấy chiều cho diện tích lớn hơn và ghi rõ chiều.

## Dự đoán, viết trước khi chạy

**EB1.** Diện tích ROC của độ dài lắp ráp thô **dưới 0,70**. Tin chừng 55 phần trăm.

**EB2.** Bản chuẩn hóa trong dòng k150 cao hơn bản thô **ít nhất 0,05**. Tin chừng 45 phần trăm.

**EB3.** **Không** đặc trưng nào, ở bất kỳ bản nào, đạt 0,80. Tin chừng 70 phần trăm.

**EB4.** Số contig có diện tích ROC **dưới 0,60**. Tin chừng 60 phần trăm.

## Luật đọc kết quả, chốt trước

- EB3 trượt (có đặc trưng đạt 0,80): có cờ không cần nhãn, và phải đo tiếp giá của nó như đợt DW.
- EB1 và EB3 đạt: thông số lắp ráp **không** báo trước được, nên thứ duy nhất dự án giao được vẫn là cờ hậu kiểm của đợt DS.

## Không được nói

- 21 ca dương là rất ít; diện tích ROC ở đây có sai số lấy mẫu lớn, phải báo kèm số ca.
