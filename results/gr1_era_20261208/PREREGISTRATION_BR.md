# Chốt trước, đợt BR: mức phạt thời kỳ ở chỗ cắt bằng nhau, trên những cấu hình kiểm toán viên chưa đụng (08/12/2026, đêm thứ mười bốn)

## Chuyện gì đang treo

Đợt BQ đọc bản kiểm toán nhóm ngưỡng bị bỏ quên và em tự tính lại: với L2 ở C bằng 1 trên ma trận
accessory nội bộ, khi **cả hai nhánh** cùng cắt ở phân vị tỉ lệ kháng thật của từng thuốc, mức phạt
còn **+0,0295** ở thời kỳ cũ và **+0,0256** ở thời kỳ mới (10 hạt, không hạt nào dưới 0). Tức là ở
chỗ cắt bằng nhau, mức phạt nhỏ và gần đối xứng, còn bất đối xứng lớn ở ngưỡng 0,5 là chuyện chỗ cắt.

Đó là phát hiện **sau khi nhìn**, trên đúng một cấu hình. Đợt này hỏi nó có đứng trên những cấu hình
chưa ai đo theo cách ấy không, nhất là mô hình mà dự án đang khuyến nghị (L1, C chọn trung thực), vốn
có bất đối xứng ở ngưỡng 0,5 chạy **ngược** chiều.

## Những gì em đã biết trước khi chạy

Ở ngưỡng 0,5 (đã trên đĩa, `bn_bon_khong_gian.csv` và `bo_thoi_ky_ngoai.csv`):

| cấu hình | phạt bỏ sót, kiểm thời kỳ cũ | phạt bỏ sót, kiểm thời kỳ mới |
|---|---|---|
| nội bộ, accessory, L1 chọn C trung thực | +0,0145 | +0,0472 |
| ngoài, 30 cột họ gene, L2 C bằng 1 | +0,0245 | +0,0307 |
| ngoài, 30 cột họ gene, L1 chọn C trung thực | +0,0292 | +0,0219 |
| (tham chiếu) nội bộ, accessory, L2 C bằng 1 | +0,1186 | +0,0079 |

Từ lưới của đợt AY (trên đĩa): với L1 ở C bằng 1 hoặc 3, tổng lỗi của nhánh vượt thời kỳ thua 45 tới 51
ô ở chiều kiểm thời kỳ mới và gần 0 ở chiều kiểm thời kỳ cũ. Em **chưa** tính chỗ cắt bằng nhau cho bất
cứ cấu hình nào trong ba cấu hình trên; việc đó cần điểm từng bộ gen, không bảng nào trên đĩa có.

Ma trận 30 cột nội bộ bị bỏ khỏi đợt này: ở ngưỡng 0,5 nó không bị phạt (0,000 và 0,002), nên chỗ cắt
bằng nhau không có gì để giải thích.

## Định nghĩa, chốt trước khi chạy

- **Nhánh vượt thời kỳ:** huấn luyện trọn thời kỳ kia, kiểm thời kỳ này. **Nhánh chia ngẫu nhiên:** CV
  5 phần trên mọi bộ gen có nhãn, ba hạt 20261208, 1, 2, lấy trung bình xác suất, chấm trên đúng tập
  kiểm của nhánh vượt thời kỳ. Giống hệt đợt BN và BO, kể cả liblinear, và C của L1 chọn một lần bằng
  CV 5 phần trong thời kỳ huấn luyện theo F1 ở 0,5 rồi dùng chung cho cả hai nhánh.
- Cohort ngoài cắt ở trung vị năm như đợt BO, chín thuốc; nội bộ bảy thuốc như đợt BN.
- **Chỗ cắt bằng nhau:** mỗi thuốc, mỗi nhánh gọi kháng đúng R bộ gen điểm cao nhất, R là số ca kháng
  thật của thuốc ấy ở thời kỳ kiểm. **Mức phạt ở chỗ cắt bằng nhau** = bỏ sót gộp của nhánh vượt thời kỳ
  trừ bỏ sót gộp của nhánh chia ngẫu nhiên, chia cho số ô kháng.
- Kiểm tính nhất quán: ở ngưỡng 0,5 các con số phải trùng bảng trên. Nếu không trùng, dừng và tìm chỗ lệch
  trước khi chấm.

## Dự đoán, viết trước khi chạy

**BR1.** Với L1 chọn C trung thực ở nội bộ, mức phạt ở chỗ cắt bằng nhau của hai chiều cách nhau **dưới
0,03** (ở ngưỡng 0,5 chúng cách nhau 0,0327). Tin chừng 55 phần trăm.

**BR2.** Ở cohort ngoài, cả bốn ô mô hình nhân chiều đều có mức phạt ở chỗ cắt bằng nhau **trong khoảng 0
tới 0,04**. Tin chừng 60 phần trăm.

**BR3.** Mức phạt ở chỗ cắt bằng nhau **dương** (nhánh vượt thời kỳ bỏ sót nhiều hơn khi cùng gọi đúng R
bộ gen) ở **ít nhất 5 trên 6** ô cấu hình nhân chiều. Tin chừng 70 phần trăm.

## Luật đọc kết quả, chốt trước

- BR1, BR2, BR3 cùng đạt: câu "ở chỗ cắt bằng nhau, thời kỳ để lại một mức phạt nhỏ, dương, gần đối xứng"
  đứng được ngoài cấu hình đã sinh ra nó, và có thể viết vào chỉ mục như một kết quả có chốt trước.
- BR1 trượt: với mô hình đang khuyến nghị, bất đối xứng **không** phải chuyện chỗ cắt, và phần thời kỳ thật
  sự nằm ở chiều xuôi thời gian, chiều có ý nghĩa khi triển khai. Phải ghi rõ như vậy.

## Phải báo dù kết quả thế nào

- Bảng sáu ô: bỏ sót và báo nhầm của hai nhánh ở ngưỡng 0,5, bỏ sót của hai nhánh ở chỗ cắt bằng nhau.
- Mức phạt theo từng thuốc ở chỗ cắt bằng nhau.

## Không được nói

- Chỗ cắt bằng nhau dùng tỉ lệ kháng thật của tập kiểm, nên nó là phép đo, không phải một cách triển khai.
- Hai cohort, mỗi cohort một cách cắt thời kỳ.
