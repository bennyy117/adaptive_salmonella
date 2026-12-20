# Chốt trước, đợt AI: nửa AP của mức phạt thời kỳ (08/12/2026)

## Chuyện gì đang treo

Điều treo số 6 của bản giao đêm qua. Đợt AC đã tách mức phạt thời kỳ ở **số ô bỏ sót**: cắt cỡ tập
huấn luyện đáng 0,0191, phần còn lại 0,0099 với khoảng chứa số không. Nhưng ở **AP trung bình theo
thuốc** thì cùng phép tách ấy cho: đủ cỡ 0,9330, cắt cỡ 0,9149, vượt thời kỳ 0,8910. Cỡ dữ liệu
đáng 0,0181, còn lại **0,0239** là thời kỳ. Em ghi lại là "43 phần trăm là cỡ, còn 0,024 là thời kỳ"
rồi để treo.

Chỗ này có một nghịch lý phải giải, không phải một con số phải đo thêm. Ở **ngưỡng thần** khoảng
cách thời kỳ gần như bằng không, mà ở **AP** nó là 0,0239. AP là số tóm cả đường cong, ngưỡng thần
là một điểm trên đường cong ấy. Vậy thời kỳ làm hỏng **chỗ nào** của bảng xếp hạng, và chỗ ấy có ai
dùng không.

## Những gì em đã biết trước khi chạy

Từ `part_ac_console.txt`, đã in rồi: với L1 thì AP là đủ cỡ 0,9640, cắt cỡ 0,9563, vượt thời kỳ
0,9537, tức cỡ đáng 0,0077 và thời kỳ còn **0,0026**. Nhưng đợt AC **không** in khoảng tin cho AP,
nên em chưa biết 0,0026 có chứa số không hay không, và chưa biết 0,0239 của L2 có chứa số không hay
không. Em cũng chưa xem precision ở recall cố định, chưa xem AUC, chưa tách theo thuốc.

## Định nghĩa, chốt trước khi chạy

- **Ba nhánh**, **10 hạt chốt trước**, **hai hình phạt** định nghĩa đúng như `PREREGISTRATION_AC.md`
  và `part_ac.py`: nhánh đủ cỡ là 5 lớp ngẫu nhiên trên toàn bộ, nhánh cắt cỡ là 5 lớp ngẫu nhiên
  nhưng tập huấn luyện bị cắt về đúng cỡ tập huấn luyện của nhánh vượt thời kỳ, nhánh vượt thời kỳ
  là huấn luyện thời kỳ mới kiểm thời kỳ cũ. Tất cả đọc trên ô của **thời kỳ cũ**.
- **AP** = `average_precision_score`, tính riêng từng thuốc rồi lấy trung bình bảy thuốc.
- **AUC** = `roc_auc_score`, cùng cách gộp. AUC không đổi khi tỉ lệ kháng đổi, AP thì đổi; nên cặp
  AP và AUC tách được "hỏng xếp hạng" khỏi "đổi tỉ lệ".
- **Precision ở recall r** = độ chính xác cao nhất đạt được tại recall từ r trở lên, đọc từ
  `precision_recall_curve`, tại r thuộc {0,50; 0,70; 0,80; 0,90; 0,95; 0,99}.
- **Khoảng tin** = bootstrap 2.000 lần trên cặp (hạt, thuốc), phân vị 10 và 90, giống đợt AC.
- **Khớp ngân sách** = cho mô hình đúng số lần gọi kháng mà luật gọi, định nghĩa như đợt AB và AF.
- **Vòng xoay marker** của đợt T đọc từ `t_marker_turnover.csv`, không tính lại.

## Dự đoán, viết trước khi chạy

**AI1.** Với L1, khoảng cách AP giữa nhánh vượt thời kỳ và nhánh cắt cỡ có khoảng tin chứa số không.
Tin chừng 75 phần trăm. *Nếu đúng thì điều treo số 6 đóng luôn bằng cùng một khuyến nghị đã có,
không cần kết luận mới nào.*

**AI2.** Với L2, khoảng cách thời kỳ ở **AUC** nhỏ hơn một nửa khoảng cách ở **AP**. Tin chừng 70
phần trăm. *Tức phần lớn chỗ tụt AP không phải là xếp hạng xấu đi.*

**AI3.** Với L2, chỗ tụt precision dồn về phía recall cao: khoảng cách tại recall 0,95 lớn hơn ít
nhất ba lần khoảng cách tại recall 0,50. Tin chừng 60 phần trăm. *Đây là dự đoán chính: nếu đúng
thì 0,024 kia nằm ở chỗ không ai vận hành.*

**AI4.** Hai thuốc nặng nhất gánh từ 60 phần trăm khoảng cách AP của L2. Tin chừng 55 phần trăm.

**AI5.** Với L1, ở ngân sách gọi kháng bằng nhau, khoảng cách thời kỳ sau khi đã cắt cỡ không quá 3
ô. Tin chừng 60 phần trăm. *Đây là chỗ nối AP về lại một quyết định thật.*

## Không được nói

- AP và AUC cùng tụt thì **không** kết luận được là xếp hạng hỏng ở chỗ nào; phải đọc precision ở
  recall cố định mới nói được.
- Khoảng tin chứa số không **không** phải là "bằng không". Đợt AC đã học bài này: ước lượng điểm
  dịch 0,005 khi đổi từ 10 hạt sang 100 hạt, tức đúng bằng cỡ thứ đang đo.
