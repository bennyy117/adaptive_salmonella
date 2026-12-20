# Chốt trước, đợt AH: 27 ô kháng mà không bộ gen nào mang gene là gì (08/12/2026)

## Chuyện gì đang treo

Điều treo số 5 của bản giao đêm qua: ma trận accessory 4.073 cột không thấy gì trong 27 ô kháng
mà luật tra gene bỏ sót, và phép hợp đợt AF vớt được **0** ô trong số ấy dù được tiêu 5 lần số
lần gọi kháng. Câu hỏi em viết ra đêm qua là "sinh học hay lỗi đo kiểu hình", và em để treo.

Bốn lời giải thích loại trừ nhau:

- (a) **đo sát ngưỡng**: MIC nằm đúng một nồng độ trên ngưỡng kháng, tức là nhiễu phép đo;
- (b) **ghép nhầm mẫu**: bộ gen và kiểu hình không thuộc cùng một chủng;
- (c) **cơ chế ngoài danh mục** nhưng vẫn ở trong genome, tức accessory có tín hiệu mà luật không đọc;
- (d) **mất khi lắp ráp hoặc chú giải**: gene có trong read thô nhưng rơi khỏi bản lắp.

(d) đã bị bác ở đợt read 29/11: trên 16 ca đánh giá được, chỉ **1** ca có họ gene kỳ vọng đủ chiều
dài trong read thô, và 0 trên 14 ca chỉ kháng streptomycin. Đợt này không đọc lại read; nó đo (a),
(b), (c).

## Những gì em đã biết trước khi chạy, phải ghi ra

Em đã xem bảng nồng độ của cohort nội bộ trước khi viết tệp này, nên các dự đoán dưới đây **không**
mù về chuyện ấy, và em ghi rõ để người đọc trừ đi:

- `AMP` chỉ có bốn giá trị 1, 2, 4, 32, mà ngưỡng kháng là 32. `AUG`, `CHL`, `FOX` cao nhất là 32,
  ngưỡng cũng 32. `FIS` cao nhất là 256, ngưỡng là 512. Nghĩa là với **năm thuốc này bảng bị chặn
  đúng ở ngưỡng**, mọi ca kháng đều nằm ở nồng độ cao nhất từng thử, nên không đo được "cách ngưỡng
  bao xa".
- Chỉ `AXO` (ngưỡng 4; có 4, 8, 16, 32, 64) và `TET` (ngưỡng 16; có 16, 32) còn chỗ phía trên
  ngưỡng để so.
- 20 bộ gen có ít nhất một lớp kháng mà cột determinant của NARMS không giải thích được. Trong đó
  9 bộ gen hụt 1 lớp, 7 hụt 2 lớp, 2 hụt 3 lớp, 2 hụt cả 4 lớp (BL, C, Su, T).

Em **chưa** xem MIC của từng ô trong số 27 ô, chưa chạy phép làm giàu accessory nào, chưa xem thứ
hạng của chúng trong bảng điểm của mô hình.

## Định nghĩa, chốt trước khi chạy

- **Ô không gene** = cặp (bộ gen, thuốc) mà kiểu hình kháng và luật danh mục sửa 08/12 trên ma trận
  họ gene nói không, với bộ gen thuộc 20 bộ gen trên. Đúng định nghĩa `la_kt` của `part_af.py`.
- **Ô có gene** = cặp (bộ gen, thuốc) kháng mà luật nói có. Dùng làm chứng đối.
- **Nồng độ thấp nhất còn kháng** = giá trị nhỏ nhất trong bảng mà lớp NARMS gọi là R, tính riêng
  từng thuốc trên cả 1.167 bộ gen.
- **Chặn trên** = ô có MIC bằng giá trị lớn nhất từng thử của thuốc ấy.
- **Mô hình** = hồi quy logistic L1 C bằng 1, `solver='liblinear'`, `random_state=0`, trên
  `C.band(Xacc)`, huấn luyện thời kỳ mới kiểm thời kỳ cũ, đúng như đợt AF.
- **Phép làm giàu** = với mỗi thuốc, so từng cột accessory trong dải giữa các bộ gen mang ô không
  gene với các bộ gen nhạy thuốc ấy **cùng năm** (vì serovar nội bộ chỉ có một). Kiểm chính xác
  Fisher hai phía, sửa Bonferroni trên số cột trong dải, mức 0,05.

## Dự đoán, viết trước khi chạy

**AH1.** Với `TET`, ô không gene nằm ở nồng độ thấp nhất còn kháng (16) nhiều hơn ô có gene: từ 60
phần trăm so với không quá 20 phần trăm. Tin chừng 70 phần trăm. *Đây là dự đoán chính cho (a).*

**AH2.** Với `AXO`, ô không gene nằm đúng ở 4 từ 60 phần trăm. Tin chừng 60 phần trăm. Ít ô nên
nhiễu.

**AH3.** Với `AMP`, `AUG`, `CHL`, `FOX`, `FIS`, từ 95 phần trăm ô kháng nằm ở chặn trên, tức là với
năm thuốc ấy câu hỏi (a) **không trả lời được bằng dữ liệu này**. Tin chừng 85 phần trăm. Dự đoán
này là để nói giới hạn ra, không phải để thắng.

**AH4.** Bốn bộ gen hụt từ 3 lớp trở lên mang từ một phần ba số ô không gene của thời kỳ cũ. Tin
chừng 60 phần trăm. *Đây là dự đoán chính cho (b): nếu đúng thì điều treo số 5 teo lại thành vài
mẫu đáng nghi, không phải một hiện tượng.*

**AH5.** Không cột accessory nào trong dải làm giàu ở mức Bonferroni 0,05 cho bất kỳ thuốc nào.
Tin chừng 70 phần trăm. *Đây là dự đoán chính cho (c): nếu đúng thì accessory thật sự không thấy gì,
và câu "mô hình không giúp nổi luật" của đợt AF có lời giải thích chứ không chỉ là một con số.*

**AH6.** Thứ hạng trung vị của 27 ô ấy trong bảng điểm L1 nằm dưới phân vị 50 của toàn bộ tập kiểm,
tức mô hình xếp chúng vào nửa dưới. Tin chừng 65 phần trăm.

**AH7.** Trong 20 bộ gen ấy, số bộ gen mà cột determinant của NARMS **trống hoàn toàn** chiếm từ một
nửa. Tin chừng 55 phần trăm. Trống hoàn toàn nghiêng về (b) hơn là (c), vì một cơ chế mới chỉ xóa
một lớp chứ không xóa cả cột.

## Bổ sung, viết sau khi AH1, AH2, AH4 trượt và trước khi chạy ba phép mới

AH1 và AH2 trượt: **33 trên 34** ô không gene nằm ở nồng độ cao nhất từng thử của thuốc ấy, ô còn
lại cũng cách ngưỡng hai nồng độ. Nên (a) đo sát ngưỡng không được dữ liệu ủng hộ: đây là kháng
hết mức, không phải kháng lờ mờ. AH5 và AH6 đạt, và phép kiểm có đủ sức, nên (c) cơ chế trong ma
trận accessory cũng bị bác. Còn lại (b).

Một kết quả của phần bổ sung làm em phải cẩn thận: mang **0** họ gene AMR là chuyện thường ở cohort
này, 78,5 phần trăm bộ gen như thế, nên "bộ gen trống trơn" tự nó không đáng nghi. Mẫu nền phải là
các bộ gen **có kháng**, không phải cả cohort. Ba phép dưới đây sửa chỗ ấy và đo (b) cho tử tế.

**AH8.** Trong các bộ gen kháng ít nhất một lớp, mang 0 họ gene AMR là chuyện hiếm, dưới 15 phần
trăm. Tin chừng 70 phần trăm. *Nếu đúng thì 16 trên 20 mới là bất thường thật.*

**AH9.** Ô không gene nằm trong dòng có tỉ lệ kháng thuốc ấy thấp hơn ô có gene, Mann Whitney p
dưới 0,001. Tin chừng 80 phần trăm. *Họ hàng của chúng nhạy thuốc.*

**AH10.** Dấu vết đổi mẫu trên khay: 20 bộ gen hụt gene **không** gần các bộ gen thừa gene hơn mức
tình cờ, tính theo khoảng cách số hiệu mẫu, phép đổi chỗ 2.000 lần, p trên 0,05. Tin chừng 55 phần
trăm. *Em thật sự không biết, và số hiệu mẫu có thể chẳng phản ánh vị trí khay nào.*

## Không được nói

- Nồng độ sát ngưỡng **không** chứng minh kiểu hình sai; nó nói phép đo ở đó không chắc.
- Dòng có tỉ lệ kháng thấp **không** độc lập với chuyện không mang gene, vì ở cohort này kháng gần
  như luôn do gene. AH9 thêm thông tin "họ hàng nhạy thuốc", không thêm một bằng chứng rời.
- Cột determinant trống **không** chứng minh ghép nhầm mẫu; nó chỉ làm cho ghép nhầm khả dĩ hơn.
- Phép làm giàu không ý nghĩa **không** chứng minh không có cơ chế mới; với 27 ô thì sức phát hiện
  rất thấp, và em phải báo sức phát hiện ấy ra chứ không được đọc "không ý nghĩa" thành "không có".
