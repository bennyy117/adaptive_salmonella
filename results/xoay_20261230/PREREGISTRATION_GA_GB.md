# Tiền đăng ký đêm thứ bốn mươi hai: phép xoay lượt chạy có xảy ra ở lô khác không, và đọc thô có mang bộ gen bị xoay không

Viết ngày 11/12/2026, khoảng 21 giờ, **trước khi** lấy serovar ghi của bất kỳ lượt chạy láng giềng nào của các bản ghi lệch ngoài bộ 13 lượt đã biết,
và trước khi đếm đọc thô của bốn lượt chạy trong bộ ấy.

## Điều em đã biết

Đêm thứ bốn mươi mốt: 13 lượt chạy liền nhau của PRJNA292661 (SRR3664702 tới SRR3664714) bị xoay một vị trí; bộ gen của lượt k là của chủng ở lượt k
cộng 1. Em đã thấy danh sách lượt chạy SRR3664685 tới SRR3664745 (tên chủng, chưa có serovar) và serovar ghi của các bản ghi BV-BRC 590.12870 tới
590.12930. Em biết serovar ghi, serovar đa số, số k-mer và BioProject (theo BV-BRC) của 36 bản ghi lệch theo quy tắc đa số (`part_fu_lo_console.txt`),
và ST của chúng (`fx_mlst.csv`). Em **chưa** thấy serovar ghi của các lượt chạy láng giềng của 27 bản ghi lệch nằm ngoài bộ 13 lượt, và chưa mở dự án
PRJNA284276 của 590.12643.

## Đợt GA: phép xoay hay tráo ở lô khác

Bản ghi: 36 bản ghi lệch theo quy tắc đa số, bỏ chín bản ghi thuộc bộ 13 lượt (590.12893, 590.12895, 590.12896, 590.12899, 590.12900, 590.12901,
590.12902, 590.12903, 28901.8768), còn 27. Đối chứng: 100 bản ghi không lệch theo cả hai quy tắc, bốc ngẫu nhiên với hạt 2026 trong số có số SRA.

Kiểu bộ gen T: ST 19 hoặc 34 là Typhimurium; ST 869 là IIIa; không có ST nhưng từ 185.000 k-mer LT2 trở lên là Typhimurium (ngưỡng chọn từ cửa sổ đêm
qua: Typhimurium 191 tới 194 nghìn, Saintpaul 165 tới 166 nghìn); dưới 100.000 k-mer mà không phải ST 869 thì không xác định (loại); còn lại là serovar
đa số trong mười bộ gen gần nhất. Với đối chứng, T là serovar ghi của chính nó.

Láng giềng: lấy lượt chạy đầu tiên trong trường SRA của bản ghi (số k), hỏi ENA 25 lượt chạy từ k trừ 12 tới k cộng 12 (cùng tiền tố), giữ các lượt
cùng dự án (study) với lượt k. Láng giềng trước và sau là lượt cùng dự án gần nhất về hai phía. Serovar ghi của một lượt: trường `serovar` của ENA, nếu
trống thì `serotype`; chuẩn hóa về tám serovar bảng, Typhimurium (gồm các dạng 4,[5],12:i:- và 4,12:i:-) và IIIa (chứa IIIa hoặc arizonae).

Khớp: T trùng serovar ghi của láng giềng trước hoặc sau. Cơ hội: với mỗi bản ghi, f là tỉ lệ T trong serovar ghi của các lượt cùng dự án trong cửa sổ
(trừ chính nó); p bằng 1 trừ (1 trừ f) bình phương nếu có hai láng giềng, bằng f nếu có một. Kỳ vọng là tổng p; p của phép thử là đuôi trên của phân
phối Poisson nhị thức.

| Mã | Dự đoán | Tin |
|---|---|---|
| GA1 | Trong các bản ghi lệch đủ điều kiện, ít nhất 40 phần trăm có T trùng serovar ghi của một láng giềng liền kề | 45 |
| GA2 | Số khớp ở bản ghi lệch vượt kỳ vọng cơ hội, p một phía dưới 0,05 | 55 |
| GA3 | 590.12643 (bộ gen IIIa, SRR3136894, PRJNA284276) có một láng giềng liền kề ghi IIIa | 35 |
| GA4 | Ở đối chứng, số khớp quan sát nằm trong khoảng 0,7 tới 1,3 lần kỳ vọng của mô hình cơ hội (mô hình hiệu chuẩn) | 55 |

Quy tắc rỗng: GA1, GA2 cần ít nhất 10 bản ghi lệch đủ điều kiện; GA4 cần ít nhất 50 đối chứng đủ điều kiện. GA3 cần SRR3136894 có ít nhất một láng
giềng cùng dự án có serovar ghi.

Quy tắc đọc: nếu GA4 trượt vì đối chứng khớp nhiều hơn 1,3 lần kỳ vọng (lô xếp theo serovar), p của GA2 bị thổi phồng; khi ấy em so tỉ số quan sát trên
kỳ vọng của bản ghi lệch với tỉ số ấy của đối chứng, và chỉ coi phép xoay hay tráo là phổ biến nếu tỉ số của bản ghi lệch lớn hơn hẳn. Nếu GA1 và GA2
đều trượt, bộ 13 lượt là một sự cố riêng, không phải cơ chế chung của bản ghi lệch.

## Đợt GB: đọc thô của bộ 13 lượt có mang bộ gen bị xoay không

Đo như đợt FV: tỉ lệ k-mer của đọc có mặt trong bộ gen tham chiếu LT2, trung bình trên 800.000 đọc R1 đầu tiên.

| Mã | Dự đoán | Tin |
|---|---|---|
| GB1 | Đọc của SRR3664707 và SRR3664702 (bộ gen IIIa) có độ khớp LT2 trung bình không quá 0,35 | 80 |
| GB2 | Đọc của SRR3664706 và SRR3664703 (bộ gen Heidelberg) có độ khớp LT2 trung bình ít nhất 0,60 | 75 |

Quy tắc rỗng: lượt nào không tải được thì phần dự đoán ấy không phải phép thử.

## Điều không được nói

Khớp với láng giềng không chứng minh tráo hay xoay ở phòng thí nghiệm; nó chỉ cho biết bản ghi lệch có hay mang serovar của mẫu được xử lý ngay cạnh hay
không. GB đạt chỉ nói đọc nộp lên mang bộ gen ấy, không nói được đọc hay metadata đã lệch.
