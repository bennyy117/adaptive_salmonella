# Chốt trước, đợt BD: lặp lại phép thử mẫu đứng cạnh của đợt AR ở cohort ngoài (08/12/2026, đêm thứ chín)

## Chuyện gì đang treo

Đêm thứ sáu, đợt AR tìm thấy ở cohort nội bộ: trong 16 bộ gen kháng mà không mang họ gene nào, **4 bộ**
có một mẫu đứng cạnh (số hiệu mẫu chênh không quá 2) mang đúng kiểu gene bằng kiểu hình của bộ bất
thường, trong khi chờ đợi ngẫu nhiên là 0,26 (p 0,0002). Đó là phát hiện mạnh nhất dự án có về chuyện
nhầm mẫu, và nó **chưa bao giờ được thử ở cohort thứ hai**.

Cohort ngoài có một trục đứng cạnh tương đương: số hiệu BioSample. 2.386 BioSample khác nhau, và 1.313
cặp số liền nhau cách nhau không quá 2, nên đây là một loạt mẫu nộp liên tiếp, đúng như loạt số hiệu
mẫu của NARMS.

## Những gì em đã biết trước khi chạy

- Đợt BA: cohort ngoài có 984 bộ gen trống allele (chỉ mang `mdsA`, `mdsB` hoặc không gì), và **28**
  trong số đó có ít nhất một ô nhãn kháng. 28 bộ ấy giữ 50 ô bỏ sót.
- Số hiệu BioSample đọc được cho 2.517 trên 2.518 khóa, trải từ 2.640.778 tới 40.576.711.
- Em **chưa** tìm một mẫu đứng cạnh nào, chưa chạy một phép hoán vị nào cho cohort này.
- Khác với cohort nội bộ, ở đây em **không** có ma trận accessory để đo khoảng cách gene giữa hai bộ
  gen, nên phần "hai bộ gen không phải cùng một chủng" sẽ đo bằng serovar, MLST và số allele chênh.

## Định nghĩa, chốt trước khi chạy

**Nhóm bất thường (gọi là N28).** Bộ gen cohort ngoài không mang allele nào ngoài `mdsA` và `mdsB`, và
có ít nhất một ô nhãn kháng trên 16 thuốc của đợt BA. Em chốt tập này theo đúng định nghĩa ấy và báo
cỡ thật khi chạy.

**Kiểu hình của bộ bất thường.** `U` = tập thuốc mà nó có nhãn kháng, trong 16 thuốc.

**Kiểu gene của một bộ gen bất kỳ.** `G` = tập thuốc mà danh mục máy của đợt AV gọi là kháng, trong 16
thuốc.

**Mẫu đứng cạnh.** Bộ gen `j` khác `i`, có số hiệu BioSample chênh không quá `k`. Cửa sổ chính
**k bằng 2**, đúng như đợt AR; báo thêm k bằng 1, 5 và 10.

**Trùng khớp.** `G[j]` khác rỗng và `G[j]` bằng đúng `U[i]`. Giống hệt luật của đợt AR.

**Phân bố rỗng.** Với mỗi bộ gen của N28, rút ngẫu nhiên một bộ gen thay thế trong số các bộ gen
**trống allele cùng vùng địa lý và cùng năm**, rồi đếm lại số trùng khớp. 10.000 lượt, hạt 20261210.
Nếu một tầng không đủ 5 bộ gen để rút thì nới sang cùng vùng, mọi năm, và ghi rõ.

**Phép phụ.** Làm lại với trục đứng cạnh là phần số của khóa BV-BRC, trong cùng tiền tố taxon.

## Dự đoán, viết trước khi chạy

**BD1, phép chính.** Có ít nhất một bộ gen của N28 có mẫu đứng cạnh trùng khớp ở cửa sổ 2. Tin chừng
50 phần trăm.

**BD2.** Số bộ gen có trùng khớp vượt phân vị 97,5 của phân bố rỗng. Tin chừng 45 phần trăm.

**BD3.** Phần lớn N28 **không** có mẫu đứng cạnh trùng khớp (dưới một nửa có), đúng như đợt AR tìm
được 4 trên 16. Tin chừng 80 phần trăm.

**BD4.** Nếu có trùng khớp, ít nhất một cặp có hai bộ gen **khác serovar hoặc khác MLST**, tức không
phải cùng một chủng mất plasmid. Tin chừng 55 phần trăm.

**BD5.** Trục khóa BV-BRC cho kết quả cùng hướng với trục BioSample (cả hai cùng có hoặc cùng không có
trùng khớp vượt rỗng). Tin chừng 60 phần trăm.

**BD6.** Các bộ gen của N28 **không** rải đều theo thời gian: năm đông nhất giữ từ 40 phần trăm. Tin
chừng 50 phần trăm.

## Luật đọc kết quả, chốt trước

- BD1 và BD2 đạt: phát hiện của đợt AR lặp lại ở cohort thứ hai, trên một trục đứng cạnh khác, và câu
  "một phần nhóm bất thường là nhầm mẫu" được nâng từ một cohort lên hai.
- BD1 hay BD2 trượt: phát hiện của đợt AR vẫn chỉ có ở cohort nội bộ, và phải nói đúng như vậy; cohort
  ngoài có thể đơn giản là không giữ thứ tự mẫu trong số hiệu BioSample.

## Phải báo dù kết quả thế nào

- Cỡ thật của N28, phân bố theo serovar, năm và vùng.
- Mọi cặp trùng khớp: hai khóa, hai BioSample, serovar, MLST, allele của mẫu đứng cạnh, kiểu hình của
  bộ bất thường.
- Số trùng khớp ở cả bốn cửa sổ, cho cả hai trục, kèm phân bố rỗng.

## Không được nói

- Số hiệu BioSample là thứ tự **nộp**, không nhất thiết là thứ tự đo hay thứ tự nuôi cấy; một cohort
  gộp từ nhiều nguồn có thể trộn thứ tự ấy.
- Trùng khớp là bằng chứng gợi ý, không phải chứng minh; đợt AR cũng chỉ kết luận được tới mức ấy.
