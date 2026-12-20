# Chốt trước, đợt BG: chiều bất đối xứng của đợt P có phải tính chất của dữ liệu không (08/12/2026, đêm thứ mười)

## Chuyện gì đang treo

Đợt P có ba điều đọc được, và điều thứ hai được chép đi chép lại khắp dự án:

> **Hai chiều không như nhau.** Huấn luyện ở thời kỳ mới rồi đoán thời kỳ cũ thì bỏ sót thêm 0,173;
> chiều ngược lại chỉ thêm 0,009. Tức 454 bộ gen của đợt cũ dạy được về đợt mới, còn 713 bộ gen của đợt
> mới thì không dạy được về đợt cũ.

Đó là một câu về **dữ liệu**: đợt cũ chứa thông tin mà đợt mới không chứa. Nhưng bảng của đợt BB đêm
qua cho thấy mức phạt ở hai thời kỳ đổi dấu khi đổi kiểu phạt: L2 phạt nặng ở thời kỳ cũ (+0,1186) và
gần như không phạt ở thời kỳ mới (+0,0079), còn L1 với C chọn trung thực thì ngược lại (+0,0218 và
+0,0630). Nếu chiều bất đối xứng lật theo kiểu phạt thì nó là tính chất của **mô hình**, không phải của
dữ liệu, và câu trích ở trên phải viết lại.

## Những gì em đã biết trước khi chạy

- Bảng đợt BB (chép, tất cả ở ngưỡng 0,5, bỏ sót gộp bảy thuốc): L2 phạt +0,1186 ở thời kỳ cũ và
  +0,0079 ở thời kỳ mới; L1 C trung thực +0,0218 và +0,0630; L1 C bằng 3 +0,0072 và +0,0610.
- Luật tra gene bỏ sót 0,0702 ở thời kỳ cũ và 0,0177 ở thời kỳ mới, nên **tập kiểm thời kỳ cũ khó hơn**
  ở mọi mốc, điều đợt U đã đính chính. Vì thế dự đoán BG3 dưới đây **không** phải phép thử mới.
- Em **chưa** tính một đại lượng bất đối xứng nào không qua mô hình, và chưa so kiểu gene giữa hai thời
  kỳ.

## Định nghĩa, chốt trước khi chạy

**Bất đối xứng** `A = mức phạt ở thời kỳ cũ trừ mức phạt ở thời kỳ mới`, với mức phạt là bỏ sót gộp bảy
thuốc khi huấn luyện ở thời kỳ kia trừ bỏ sót gộp khi chia ngẫu nhiên, đo trên cùng tập kiểm. Đợt P báo
`A` chừng +0,164.

**Ba cấu hình và bốn ngưỡng** lấy đúng từ `bb_nguong.csv` của đợt BB, không chạy lại.

**Đại lượng không qua mô hình.** Với mỗi bộ gen, `kiểu gene` là tập họ gene nó mang trong ma trận 30
cột. Với mỗi thời kỳ, đếm tỉ lệ bộ gen **kháng ít nhất một trong bảy thuốc** mà kiểu gene của nó
**không xuất hiện ở một bộ gen kháng nào** của thời kỳ kia. Gọi là `tỉ lệ kiểu gene chưa từng thấy`.
Nếu đợt cũ thật sự "dạy được" còn đợt mới thì không, tỉ lệ này phải cao hơn ở thời kỳ cũ.

**Đại lượng thứ hai, cũng không qua mô hình.** Tỉ lệ kháng của bảy thuốc gộp ở mỗi thời kỳ, và khoảng
cách giữa hai tỉ lệ ấy; đây là thứ mà đợt Y chỉ ra là nguồn của ngưỡng lệch.

## Dự đoán, viết trước khi chạy

**BG1, phép chính.** Với L1 C chọn trung thực ở ngưỡng 0,5, `A` **âm**, tức chiều bất đối xứng lật so
với đợt P. Tin chừng 65 phần trăm.

**BG2.** Với L2 ở cắt khớp nền thật, trị tuyệt đối của `A` nhỏ hơn một nửa trị tuyệt đối của `A` ở
ngưỡng 0,5. Tin chừng 55 phần trăm.

**BG3 (không phải phép thử mới).** Luật tra gene bỏ sót nhiều hơn ở thời kỳ cũ, tức tập kiểm cũ khó
hơn. Tin chừng 95 phần trăm.

**BG4.** `Tỉ lệ kiểu gene chưa từng thấy` **cao hơn** ở thời kỳ cũ so với thời kỳ mới. Tin chừng 55
phần trăm.

**BG5.** Trong mười hai ô của bảng (ba cấu hình nhân bốn ngưỡng), dấu của `A` **không** đồng nhất: có
ít nhất một ô dương và một ô âm. Tin chừng 70 phần trăm.

**BG6.** Trị tuyệt đối của `A` lớn nhất là ở L2 ngưỡng 0,5, tức đúng cấu hình mà đợt P dùng. Tin chừng
60 phần trăm.

## Luật đọc kết quả, chốt trước

- BG1 hoặc BG5 đạt: điều đọc thứ hai của đợt P là một tính chất của **cấu hình mô hình**, không phải
  của dữ liệu, và câu "đợt cũ dạy được đợt mới, đợt mới không dạy được đợt cũ" phải hẹp lại thành "với
  L2 ở C bằng 1, ngưỡng 0,5".
- BG1 và BG5 cùng trượt, và BG4 đạt: chiều bất đối xứng là tính chất của dữ liệu, câu của đợt P giữ
  nguyên, và nó có thêm một chỗ dựa không qua mô hình.

## Phải báo dù kết quả thế nào

- Bảng `A` cho mười hai ô, kèm dấu.
- Hai đại lượng không qua mô hình, cho cả hai chiều.
- Số bộ gen và số ca kháng ở mỗi thời kỳ, để người đọc tự thấy cỡ mẫu.

## Không được nói

- Một cohort Typhimurium và một cách cắt thời kỳ ở năm 2016; không nói gì về cohort khác hay cách cắt
  khác.
- Đợt này không chạy lại mô hình nào; nó đọc lại bảng của đợt BB cộng hai phép đếm trên ma trận họ gene.
