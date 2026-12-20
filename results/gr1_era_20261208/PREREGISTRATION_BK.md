# Chốt trước, đợt BK: mô hình thưa chọn cột nào, và nó có tìm lại danh mục không (08/12/2026, đêm thứ mười hai)

## Chuyện gì đang treo

Bốn giả thuyết giải thích mức phạt thời kỳ đều chết (P5, R, T, W). Thứ còn đứng là một **mô tả** mà
đợt T ghi ở phần làm sau: hồi quy L2 trên 4.073 cột đặt trọng số dương lên 1.450 tới 2.120 cột, nên
cột cơ chế chỉ góp một phần điểm, và ca kháng của thời kỳ cũ mang ít cột trong số ấy hơn. Đợt AY và
BB sau đó cho thấy đổi sang L1 với C chọn trung thực thì mức phạt gần như biến mất, và mô hình ấy chỉ
dùng chừng 78 cột.

Hai điều ấy ghép lại thành một dự đoán chưa ai thử: **nếu lời giải thích "loãng điểm" đúng thì mô hình
thưa phải chọn đúng các cột cơ chế**, tức tìm lại chính danh mục gene. Nếu nó chọn thứ khác thì lời
giải thích ấy cũng sai nốt, và dự án không còn lời giải thích nào.

## Những gì em đã biết trước khi chạy

- Ma trận accessory nội bộ có **18.125 cột mang tên gene**, lọc tần suất còn 4.073. Trong đó **có**
  các cột tên gene kháng thuốc: `tet(A)`, `tetR(A)`, `sul1`, `sul2`, `floR`, `aadA1`, `aph(6)-I`,
  `aac(3)-VIa`, `dfrA12`, `blaTEM` và nhiều cột khác. Em đã nhìn danh sách tên cột, **chưa** nhìn một
  hệ số nào.
- Đợt AY: L1 với C chọn trung thực dùng trung bình 78 cột khác 0; C được chọn là 1 hoặc 3 tuỳ thuốc.
- Đợt T (làm sau): tám dấu mạnh nhất của TET gồm `tet(A)`, `tetR(A)` và `sul2`. Đây là **thông tin
  sẵn có** về L2, nên dự đoán BK3 dưới đây được thông tin một phần.

## Định nghĩa, chốt trước khi chạy

**Hai mô hình.** L2 ở C bằng 1 (mã hiện nay) và L1 với C chọn trung thực cho từng thuốc, lấy thẳng từ
`ay_chon_c.csv`. Cả hai khớp trên **toàn bộ** 1.167 bộ gen, `liblinear`, `random_state=0`.

**Cột cơ chế của một thuốc.** Cột accessory mà tên của nó, sau khi bỏ hậu tố allele
(`re.sub(r"-?\d+$","",ten)`), trùng với gốc họ của một allele mà danh mục máy của đợt AV tính cho
thuốc ấy; hoặc tên trùng chính allele ấy. Danh sách tính trước, không nhìn hệ số.

**Cột AMR bất kỳ.** Cột có tên trùng (sau cùng phép bỏ hậu tố) với một allele bất kỳ trong bảng 114
allele của đợt AV, hoặc với `mdsA`, `mdsB`.

**Thiếu hụt điểm.** Với mỗi thuốc và mỗi mô hình huấn luyện ở thời kỳ mới: tổng trọng số dương mà một
bộ gen thu được, lấy trung vị ở ca kháng bắt được và ở ca kháng bị bỏ sót của thời kỳ cũ; **tỉ số
thiếu hụt** = trung vị của ca bỏ sót chia trung vị của ca bắt được.

## Dự đoán, viết trước khi chạy

**BK1, phép chính.** Với ít nhất **5 trên 7** thuốc, cột có hệ số dương lớn nhất của L1 là một **cột
cơ chế** của chính thuốc ấy. Tin chừng 65 phần trăm.

**BK2.** Trung vị (qua bảy thuốc) của tỉ lệ cột khác 0 của L1 là cột AMR bất kỳ, từ **0,10** trở lên.
Tin chừng 55 phần trăm.

**BK3 (được thông tin một phần từ đợt T).** Trong 20 cột có hệ số dương lớn nhất, L1 chứa **nhiều**
cột cơ chế hơn L2, tính trung bình qua bảy thuốc. Tin chừng 60 phần trăm.

**BK4.** Tỉ số thiếu hụt của L1 **gần 1 hơn** tỉ số của L2, tính trung bình qua bảy thuốc. Tin chừng
55 phần trăm.

**BK5.** Tổng số cột cơ chế khác nhau mà L1 chọn với hệ số dương, gộp bảy thuốc, nằm trong khoảng 5
tới 60. Tin chừng 55 phần trăm.

**BK6.** Với ít nhất 5 trên 7 thuốc, L1 chọn ít nhất một cột cơ chế với hệ số dương. Tin chừng 70
phần trăm.

## Luật đọc kết quả, chốt trước

- BK1 và BK6 đạt: lời giải thích "loãng điểm" của đợt T được xác nhận từ một hướng độc lập, và câu
  cho bản bàn giao là "mô hình thưa tìm lại chính danh mục, nên danh mục là thứ đáng giao".
- BK1 trượt: mô hình thưa học một thứ khác, và dự án **không còn** lời giải thích nào cho mức phạt
  thời kỳ. Phải ghi đúng như thế.

## Phải báo dù kết quả thế nào

- Với mỗi thuốc: 10 cột hệ số dương lớn nhất của L1 và của L2, đánh dấu cột nào là cột cơ chế.
- Số cột khác 0, số cột cơ chế, số cột AMR bất kỳ, cho cả hai mô hình.
- Bảng tỉ số thiếu hụt cho cả hai mô hình.

## Không được nói

- Một cohort Typhimurium; không nói gì về serovar khác.
- Tên cột accessory do đường ống chú giải cũ đặt, không phải do AMRFinderPlus, nên trùng tên không
  chắc là trùng gene.
