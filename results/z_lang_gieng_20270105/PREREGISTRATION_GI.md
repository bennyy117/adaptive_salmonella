# Tiền đăng ký đêm thứ bốn mươi tám: bộ gen của lượt chạy bên cạnh có giải thích các ô bỏ sót trống allele còn lại không

Viết ngày 11/12/2026, khoảng 19 giờ 45, **trước khi** tra bản ghi BV-BRC của các lượt chạy bên cạnh, trước khi lấy bản lắp ráp hay kháng sinh đồ của
chúng.

## Bối cảnh

Cohort ngoài có 13 bộ gen Z (kháng mà không có allele của lớp thuốc). Hai đã có lời giải thích: 590.12900 nằm trong bộ 13 lượt bị xoay, và 590.12643 đổi
bộ gen với bản ghi bên cạnh (đêm 47). Bốn bộ gen Z không có số lượt chạy (149539.886, 58712.80, 108619.181, 108619.182). Còn **bảy**: 590.12350 (kháng
AMP), 590.14838 (AMP, AXO, FIS, FOX, TET), 590.15276 (AXO), 590.16068 (FIS, TET), 590.16138 (FIS, TET), 590.13676 (TET), 590.15818 (TET). Em biết kiểu
hình và số lượt chạy của chúng, chưa biết gì về các lượt bên cạnh.

## Định nghĩa

Láng giềng của một bộ gen Z có lượt chạy số k: các bản ghi BV-BRC (bất kỳ, không chỉ có kháng sinh đồ) có lượt chạy k trừ 2, k trừ 1, k cộng 1, k cộng 2
cùng tiền tố. Gene: tìm trên bản lắp ráp bằng cửa sổ 100 base như đợt GE. Bộ gen láng giềng **giải thích** bộ gen Z khi nó mang gene của mọi lớp ứng với
các thuốc mà bản ghi Z kháng (trong bảy thuốc chính, theo luật của đợt GE). Cơ hội: q là tỉ lệ bộ gen cohort ngoài cùng BioProject với bộ gen Z (theo
BV-BRC) mà kiểu gene (allele AMRFinderPlus, luật `cat_noi`) phủ mọi thuốc kháng ấy; xác suất cơ hội của bộ gen Z là 1 trừ tích (1 trừ q) trên các láng
giềng đã tìm gene.

| Mã | Dự đoán | Tin |
|---|---|---|
| GI1 | Ít nhất hai trong bảy bộ gen Z có một láng giềng giải thích nó | 35 |
| GI2 | Số bộ gen Z được giải thích vượt kỳ vọng cơ hội, p một phía dưới 0,05 | 30 |

Quy tắc rỗng: GI1, GI2 cần ít nhất bốn bộ gen Z có ít nhất một láng giềng tìm được gene.

Quy tắc đọc: GI1 và GI2 đạt thì đổi bộ gen với lượt bên cạnh là một cách giải thích lặp lại cho ô bỏ sót trống allele ở cohort ngoài. Trượt thì hai ca đã
giải thích là riêng lẻ, và các ô bỏ sót còn lại cần cách giải thích khác (tráo xa hơn, mẫu không có trong cơ sở dữ liệu, hoặc cơ chế chưa biết). Mọi ca
"giải thích được" sẽ được báo kèm kháng sinh đồ của bản ghi láng giềng, như một kiểm tra thêm, không phải dự đoán.

## Điều không được nói

Láng giềng mang gene phù hợp không chứng minh tráo mẫu; một chủng kháng giống nhau ở lượt bên cạnh cũng cho kết quả ấy, và mô hình cơ hội chỉ xấp xỉ điều đó.
