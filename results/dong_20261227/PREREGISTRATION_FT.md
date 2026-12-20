# Chốt trước đợt FT (đêm thứ ba mươi chín, 27/12/2026): dòng của nhóm Z ngoài, đo bằng k-mer nhiễm sắc thể trên toàn bộ gen

Viết sau khi chọn bảng bộ gen (`bang_ft.csv`) và mẫu k-mer (`mau_kmer_lt2_nst.npy`), và **trước** khi tải bất kỳ bản lắp ráp nào. Mã chấm
`code/gr1_era/part_ft.py` viết sau tệp này.

## Vì sao hỏi

Ở cohort nội bộ, bộ gen kháng mà không mang gene thuộc dòng của chủng nhạy (A3, chốt trước). Ở cohort ngoài, phép thử tương tự (đợt FN) dùng kiểu MLST,
quá thô: kết quả π bằng 0 đứng chủ yếu trên hai bộ gen Newport ST118. Phép soát độc lập và danh sách phản biện dự kiến đều chỉ đây là chỗ yếu. Đợt FT
đo dòng bằng hàng trăm nghìn k-mer của nhiễm sắc thể.

## Một bẫy phải tránh, và cách tránh

Nếu so cả bộ gen, bộ gen kháng có gene chia nhau các plasmid kháng, nên bộ gen trống allele sẽ trông "giống chủng nhạy" chỉ vì thiếu plasmid. Vì vậy
mỗi bộ gen chỉ được mô tả bằng việc có hay không có từng k-mer trong một mẫu cố định 200.000 k-mer của **nhiễm sắc thể** LT2 (NC_003197.2, không lấy
plasmid pSLT). Khác biệt giữa hai bộ gen trên mẫu này phản ánh khác biệt điểm và nội dung nhiễm sắc thể, không phản ánh plasmid.

## Điều em đã biết trước khi viết

- Kết quả đợt FN: kiểu MLST của 12 bộ gen Z, và π bằng 0 dựa chủ yếu vào Newport ST118 và Enteritidis ST11.
- Bộ gen Z Heidelberg (590.12643) có lượt đọc không phải Salmonella ở đợt FL; bản lắp ráp BV-BRC của nó có thể đến từ dữ liệu khác.
- Heidelberg chỉ có 3 bộ gen P, nên serovar ấy gần như chắc không phân biệt được.

## Đơn vị có tồn tại không

456 bộ gen ở sáu serovar: 13 bộ gen Z, 240 bộ gen Q, 203 bộ gen P (Anatum, Enteritidis, Heidelberg, Infantis, Newport, Saintpaul). Bản lắp ráp lấy từ
API công khai của BV-BRC (đã thử một bộ gen: 45 contig, 4,73 Mb).

## Định nghĩa

- **Hồ sơ** của một bộ gen: với mỗi k-mer trong mẫu 200.000, có hay không có trong các k-mer chính tắc 31 của bản lắp ráp.
- **Khoảng cách**: tỉ lệ k-mer trong mẫu mà hai hồ sơ khác nhau.
- **NNQ(g)**: số bộ gen Q trong 10 bộ gen gần g nhất, xét trong Q và P cùng serovar, bỏ chính g (Z không thuộc tập hàng xóm).
- **Serovar phân biệt được**: trung vị NNQ của bộ gen Q trừ trung vị NNQ của bộ gen P từ 3.
- **Giống chủng nhạy**: NNQ của một bộ gen Z không quá điểm giữa của hai trung vị ấy trong serovar của nó.

## Dự đoán

| mã | dự đoán | độ tin |
|---|---|---|
| FT1 | ít nhất 3 trong 6 serovar phân biệt được | 50 |
| FT2 | trong các serovar phân biệt được, ít nhất hai phần ba bộ gen Z giống chủng nhạy | 60 |
| FT3 | trung bình NNQ của 13 bộ gen Z thấp hơn trung bình NNQ của một nhóm Q rút khớp serovar (mỗi bộ gen Z một bộ Q cùng serovar) ở ít nhất 95 phần trăm của 1.000 lần rút, hạt 2026 | 45 |

**Luật rỗng:** FT1 và FT3 không phải phép thử nếu dưới 400 bộ gen có hồ sơ; FT2 không phải phép thử nếu dưới 4 bộ gen Z nằm trong serovar phân biệt
được.

**Cách đọc:** FT1 và FT2 cùng đạt thì phát hiện A3 có bản sao ở cohort ngoài với độ phân giải nhiễm sắc thể: bộ gen kháng mà không mang gene nằm giữa các
chủng nhạy, không giữa các chủng kháng. FT2 trượt trong các serovar phân biệt được thì nhóm Z ngoài giống chủng kháng, nghiêng về mất plasmid hơn là
nhầm chủng.

## Điều không được nói

- Hồ sơ trên k-mer của LT2 chỉ là một thước đo gần đúng của phát sinh loài, không phải cây phát sinh.
- Không được đổi cỡ mẫu k-mer, số hàng xóm (10), ngưỡng phân biệt (3) hay bảng bộ gen sau khi thấy kết quả.
