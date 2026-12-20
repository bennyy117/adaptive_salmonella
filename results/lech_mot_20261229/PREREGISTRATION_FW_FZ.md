# Tiền đăng ký đêm thứ bốn mươi mốt: khối bản ghi trượt một vị trí, kiểm bằng bản ghi chưa từng mở, và kiểm chéo bằng MLST

Viết ngày 11/12/2026, 18 giờ, **trước khi** tải bất kỳ metadata hay bản lắp ráp nào của các bản ghi BV-BRC ngoài cohort, trước khi lấy BioSample và
lượt chạy ENA của các bản ghi trong khối, và trước khi đối chiếu cột MLST với kết quả đợt FU.

## Bối cảnh và điều em đã biết

Đêm thứ bốn mươi (hậu nghiệm) thấy tám bản ghi lệch serovar trong khối số hiệu BV-BRC 590.12893 tới 590.12903 (thu năm 2012). Ở khối ấy, bộ gen của bản
ghi n giống serovar ghi của bản ghi n cộng 1 ở 7 trên 9 trường hợp có bản ghi kế tiếp trong cohort. Em đã thấy các con số sau của khối (từ `fu_da_so.csv`):

| bản ghi | serovar ghi | serovar đa số của bộ gen | số k-mer LT2 |
|---|---|---|---|
| 590.12893 | Heidelberg | Saintpaul | 193.352 (cao bất thường, có thể là bộ gen trộn) |
| 590.12895 | Enteritidis | Heidelberg | 155.677 |
| 590.12896 | Heidelberg | (không phải *S. enterica*) | 36.600 |
| 590.12899 | Enteritidis | Saintpaul | 165.818 |
| 590.12900 | Saintpaul | Enteritidis | 145.422 |
| 590.12901 | Enteritidis | Kentucky | 135.992 |
| 590.12902 | Kentucky | Heidelberg | 155.603 |
| 590.12903 | Heidelberg | Infantis | 142.185 |
| 590.12904 | Kentucky | Kentucky | 135.960 |

Các số hiệu 590.12894, 590.12897, 590.12898 không có trong cohort; em **chưa từng mở** bản ghi của chúng (không tệp nào trên máy chứa các số hiệu này).
Ngay trước khi viết tệp này, em thấy bộ gen của 590.12896 cách bộ gen của 590.12643 (bản ghi Heidelberg năm 2010, nhóm Z) chỉ 0,00019, tức hai bản ghi
mang gần như cùng một bộ gen không phải *Salmonella*; đợt FL (đêm trước) đã thấy lượt đọc của 590.12643 không có đọc *Salmonella* nào. Cột MLST của
2.518 bộ gen ngoài có sẵn trên máy (`results/seqgraph_data/external_meta.csv`) và đã được in cho vài nhóm nhỏ bộ gen ở các đợt soát cũ (ae, ak, al), nên em
không loại trừ đã từng thấy ST của một vài bản ghi lệch; nhưng chưa từng đối chiếu MLST với kết quả FU. Số BioSample và số SRA của bản ghi trong khối có
sẵn trong `results/gr1_era_20261223/fm_bvbrc_meta.csv`, em chưa xem cho khối này.

## Đợt FW: mô hình trượt một vị trí, kiểm bằng bản ghi chưa mở

Mô hình: trong khối, bộ gen gắn với bản ghi n là bộ gen của chủng mà bản ghi n cộng 1 mô tả. Cửa sổ: số hiệu 590.12870 tới 590.12930. Với mỗi số hiệu
không có trong cohort, em lấy metadata BV-BRC (tên, serovar, năm, BioSample, SRA, BioProject, MLST); nếu có bản lắp ráp, em tính hồ sơ 200.000 k-mer nhiễm
sắc thể LT2 như đợt FT và gán serovar đa số trong mười bộ gen gần nhất trong 2.518 bộ gen ngoài. Bộ gen "giống *S. enterica*" khi có ít nhất 100.000
k-mer. "Serovar bảng" là một trong tám serovar của cohort ngoài.

| Mã | Dự đoán | Tin |
|---|---|---|
| FW1 | Bộ gen của 590.12894 có serovar đa số Enteritidis (serovar ghi của 590.12895) | 50 |
| FW2 | Bộ gen của 590.12898 có serovar đa số Enteritidis (serovar ghi của 590.12899) | 50 |
| FW3 | Bản ghi 590.12894 ghi serovar Saintpaul (serovar đa số của bộ gen 590.12893) | 40 |
| FW4 | Bộ gen của 590.12897 có serovar đa số trùng serovar ghi của 590.12898 | 45 |
| FW5 | Trong cửa sổ, ngoài đoạn 590.12892 tới 590.12904, các bản ghi ngoài cohort có bộ gen giống *S. enterica* và serovar bảng khớp serovar ghi của chính chúng ở ít nhất 80 phần trăm | 70 |

Quy tắc rỗng: dự đoán nào cần một bản ghi không tồn tại, không có bản lắp ráp, bộ gen không giống *S. enterica*, hoặc (với FW4, FW5) serovar ghi không thuộc
bảng, thì là **không phải phép thử**. FW5 cần ít nhất năm bản ghi đủ điều kiện, nếu không cũng là không phải phép thử.

Quy tắc đọc: nếu ít nhất hai trong FW1 tới FW4 đạt, mô hình trượt một vị trí được ủng hộ bằng bản ghi chưa từng mở; em sẽ tính xác suất ngẫu nhiên của
từng dự đoán đạt bằng tần số serovar được dự đoán trong các bản ghi của cửa sổ (trừ chính bản ghi đích), và nhân lại. Nếu không dự đoán nào đạt trong số
dự đoán là phép thử, mô hình chuỗi liền theo số hiệu BV-BRC bị bác, và khối chỉ còn là một cụm bản ghi lệch chưa rõ cơ chế.

## Đợt FX: MLST, một cách định type chuẩn, có đồng ý với phép gọi k-mer không

ST lấy từ cột `mlst` (dạng `MLST.Salmonella_enterica.N`). Với mỗi bộ gen g, ST "phân giải được" khi ít nhất ba bộ gen khác trong 2.518 có cùng ST và ít
nhất 70 phần trăm số ấy mang cùng một serovar ghi S*. g "lệch MLST" khi S* khác serovar ghi của g, "khớp MLST" khi bằng. Còn lại là chưa phân giải.

| Mã | Dự đoán | Tin |
|---|---|---|
| FX1 | Trong 26 bản ghi lệch theo quy tắc đã chốt của FU, ít nhất 70 phần trăm số phân giải được là lệch MLST | 65 |
| FX2 | Trong các bản ghi không lệch theo FU, nhiều nhất 2 phần trăm số phân giải được là lệch MLST | 70 |
| FX3 | Trong 36 bản ghi lệch theo quy tắc đa số (hậu nghiệm), ít nhất 70 phần trăm số phân giải được là lệch MLST | 60 |
| FX4 | Bản ghi lệch MLST hay gặp hơn ở bộ gen có ô sai của luật so với phần còn lại (Fisher một phía, p dưới 0,05) | 55 |

Quy tắc rỗng: FX1 hoặc FX3 cần ít nhất mười bản ghi phân giải được; FX2 cần ít nhất 1.000.

## Đợt FY: chuỗi metadata của khối

Với tám bản ghi lệch trong khối, em lấy BioSample ở NCBI (thuộc tính serovar, tên chủng) và báo cáo lượt chạy ENA của số SRA ghi trong bản ghi (mẫu của
lượt chạy, tên thư viện, bí danh).

| Mã | Dự đoán | Tin |
|---|---|---|
| FY1 | Mọi bản ghi trong khối có số SRA thì lượt chạy ấy thuộc đúng BioSample ghi trong bản ghi (theo ENA) | 70 |
| FY2 | Mọi bản ghi trong khối có thuộc tính serovar ở BioSample thì serovar ấy trùng serovar ghi ở BV-BRC | 75 |
| FY3 | 590.12643 và 590.12896 ghi cùng một số SRA hoặc cùng một BioSample | 30 |

Quy tắc rỗng: FY1 và FY2 cần ít nhất bốn bản ghi có trường tương ứng; FY3 cần cả hai bản ghi có số SRA hoặc BioSample.

## Đợt FZ: bộ gen không phải *Salmonella* của 590.12643 và 590.12896 là gì

Em lấy hai trình tự tham chiếu từ NCBI: *E. coli* K-12 MG1655 (NC_000913.3) và *E. coli* ATCC 25922 (chủng kiểm chuẩn của kháng sinh đồ vi pha loãng;
số GenBank sẽ được xác nhận bằng tên bản ghi trước khi dùng). Độ chứa = tỉ lệ k-mer 31 của tham chiếu có mặt trong bản lắp ráp.

| Mã | Dự đoán | Tin |
|---|---|---|
| FZ1 | Cả hai bản lắp ráp chứa ít nhất 40 phần trăm k-mer của ít nhất một trong hai tham chiếu *E. coli* (tức là *E. coli*) | 55 |
| FZ2 | Cả hai chứa ít nhất 95 phần trăm k-mer của ATCC 25922 và nhiều hơn so với K-12 (tức là chủng kiểm chuẩn) | 25 |

Quy tắc rỗng: nếu không lấy được bản lắp ráp hoặc tham chiếu, đợt FZ không phải phép thử.

## Điều không được nói

Không một kết quả nào ở đây chứng minh nhầm mẫu ở phòng thí nghiệm; mọi suy luận về nơi xảy ra lỗi (người nộp, cơ sở dữ liệu, phòng thí nghiệm) chỉ là
suy luận từ metadata công khai. Bộ gen lệch serovar không được gọi là nhầm mẫu nếu không có bằng chứng thêm. FZ2 đạt cũng chỉ nói DNA giải trình tự là của
một chủng kiểm chuẩn phổ biến, không nói được nó lẫn vào ở bước nào.
