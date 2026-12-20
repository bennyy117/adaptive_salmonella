# Đêm thứ bốn mươi (28/12/2026): bản ghi có bộ gen lệch serovar mang ô sai dày gấp bảy, và một cặp bản ghi bị tráo bộ gen

Chốt trước: `PREREGISTRATION_FU_FV.md`, viết xong trước khi tải 2.062 bản lắp ráp còn lại và trước khi đếm lại đọc thô của nhóm A. **5 dự đoán, 5 phép
thử thật, 1 sai**; độ tin trung bình 63,0 phần trăm.

## Kết quả chính, một đoạn

Trên cả 2.518 bộ gen ngoài, **26 bản ghi (1,0 phần trăm) có bộ gen không khớp serovar ghi trong bản ghi** theo quy tắc đã chốt. Ở 83 bộ gen có ô sai của
luật, tỉ lệ ấy là **5 trên 83, so với 21 trên 2.435** ở phần còn lại (tỉ số chênh 7,4, p 0,0013); bỏ 13 bộ gen Z, phép thử mù vẫn đạt (3 trên 70, tỉ số
chênh 5,2, p 0,028). Nghĩa là một dấu nhầm mẫu hoàn toàn độc lập với kiểu hình, serovar của chính bộ gen, đi cùng ô sai. Phép soi hậu nghiệm còn tìm thấy
**một cặp bản ghi đứng cạnh nhau bị tráo bộ gen**: 590.12899 ghi Enteritidis nhưng bộ gen là Saintpaul mang blaTEM-1 và tet(A), kiểu hình nhạy, thành hai
ô báo nhầm; 590.12900 ghi Saintpaul nhưng bộ gen là Enteritidis trống gene, kiểu hình kháng AMP và TET, thành hai ô bỏ sót. Một lần tráo sinh ra bốn ô sai
ở cả hai chiều.

## Đợt FU

- **FU1 đạt** (tin 55, không mù một phần vì em biết trước ba bộ gen): 5 trên 83 so với 21 trên 2.435, p 0,0013.
- **FU2 đạt** (tin 35, mù): bỏ nhóm Z, 3 trên 70 so với 21 trên 2.435, p 0,028.
- **FU3 đạt** (tin 65): 26 trên 2.518 bản ghi lệch (1,03 phần trăm).

**Hậu nghiệm, quy tắc đa số** (`part_fu_da_so_console.txt`). Quy tắc đã chốt (khoảng cách tới bộ gen cùng serovar gần nhất trên 0,05) bị che khi hai bản ghi
cùng lệch đứng cạnh nhau, ví dụ 590.12900 được một bản ghi "Saintpaul" khác cũng là Enteritidis che đi. Dùng serovar chiếm đa số trong 10 bộ gen gần nhất:
36 bản ghi lệch; **11 trên 83** bộ gen có ô sai so với 25 trên 2.435 (tỉ số chênh 14,7); **27 trên 125 ô sai ngoài** nằm ở bản ghi lệch, gồm 20 ô báo nhầm và
7 ô bỏ sót. Vậy một phần báo nhầm ngoài cũng là chuyện nhầm mẫu, không chỉ chuyện danh mục.

Các ca đáng ghi:

| bản ghi | ghi là | bộ gen giống | ô sai |
|---|---|---|---|
| 590.12899 | Enteritidis | Saintpaul, mang blaTEM-1, tet(A) | 2 báo nhầm |
| 590.12900 | Saintpaul | Enteritidis, trống gene | 2 bỏ sót |
| 590.12893 | Heidelberg | Saintpaul, mang blaCMY-2, sul2, tet(A) | 5 báo nhầm |
| 590.14913 | Saintpaul | Newport | 2 bỏ sót, 1 báo nhầm |
| 590.14659 | Enteritidis | Saintpaul (cũng là ca gene dưới một bản sao của đêm 36) | 2 báo nhầm |
| 590.13676 | Saintpaul | gần Montevideo nhất, nhưng xa mọi bộ gen | 1 bỏ sót |
| 590.12643 | Heidelberg | không giống Salmonella enterica | 2 bỏ sót |

## Đợt FV: nhóm A có phải Typhimurium không

- **FV1 trượt** (tin 75): chỉ 8 trên 16 bộ gen nhóm A nằm trong khoảng độ khớp LT2 của 120 đối chứng; 8 bộ còn lại khớp LT2 **cao hơn** mọi đối chứng (0,960
  tới 0,973 so với lớn nhất 0,957). Em chọn đối chứng sai: đối chứng là bộ gen kháng, mang plasmid và đảo gene không có trong LT2, nên khớp thấp hơn bộ gen
  trống gene. Không bộ gen nhóm A nào nằm **dưới** khoảng đối chứng (thấp nhất 0,840, 2019AM-3554), nên không có dấu bộ gen nào không phải Typhimurium.
- **FV2 đạt** (tin 85): đọc lạ lớn nhất của nhóm A là 0,075, so với 0,427 của đối chứng.

## Điều em phải khai

- Em tải thêm 2.062 bản lắp ráp qua API BV-BRC, chỉ lưu hồ sơ k-mer.
- Quy tắc đa số là hậu nghiệm, em nghĩ ra sau khi thấy quy tắc đã chốt bỏ sót 590.12900.
- Ca tráo bộ gen là suy luận từ bộ gen và bản ghi; em chưa có xác nhận của phòng thí nghiệm.

## Em đoán sai ở đâu

- **FV1:** chọn đối chứng là bộ gen kháng cho một thước đo nhạy với plasmid.

## Hậu nghiệm thêm: một khối bản ghi bị lệch một vị trí

Các bản ghi lệch serovar **dồn thành chuỗi số hiệu BV-BRC** (`part_fu_lo_console.txt`): 30 cặp bản ghi lệch cách nhau không quá 10 số hiệu, so với trung bình
1,93 khi bốc ngẫu nhiên (không lần nào trong 2.000 lần chạm 30). Gần hết dồn vào **khối 590.12893 tới 590.12903** (thu năm 2012): tám bản ghi lệch trong mười
một số hiệu. Ở khối ấy (`part_fu_lech_mot_console.txt`), bộ gen của bản ghi n giống serovar ghi của chính nó ở 3 trên 9 trường hợp, nhưng giống serovar ghi
của **bản ghi n cộng 1** ở **7 trên 9**: bộ gen và bản ghi có vẻ đã bị lệch nhau một vị trí trên cả một đoạn. Cặp tráo 590.12899 và 590.12900 nằm trong khối
ấy. Kiểu hình không giúp phân định ở đây (50 trên 54 ô khớp ở cả hai cách ghép), vì phần lớn bản ghi trong khối nhạy với mọi thuốc. Đây là hình ảnh của
cohort ngoài giống hệt chuỗi số mẫu ở cohort nội bộ: lỗi theo lô trong việc ghép bộ gen với bản ghi.

## Tính lại độc lập

`code/gr1_catalog/verify.py` nay chạy **1.032 phép kiểm** và in `TAT CA KHOP` (`verify_console.txt`). Các con số hậu nghiệm (quy tắc đa số,
khối lệch một vị trí) nằm trong các console riêng, chưa vào verify.

## Đính chính sau phép soát bản thảo lần ba

Chữ "bị tráo bộ gen" ở tiêu đề và đoạn chính là **suy luận hậu nghiệm** từ bộ gen và bản ghi, chưa có xác nhận phòng thí nghiệm; nên đọc là "có vẻ đã bị
tráo", và khối lệch một vị trí cũng giải thích được cặp này. FU1 không mù hoàn toàn (ba trong năm bộ gen đã biết trước khi viết phép thử); FU2 là phép
mù. Con số 14 trên 443 của đêm thứ ba mươi chín là ở bảng 456 bộ gen; trên cả 2.518 bộ gen, tỉ lệ lệch là 1,0 phần trăm. Chữ cũ ở trên giữ nguyên.

## Đính chính đêm thứ bốn mươi mốt

Tiêu chí "dưới 100.000 k-mer: không giống *S. enterica*" đo khoảng cách tới **phân loài enterica**: các bộ gen ấy là phân loài IIIa. "Khối trượt một vị
trí" nay đã được xác định: 13 lượt chạy liền nhau bị xoay một vị trí (13 trên 13), và cặp "tráo" 590.12899, 590.12900 là một phần của phép xoay ấy,
không phải một cặp tráo riêng (`lech_mot_20261229/SUMMARY_VI.md`).
