# Chốt trước đợt FU và FV (đêm thứ bốn mươi, 28/12/2026): bản ghi lệch serovar có đi cùng ô sai không, và nhóm A có phải Typhimurium không

Viết trước khi tải 2.062 bản lắp ráp ngoài còn lại (FU) và trước khi đếm lại đọc thô của 16 bộ gen nhóm A với tham chiếu LT2 (FV). Mã chấm
`code/gr1_era/part_fu_fv.py` viết sau tệp này.

## Vì sao hỏi

Nếu phần dư của luật đến từ việc nhầm mẫu, thì ở những bản ghi mà bộ gen **không khớp** serovar ghi trong bản ghi, ô sai phải dày hơn: một bản ghi nhầm
serovar là dấu vết trực tiếp của một canh cấy khác được giải trình tự. Đêm 39 thấy chừng 3 phần trăm bản ghi thường lệch serovar, và 2 trên 13 bộ gen Z;
đợt FU hỏi câu ấy trên toàn cohort ngoài. Ở cohort nội bộ mọi bản ghi đều là Typhimurium; đợt FV hỏi 16 bộ gen nhóm A (trống họ gene, bị bỏ sót) có thật
là Typhimurium ở mức đọc thô không.

## Điều em đã biết trước khi viết

- Từ đêm 39 (bảng 456 bộ gen): 590.12900 và 590.13676 (đều Z, đều có ô bỏ sót) nằm xa mọi bộ gen Saintpaul; 590.12643 (Z, Heidelberg) và 590.12896 (P,
  Heidelberg) chỉ có chừng 36.600 trên 200.000 k-mer LT2; 14 trên 443 bộ gen Q và P lệch serovar. Tức em biết trước 3 bộ gen có ô sai là lệch, nên phép
  thử FU1 trên mọi bộ gen có ô sai **không mù** một phần; phép thử FU2 bỏ 13 bộ gen Z thì mù.
- Từ phép thử dụng cụ của đêm 37: 2015AM-0169 (một bộ gen nhóm A) có 1,79 phần trăm đọc lạ trên 20.000 đọc đầu.
- Từ đợt A3 (06/12): các bộ gen kháng trống gene nằm trong các cụm accessory của cohort Typhimurium, một bộ ở cụm nhỏ 2 bộ gen.

## Đơn vị có tồn tại không

FU: 2.518 bộ gen ngoài (456 đã có hồ sơ, 2.062 sẽ tải từ BV-BRC); 83 bộ gen có ít nhất một ô sai của luật (125 ô sai). FV: 16 bộ gen nhóm A có lượt đọc;
120 đối chứng nội bộ gọi đúng (đợt FQ và FS) đã có biểu đồ khớp LT2.

## Định nghĩa

- **Hồ sơ, khoảng cách**: như đợt FT (200.000 k-mer nhiễm sắc thể LT2, tỉ lệ k-mer khác nhau).
- **Bản ghi lệch serovar (FU)**: bộ gen cách bộ gen gần nhất **cùng serovar ghi trong bản ghi** (trừ chính nó) hơn 0,05, **hoặc** có dưới 100.000 trên
  200.000 k-mer LT2 (không giống Salmonella enterica).
- **Bộ gen có ô sai**: có ít nhất một ô bỏ sót hoặc báo nhầm trên bảy thuốc chính, danh mục soát trên cohort nội bộ.
- **Độ khớp LT2 (FV)**: trung bình, trên mọi đọc dùng được, của tỉ lệ k-mer trong 70 trùng tập k-mer LT2 (nhiễm sắc thể cộng pSLT, như đợt FR).

## Dự đoán

| mã | dự đoán | độ tin |
|---|---|---|
| FU1 | trên mọi bộ gen, bản ghi lệch serovar dày hơn ở bộ gen có ô sai: Fisher một phía p dưới 0,05 (không mù một phần) | 55 |
| FU2 | bỏ 13 bộ gen Z, bản ghi lệch serovar vẫn dày hơn ở bộ gen có ô sai: Fisher một phía p dưới 0,05 | 35 |
| FU3 | tỉ lệ bản ghi lệch serovar trên cả cohort ngoài nằm trong khoảng 1 tới 6 phần trăm | 65 |
| FV1 | cả 16 bộ gen nhóm A có độ khớp LT2 nằm trong khoảng nhỏ nhất tới lớn nhất của 120 đối chứng nội bộ | 75 |
| FV2 | không bộ gen nhóm A nào có tỉ lệ đọc lạ vượt giá trị lớn nhất của đối chứng nội bộ | 85 |

**Luật rỗng:** FU1, FU2, FU3 không phải phép thử nếu dưới 2.400 bộ gen có hồ sơ; FV1, FV2 nếu dưới 14 bộ gen nhóm A hoặc dưới 100 đối chứng phân tích được.

**Cách đọc:** FU2 đạt thì bản ghi lệch serovar, một dấu nhầm mẫu độc lập với kiểu hình, đi cùng ô sai ngay cả ngoài nhóm Z. FV1 trượt ở bộ gen nào thì DNA
đem giải trình tự của bộ gen ấy không phải Typhimurium, tức một ca nhầm mẫu cụ thể ở cohort nội bộ.

## Điều không được nói

- Không được nói bản ghi lệch serovar nào cũng là nhầm mẫu; có thể là ghi serovar sai trong khi canh cấy vẫn đúng.
- Không được đổi ngưỡng 0,05, ngưỡng 100.000 k-mer hay tập đối chứng sau khi thấy kết quả.
