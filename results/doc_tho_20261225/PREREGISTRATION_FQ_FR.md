# Chốt trước đợt FQ và FR (đêm thứ ba mươi bảy, 25/12/2026)

Viết sau khi chọn bộ gen (`danh_sach_fq_fr.csv`, `ena_run_fq_fr.tsv`), sau khi dựng tập k-mer tham chiếu LT2, và **trước** khi tải bất kỳ đọc thô
nào của 64 bộ gen này. Mã chấm `code/gr1_era/part_fq_fr.py` viết sau tệp này.

## Vì sao hỏi

Đêm 36 thấy 7 trong 11 ô báo nhầm nội bộ có gene của luật ở 12 tới 44 phần trăm độ phủ một bản sao, ở ba bộ gen, và một bộ gen Kentucky có blaVIM
trong đọc thô ở 7 lần một bản sao mà bản lắp ráp không gọi. Hai câu hỏi còn treo, cả hai do phép soát độc lập nêu:

1. **Gene dưới mức một bản sao có đặc thù cho báo nhầm không**, hay ô gọi kháng đúng cũng hay như vậy? Chưa ai đo tỉ lệ nền (đối chứng dương đêm 34 chỉ
   có 19 ô, thấp nhất 0,53). Đợt **FQ** đo nó.
2. **Đó là một phần quần thể Salmonella hay DNA bị nhiễm một sinh vật khác?** Nếu mẫu lẫn một loài khác, sẽ có nhiều đọc gần như không khớp gì với bộ
   gen Salmonella. Đợt **FR** đo tỉ lệ đọc lạ ấy ở bốn bộ gen đích, so với đối chứng.

## Điều em đã biết trước khi viết

- Kết quả đêm 36 (độ phủ của các gene ở bốn bộ gen đích; metadata của bộ gen Kentucky: ST198, người, 2010, bản lắp ráp 4,84 Mb, 48 contig).
- Thử bộ đếm trên 20.000 đọc của một bộ gen nội bộ **không** thuộc danh sách này (2015AM-0169, SRR5924436): 1,79 phần trăm đọc lạ.

## Đơn vị có tồn tại không

FQ: 40 bộ gen nội bộ (151 ô gọi kháng đúng) và 20 bộ gen ngoài (39 ô), bốc ngẫu nhiên hạt 2026 trong các bộ gen chưa soi. FR: bốn bộ gen đích. Cả
64 bộ gen có lượt đọc Illumina.

## Định nghĩa

- Đếm đọc như đêm 34 và 36 (800.000 đọc đầu hoặc cả lượt; loại bộ gen dưới 50 đọc mds). Trong cùng một lượt, mỗi đọc còn được đếm số k-mer (trong 70)
  rơi vào tập k-mer chính tắc của LT2 (nhiễm sắc thể NC_003197.2 cộng plasmid pSLT NC_003277.2, 4.881.178 k-mer, tải từ NCBI).
- **Ô FQ**: ô nhãn kháng mà luật gọi kháng (nội bộ: danh mục soát trên cohort ngoài; ngoài: danh mục soát trên cohort nội bộ). Độ phủ của ô, và các mức
  **đủ**, **một phần**, **vết**, **vắng**, giữ y như đợt FO.
- **Tỉ lệ đọc lạ** của một bộ gen = số đọc có từ 0 tới 6 trong 70 k-mer trùng LT2 chia cho số đọc dùng được.
- **Đối chứng của FR**: bộ gen FQ nội bộ cho ba bộ gen đích nội bộ; bộ gen FQ ngoài cho bộ gen Kentucky.

## Dự đoán

| mã | dự đoán | độ tin |
|---|---|---|
| FQ1 | không quá 10 phần trăm ô gọi kháng đúng nằm dưới mức **đủ** | 75 |
| FQ2 | ở cohort nội bộ, tỉ lệ dưới mức đủ của ô báo nhầm (7 trên 11, đêm 36) cao hơn của ô gọi đúng: Fisher một phía p dưới 0,05 | 75 |
| FQ3 | không ô gọi kháng đúng nào ở mức **vết** hoặc **vắng** | 65 |
| FQ4 | ở cohort ngoài, tỉ lệ dưới mức đủ của ô báo nhầm (4 trên 66, đêm 36) **không** khác ô gọi đúng: Fisher hai phía p từ 0,05 | 55 |
| FR1 | cả ba bộ gen đích nội bộ có tỉ lệ đọc lạ không vượt giá trị lớn nhất của đối chứng nội bộ | 60 |
| FR2 | bộ gen Kentucky có tỉ lệ đọc lạ không vượt giá trị lớn nhất của đối chứng ngoài | 55 |
| FR3 | trung vị tỉ lệ đọc lạ của đối chứng nội bộ dưới 5 phần trăm (kiểm dụng cụ) | 80 |

**Luật rỗng:** FQ1 và FQ3 không phải phép thử nếu dưới 80 ô gọi đúng phân tích được; FQ2 nếu dưới 40 ô nội bộ; FQ4 nếu dưới 20 ô ngoài; FR1 và FR3 nếu
dưới 20 đối chứng nội bộ; FR2 nếu dưới 10 đối chứng ngoài hoặc bộ gen Kentucky không phân tích được.

**Cách đọc:** FQ1 và FQ2 cùng đạt thì gene dưới mức một bản sao là dấu hiệu riêng của báo nhầm nội bộ, không phải chuyện thường của mọi lời gọi. FR1 đạt
thì không có dấu nhiễm loài khác ở ba bộ gen ấy, nên phần quần thể mang plasmid là Salmonella (plasmid ở một phần tế bào, hoặc lẫn một chủng Salmonella
khác; FR không tách được hai cách này). FR1 trượt ở bộ gen nào thì DNA của bộ gen ấy có đọc lạ quá mức đối chứng, và nhiễm mẫu là cách đọc đứng đầu.

## Điều không được nói

- FR không phát hiện được chuyện lẫn một chủng Salmonella khác, vì đọc của chủng ấy vẫn khớp LT2.
- Không được đổi ngưỡng đọc lạ (0 tới 6 trên 70), tập đối chứng hay các mức độ phủ sau khi thấy kết quả.
