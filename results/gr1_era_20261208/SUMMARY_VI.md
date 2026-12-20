> **Đính chính thứ hai của đêm thứ hai mươi: đợt CR là tái phát hiện.** `gr1_newgap_20261206/SUMMARY_VI.md` mục 9 (06/12) đã so một bảng tra MIC theo
> tổ hợp allele (học từ tập huấn luyện) với GCN hồi quy trên đúng 234 bộ gen tập kiểm: essential agreement trung bình 0,980 so với 0,780, và GCN còn **dưới
> mức sàn hằng số** 0,884. **CR1 và CR2 chuyển thành không phải phép thử mới**; CR3 (độ nén của dự đoán) vẫn là phép thử. Cùng tệp ấy, mục 7: một luật tra cột
> Resistance Determinants của NARMS đạt F1 trung bình 0,9581 trên 234 bộ gen tập kiểm, so với 0,8543 của mô hình gene set tốt nhất.

> **Đính chính đêm thứ hai mươi (08/12/2026): các mục về GCN của GR1 đã không đọc thí nghiệm tháng 11.** Các mục đợt BV, BW, BZ, CD và dòng
> tham chiếu 0,397 ở đợt CH viết về GCN của GR1 mà không đọc các thư mục tháng 11 trong `results/gr1_gcn/`. Thí nghiệm `readout_20261114` đã cho
> thấy bản đã công bố có **đầu ra sụp**: 36 tới 41 trên 64 đơn vị ẩn của đầu phân loại chết trên toàn cohort, và trần xác suất của AXO, CHL, FOX
> dưới 0,5, nên ba mô hình ấy không gọi kháng được bộ gen nào. Chỉ thêm chuẩn hóa vector readout (256 tham số) thì diện tích ROC tập kiểm, đánh giá
> một lượt, lên 0,8937, 0,9003, 0,9435, 0,9163, 0,8305, trung bình **0,8969**; ở hai readout khác của cùng thí nghiệm (ba moment, có trọng số), bỏ toàn bộ cạnh chỉ làm AP validation giảm 0,013. Hồi quy logistic trên
> hiện diện 810 protein, cùng split, đã có diện tích ROC tập kiểm trung bình 0,8925 (`readout_20261114/presence_baseline.csv`, không nằm trong bản
> tóm tắt nào). Em không sửa số ở các mục dưới. Những câu đúng:
>
> 1. Mọi câu "GCN của GR1 xếp ngang năm con số tóm tắt đồ thị, kém bảng tra dòng, xếp ngược trong dòng" là câu về **bản đã công bố, với đầu ra đã
>    sụp**, không phải về kiến trúc. Bản chuẩn hóa hơn bảng tra dòng (0,872) và hơn L1 trên nút có định danh (0,886) ở trung bình, và xếp đúng trong
>    dòng: **0,661**, so với 0,397 (đợt CN đêm nay).
> 2. **BW1, BW2, BW3, BW4 không phải phép thử mới** (BW1 thêm sau phản biện độc lập trong đêm). Bảy con số tóm tắt đồ thị (`input_probe_20261107`, CV trong
>    tập huấn luyện, diện tích ROC trung bình 0,822), mô hình chỉ dòng (`lineage_20261116`, CV gộp), hồi quy trên hiện diện protein, và một mô hình trên gene
>    accessory cùng split (0,9607, `geneset_20261115`; bản tuyến tính `LR_18125` 0,957) đã có trên đĩa và đã trả lời **về thực chất** bốn câu ấy, phần lớn bằng
>    một giao thức khác. Chúng vẫn đạt, nhưng chuyển khỏi tổng phép thử thật. Các dự đoán BZ, CD vẫn là phép thử thật, nhưng về bản đã sụp.
> 3. Phát hiện của đợt BW về **nội dung đồ thị** đứng nguyên: không gene kháng thu nhận nào là nút (điều này cũng đã có ở
>    `lineage_20261116/SUMMARY_VI.md`, kết luận Bốn, và `full_catalog_20261107`). Đợt BV (ở ngân sách của luật, GCN bỏ sót 59 trên
>    103) đứng nguyên như một câu về bản đã công bố.
> 4. Bài học phương pháp: quy tắc "tìm trên đĩa trước khi chốt trước, kể cả thư mục chưa đọc" có từ đêm thứ mười bốn, vậy mà em bỏ sót cả nhánh
>    `results/gr1_gcn/` của tháng 11 suốt năm đêm.

> **Đính chính đêm thứ mười bảy (08/12/2026): GCN là của GR1, không phải của bài báo.** Các mục đợt BV và BW
> gọi mô hình là "GCN của bài báo". Sai. Theo chính `results/gr1_gcn/SUMMARY_VI.md`, đó là **kiến trúc GCN của
> GR1** chuyển sang dữ liệu Salmonella của bài báo; bài báo chỉ cung cấp dữ liệu (ma trận accessory và nhãn). Ở
> bản GR1 gốc (Klebsiella), nút là protein đã lọc AMR và VFDB; với dữ liệu Salmonella, bước lọc ấy không làm được,
> nên đồ thị là đồ thị con STRING suy từ gene hiện diện. Vì thế hai phát hiện của đợt BW phải tách ra: (1) **không
> có gene kháng thu nhận nào trong đồ thị** là hệ quả của cách chuyển sang Salmonella (bộ protein tham chiếu STRING
> của LT2 không chứa gene plasmid), không phải của thiết kế GR1; (2) **nút không có định danh** (chỉ bậc, điểm
> STRING, độ dài) là thiết kế của GR1. Mọi con số của đợt BV và BW giữ nguyên; chúng nói về GCN của GR1 trên dữ
> liệu Salmonella. Bản Klebsiella không được kiểm ở đây.

> **Đính chính đêm thứ mười bốn (08/12/2026), sau khi đọc bản kiểm toán nhóm ngưỡng bị bỏ quên.** Nhóm
> kiểm toán các đợt W, Y, Z, AA **đã chạy** ở đêm thứ năm; `KIEM_TOAN_VI.md` ghi nhầm là không. Mọi con
> số đầu đề của mục 13, 14, 15 và của đợt Z tái lập đúng tới từng ô, bằng mã của kiểm toán viên và bằng
> đường thứ ba của em (`code/gr1_audit/xac_minh_bq.py`). Chi tiết ở mục đợt BQ cuối tệp. Em **không** sửa
> số ở các mục dưới. Những câu đúng:
>
> 1. **Mục 13, X2 có lỗi mã.** Hàm `nn()` của `part_w4.py` bỏ **cả nhóm** bộ gen bị bỏ sót khỏi đám mây
>    tham chiếu, nên mỗi ca bỏ sót chỉ được đo tới các ca bắt được và ngược lại. Chỉ bỏ chính nó thì tỉ
>    số là **2,22** ở thời kỳ cũ và 2,42 ở thời kỳ mới, không phải 0,79: ca bị bỏ sót **cô lập cả trong
>    chính thời kỳ của nó**. X2 chấm lại là **trượt**; câu "cô lập là so với tập huấn luyện, không phải
>    cô lập tự thân" rút lại.
> 2. **Mục 13, W.** Tỉ số 0,74 đứng vững (dưới 1 ở 2.000 trên 2.000 lần rút cắt cỡ). Nhưng mức phạt là
>    một **hiệu**, và đo theo hiệu thì khi rút bộ gen cùng thời kỳ khỏi tập huấn luyện, láng giềng kháng
>    gần nhất của ô kháng thời kỳ cũ xa thêm **+0,062**, của thời kỳ mới chỉ **+0,030**. "Giả thuyết phủ
>    sóng đã chết" chỉ đúng ở dạng mức tuyệt đối. Nó vẫn không giải thích được bất đối xứng, nhưng vì một
>    lý do khác: ở chỗ cắt bằng nhau, mức phạt của L2 gần đối xứng (+0,0295 và +0,0256).
> 3. **Mục 14, "75 phần trăm là chỗ cắt"** phụ thuộc cách so: 77 phần trăm nếu khớp ngân sách gọi kháng,
>    73 nếu cùng cắt ở phân vị, **48** nếu giữ số báo nhầm bằng nhau, **40** nếu đếm tổng lỗi. Bootstrap
>    theo bộ gen cho khoảng 30 tới 103 phần trăm.
> 4. **Mục 14, chiều bất đối xứng** của L2 ở C bằng 1 là một **cuộc đổi**: chiều kiểm thời kỳ cũ thua
>    46,6 ô bỏ sót và được 6 ô báo nhầm, chiều kiểm thời kỳ mới thua 43,5 ô báo nhầm; đếm tổng lỗi thì hai
>    chiều thua **+40,6** và **+46,2** ô (10 hạt). Chỉ đúng với L2 quanh C bằng 1 tới 3 (lưới đợt AY): với
>    L1, tổng lỗi thua 45 tới 51 ô ở chiều xuôi thời gian và gần 0 ở chiều ngược.
> 5. **Mục 15, "biết tỉ lệ thật thì mức phạt biến mất" so hai chỗ cắt khác nhau.** +0,0073 lấy nhánh
>    ngẫu nhiên từ một lần rút thứ hai (0,1380); với lần rút của mục 14 là −0,0024, trung bình 10 hạt
>    −0,0058. Cho nhánh ngẫu nhiên **cùng** chỗ cắt thì còn **+0,0295** ở thời kỳ cũ và +0,0256 ở thời kỳ
>    mới, không hạt nào dưới 0. Câu đúng: cắt ở phân vị xóa chừng ba phần tư mức phạt, không xóa hết.
> 6. **Mục 15, "đừng cố đoán tỉ lệ từ chính dữ liệu"** chỉ đúng với EM trên điểm thô. Hiệu chỉnh Platt
>    trên dự đoán CV bên trong thời kỳ huấn luyện rồi mới chạy EM thì sai số tỉ lệ còn 0,011 và lấy lại
>    **76 phần trăm** phần mà tỉ lệ thật lấy lại (BBSE 59 phần trăm). Giá: ở chiều tỉ lệ giảm, báo nhầm
>    87 lên 171. Đợt BS cho thấy giá ấy có ở mọi cấu hình đã thử.
> 7. **Đợt Z, "L1 hơn L2 cả khi L2 được chỗ cắt tốt nhất"** đứng ở AP (+0,059, khoảng 0,029 tới 0,108)
>    và ở báo nhầm (ít hơn 26 ô), nhưng chỉ tính bỏ sót thì nằm trong nhiễu (−0,018, khoảng −0,055 tới
>    +0,014).
> 8. **Hội tụ.** Mọi mô hình lbfgs từ đợt P tới AA dừng sau 20 tới 61 vòng ở `tol` mặc định, điểm từng bộ
>    gen lệch tới 0,42 so với nghiệm hội tụ; số ô gộp đổi nhiều nhất 3 ô mỗi thời kỳ (109 thành 112, 84
>    thành 85), không kết luận nào đổi. Các đợt từ AY trở đi dùng liblinear.

> **Đính chính đêm thứ năm (08/12/2026), sau một đợt kiểm toán độc lập.** Mọi con số của tệp này
> tái lập đúng bằng mã mới viết từ dữ liệu thô; cái sai là cách đọc. Bảng đầy đủ ở
> `results/gr1_audit_20261208/KIEM_TOAN_VI.md`. Em **không** sửa số ở các mục dưới. Những câu đúng:
>
> 1. **Mục 18, đợt AG:** 0,2109 là **đổi nguồn nộp**, không phải thời kỳ. Nửa muộn của Anatum là
>    một lô Oceania đo bằng agar dilution (đợt AQ, cuối tệp). Bỏ 265 bộ gen Oceania rồi chia lại
>    đúng như cũ: **0,0850** gộp, 0,1222 ở chiều khó, ngang 0,116 của nội bộ; ngưỡng thần vẫn xóa
>    gần hết. Rút "gần gấp đôi nội bộ" và "cohort của ta là ca nhẹ". Lô 128 bộ gen Anatum năm 2016
>    kháng tetracycline **0 trên 128**, không phải 0,77 phần trăm; "143 trên 146" là 142.
> 2. **Mục AI:** chỗ tụt **không** nằm trọn ở recall từ 0,9. Bảng của chính mục ấy ghi khoảng cách
>    0,0262 ở recall 0,70 và 0,0417 ở 0,80; tách AP theo dải thì chừng 37 phần trăm ở trên 0,9. Luật
>    đứng ở recall 0,93 và mô hình khớp ngân sách ở 0,84 tới 0,90, tức đúng vùng vận hành. Câu "55
>    phần trăm là xếp hạng" vô nghĩa ở thiết kế này: ba nhánh chấm trên cùng tập ô, nên toàn bộ chỗ
>    tụt AP là xếp hạng. Khuyến nghị L1 vẫn đứng.
> 3. **Mục 20, đợt AC:** "vài chục nhãn của nơi triển khai là đủ" chưa từng được thử: ngưỡng chọn
>    trên một nửa tập kiểm, 207 tới 227 bộ gen mỗi thuốc. Với 20 tới 50 bộ gen, cách chọn ấy tệ hơn
>    ngưỡng 0,5 ở phần lớn lần rút, và với L1 thì tệ hơn ở mọi cỡ. "Hai phần ba là cỡ dữ liệu" chỉ
>    đúng trên 10 hạt; trên 100 hạt thì chừng một nửa.
> 4. **Mục 17, đợt AD:** "G3 mất AP ít hơn hồi quy logistic" so hai thiết kế khác nhau; đặt cùng
>    thiết kế thì G3 mất ít nhất bằng.
> 5. **Mục 19, đợt AF:** "L1 tệ hơn L2 19 ô trên 30 cột họ gene" là **một ô** (AMP Infantis, một họ
>    chỉ một bộ gen huấn luyện mang); ở ngưỡng 0,5 thì L1 ít bỏ sót hơn L2 31 ô.
> 6. **Mục AJ:** Spearman âm 0,7645 chỉ đúng với L2 ở C bằng 1 (L1 trên cùng ô: âm 0,14); "nổ đúng 2
>    trên 24 ô" dựa vào một bộ lọc đọc nhãn tập kiểm (không lọc: 16 trên 45 ô); AJ1, AJ2, AJ3, AJ6
>    suy được bằng số học từ một tệp có trước khi chốt.
> 7. **Đợt AP (cuối tệp):** bỏ 20 bộ gen nghi khỏi tập huấn luyện thì mô hình L1 ở ngân sách bằng
>    luật bỏ sót **47** ô sạch chứ không phải 61. Một phần mức phạt thời kỳ là nhãn nhiễu dồn vào
>    2015 và 2016.

> **Đính chính thứ hai, viết sau đợt AC:** mục 14 và deck 60 gọi **+0,0291** là "phần thật còn
> lại, chưa giải thích được" sau khi cho một ngưỡng thần. Đó là **nói quá**, và lỗi ở phép so của
> em: em đem nhánh vượt thời kỳ (713 bộ gen huấn luyện) so với nhánh ngẫu nhiên **đủ cỡ** (khoảng
> 933 bộ gen), trong khi đợt P đã có sẵn một nhánh **cắt cỡ** để tách phần do ít dữ liệu. So với
> nhánh cắt cỡ, khoảng cách còn **+0,0099 [−0,0034; +0,0242]**, có chứa số không, và với L1 thì còn
> **−0,0010**. Theo lệ của dự án em **không** sửa số ở mục 14; **mục 20** là chỗ có con số đúng.
> Câu đúng: 75 phần trăm là chỗ cắt, 16 phần trăm nữa là cỡ tập huấn luyện, phần còn lại không
> đo được.
>
> **Và một chỗ nói hẹp lại, viết sau đợt AD và AG:** cơ chế của mục 14, "mô hình mang theo tỉ lệ
> kháng nó được huấn luyện", chỉ thay thế được **một nửa**. Tập gene G3 (mục 17) gọi kháng hụt ở
> **cả hai** chiều, nên nó chỉ là một mô hình dè dặt. Ngoài cohort (mục 18) tỉ lệ nó gọi lại gần
> tỉ lệ của thời kỳ **kiểm** hơn, ở 17 trên 24 ô. Điều thay thế được là **kết quả**, không phải cơ
> chế: ngưỡng 0,5 đặt sai, và sửa chỗ cắt lấy lại gần hết (96 phần trăm ở G3, 98 phần trăm ngoài
> cohort).

> **Đính chính của chính đêm nay, viết sau đợt S:** bản đầu của tệp này lấy **+0,1732** làm con số
> đầu đề. Đó là trung bình **không trọng số** của bảy tỉ lệ bỏ sót theo thuốc, lấy từ **một** lần
> chia phần, trong khi bảng ngay dưới nó lại báo số ô gộp. Hai thống kê khác nhau, và em đã trộn
> chúng. Chạy lại nhánh ngẫu nhiên với **10 hạt** chia phần khác nhau (`part_s.py`), khoảng cách ở
> thời kỳ cũ là **+0,1150 gộp theo ca kháng** (10 hạt từ +0,0969 tới +0,1259) và **+0,1610 trung
> bình theo thuốc** (từ +0,1298 tới +0,1811). Theo lệ của dự án, em **không** sửa các con số ở mục
> 2 tới mục 7: chúng giữ nguyên như đã viết, và **mục 8** là chỗ có con số đúng. Kết luận không
> đổi, nhưng con số đầu đề đúng là **+0,115**, không phải +0,173.

# Tóm tắt đợt P, đêm 08/12/2026: chia theo thời kỳ thay vì chia ngẫu nhiên

Chốt trước: `PREREGISTRATION.md` trong thư mục này. Mã: `code/gr1_era/`.
Phần P6 làm sau khi đã thấy P1 tới P5, ghi rõ ở mục 5.

## Câu một dòng

Chia theo thời kỳ **có** làm hỏng kết quả, nhưng mức hỏng phụ thuộc hoàn toàn vào không gian đặc
trưng: mô hình 4.073 cột accessory mất gần một nửa độ nhạy khi phải vượt ranh giới thời kỳ, mô hình
30 cột họ gene gần như không suy chuyển, và luật tra gene thì không bị gì vì nó không huấn luyện.
Trong ba mốc đó, luật vẫn tốt nhất ở **cả hai** thời kỳ.

## 1. Thiết lập

1.167 bộ gen Typhimurium: **454** phân lập năm 2015 hoặc 2016, **713** từ 2017 tới 2022. Trên cùng
một tập kiểm là một thời kỳ, đo bốn nhánh:

- `ngẫu nhiên`: dự đoán lấy từ CV 5 phần trên toàn bộ 1.167 bộ gen, nên tập huấn luyện có cả bộ gen
  cùng thời kỳ với tập kiểm. Đây là cách chia mà mọi con số nội bộ của dự án đang dùng.
- `ngẫu nhiên cắt cỡ`: y hệt, nhưng tập huấn luyện bị cắt xuống đúng cỡ của thời kỳ kia, để tách
  phần "tệ hơn vì ít dữ liệu" khỏi phần "tệ hơn vì khác thời kỳ".
- `khác thời kỳ`: huấn luyện **chỉ** trên thời kỳ kia.
- `luật`: luật tra gene, danh mục đã sửa của 08/12, không huấn luyện gì.

## 2. Kết quả chính

Tỉ lệ bỏ sót gộp, bảy thuốc chính, 413 ca kháng ở thời kỳ cũ và 508 ở thời kỳ mới:

| nhánh | kiểm trên 2015 và 2016 | kiểm trên 2017 tới 2022 |
|---|---|---|
| **accessory, 4.073 cột** | | |
| ngẫu nhiên | 0,1356 (56 ô) | 0,1614 (82 ô) |
| ngẫu nhiên cắt cỡ | 0,1792 (74 ô) | 0,2008 (102 ô) |
| khác thời kỳ | **0,2639 (109 ô)** | 0,1654 (84 ô) |
| **họ gene, 30 cột** | | |
| ngẫu nhiên | 0,0799 (33 ô) | 0,0413 (21 ô) |
| ngẫu nhiên cắt cỡ | 0,0969 (40 ô) | 0,0748 (38 ô) |
| khác thời kỳ | 0,0944 (39 ô) | 0,0630 (32 ô) |
| **luật tra gene** | **0,0702 (29 ô)** | **0,0177 (9 ô)** |

Ba điều đọc được:

1. **Mức phạt khi đổi cách chia là tính chất của mô hình, không phải của bài toán.** Cùng tập kiểm,
   cùng nhãn: mô hình 4.073 cột đi từ 0,150 lên 0,323 (trung bình 7 thuốc), mô hình 30 cột đi từ
   0,065 lên 0,075. Nếu bài toán tự nó khó hơn khi vượt thời kỳ thì cả hai phải cùng hỏng.
2. **Hai chiều không như nhau.** Huấn luyện ở thời kỳ mới rồi đoán thời kỳ cũ thì bỏ sót thêm
   0,173; huấn luyện ở thời kỳ cũ rồi đoán thời kỳ mới thì chỉ thêm 0,009, và còn **tốt hơn** nhánh
   cắt cỡ (0,168 so với 0,199). Tức 454 bộ gen của đợt cũ dạy được về đợt mới, còn 713 bộ gen của
   đợt mới thì không dạy được về đợt cũ.
3. **Luật tra gene hơn mọi nhánh học, ở cả hai thời kỳ.** F1 gộp 0,9588 và 0,9842, so với 0,8261 và
   0,8322 của mô hình accessory vượt thời kỳ. Luật không huấn luyện nên nó đo độ khó thật của tập
   kiểm, và độ khó đó không hề tăng.

## 3. Không phải do 20 bộ gen kháng mà trống gene

Bỏ hẳn 20 bộ gen đó (18 trong số đó ở đợt cũ) rồi chạy lại: khoảng cách ở thời kỳ cũ từ +0,1732
xuống +0,1411, tức chỉ giảm **18,5 phần trăm**. Hiệu ứng thời kỳ còn gần như nguyên vẹn.

## 4. Một dự đoán của em sai

**P5 trượt.** Em đoán tỉ lệ kháng khác nhau giữa hai thời kỳ ở ít nhất 4 trên 7 thuốc chính với
chênh từ 0,05. Thực tế chỉ **3** thuốc: AMP 0,2137 so với 0,1431, FIS 0,2203 so với 0,1501, TET
0,2062 so với 0,1433. Bốn thuốc còn lại chênh dưới 0,016, và AXO với FOX còn nhích **lên** ở thời
kỳ mới. Ba thuốc chênh đúng là ba thuốc của bộ đồng kháng cổ điển, nên nhiều khả năng đó là một
dòng mang plasmid thưa dần, chứ không phải nền kháng chung tụt xuống.

Nên cơ chế rò rỉ mà em đoán, "nhận ra thời kỳ thì được một mức nền miễn phí", chỉ giải thích được
ba trên bảy thuốc. Phần còn lại phải là thứ khác.

## 5. Mô hình bỏ sót ai (làm sau, không chốt trước)

Viết sau khi đã thấy mục 2. Lấy đúng 109 ô mà mô hình accessory bỏ sót ở thời kỳ cũ khi huấn luyện
ở thời kỳ mới, rồi hỏi luật tra gene nghĩ gì về chúng:

| | ô |
|---|---|
| mô hình accessory vượt thời kỳ bỏ sót | 109 trên 413 |
| trong đó, luật tra gene gọi đúng là kháng | **80** |
| luật tra gene bỏ sót | 29 |
| cùng mô hình, cùng tập kiểm, chia ngẫu nhiên | 61 |

73,4 phần trăm số ca mô hình đánh rơi là ca **mang sẵn gene kháng nhìn thấy được**. Điểm của mô
hình ở 109 ô đó có trung vị 0,047, tức nó không lưỡng lự mà sai hẳn. Và 26 trong 109 bộ gen không
mang một họ gene nào, đó là nhóm luật cũng chịu.

Vậy mô hình 4.073 cột không học "có gene thì kháng". Nó học một thứ gắn với thời kỳ mà khi đổi thời
kỳ thì mất, và khi mất thì nó bỏ cả những ca có cơ chế bày ra trước mắt.

## 6. Chấm từng dự đoán

| | dự đoán | kết quả | |
|---|---|---|---|
| P1 | ở thời kỳ cũ, khác thời kỳ tệ hơn ngẫu nhiên từ 0,05 | +0,1732 (và +0,1415 so với nhánh cắt cỡ) | **đạt** |
| P2 | khoảng cách ở thời kỳ mới nhỏ hơn | +0,0088 so với +0,1732 | **đạt** |
| P3 | luật hơn mô hình vượt thời kỳ ở cả hai thời kỳ | F1 0,9588 và 0,9842 so với 0,8261 và 0,8322 | **đạt** |
| P4 | bỏ 20 bộ gen thì khoảng cách giảm dưới một nửa | giảm 18,5% | **đạt** |
| P5 | từ 4 trên 7 thuốc chênh tỉ lệ kháng từ 0,05 | 3 thuốc | **trượt** |

## 7. Việc này đổi gì trong dự án

Câu "chia theo thời gian thì tệ hơn" **không mới**: sổ tay 04 đã có, trên một cohort khác (2.595 bộ
gen, 1.920 huấn luyện và 675 kiểm), và còn tệ hơn nhiều, ví dụ AMP bỏ sót 0,0371 khi chia ngẫu
nhiên và 0,8286 khi chỉ huấn luyện trên quá khứ. Cái mới của đợt này là ba thứ:

1. Mức phạt **tỉ lệ với số chiều**: 30 cột thì +0,010, còn 4.073 cột thì +0,173, trên cùng dữ liệu
   và cùng tập kiểm.
2. Nó **một chiều**: đợt cũ dạy được đợt mới, đợt mới không dạy được đợt cũ.
3. Mốc **luật tra gene** đặt cạnh, cho thấy tập kiểm không hề khó hơn; chỉ mô hình tệ đi.

Hệ quả thực tế: mọi con số nội bộ của dự án chạy trên chia ngẫu nhiên và trên không gian accessory
đều **lạc quan**, và bảng so sánh nào xếp mô hình accessory cạnh luật tra gene đều nên báo thêm cột
chia theo thời kỳ. Các con số chạy trên 30 cột họ gene thì gần như không đổi.

## Không được nói

- Không được nói đợt này "phát hiện ra" rằng chia theo thời gian làm hỏng mô hình. Sổ tay 04 có
  trước, và tệp này chỉ thêm ba thứ ở mục 7.
- Thời kỳ cũ chỉ có 454 bộ gen, nên nhánh huấn luyện trên nó ít dữ liệu hơn. Đó là lý do có nhánh
  cắt cỡ, và khoảng cách +0,1415 là con số đã trừ phần đó. Không được trích +0,1732 mà bỏ chú thích.
- Một mô hình tệ đi khi đổi cách chia không tự nó chứng minh mô hình học sai. Ở đây kết luận dựa
  vào việc luật tra gene, chạy trên đúng tập kiểm, không tệ đi chút nào.
- Mục 5 là phân tích làm sau. Con số 73,4 phần trăm không phải dự đoán chốt trước.
- Chưa đo gì về GCN hay tập gene G3 dưới cách chia này: hai mô hình đó cần huấn luyện lại, và đợt
  này chỉ chạy hồi quy logistic.

---

## 8. Đợt S: khoảng cách đó ổn định tới đâu (làm sau, không chốt trước)

Nhánh `khác thời kỳ` không có hạt ngẫu nhiên nào: tập huấn luyện là trọn thời kỳ kia. Nhánh
`ngẫu nhiên` thì có. Nên mọi dao động của khoảng cách đều đến từ cách chia phần. Chạy lại nhánh
ngẫu nhiên với 10 hạt:

| | bỏ sót, ngẫu nhiên | bỏ sót, khác thời kỳ | khoảng cách gộp | khoảng cách trung bình theo thuốc |
|---|---|---|---|---|
| accessory, kiểm trên **thời kỳ cũ** | 0,1489 (0,1380 tới 0,1671) | 0,2639 | **+0,1150** (+0,0969 tới +0,1259) | **+0,1610** (+0,1298 tới +0,1811) |
| accessory, kiểm trên thời kỳ mới | 0,1596 (0,1496 tới 0,1772) | 0,1654 | +0,0057 (**−0,0118** tới +0,0157) | +0,0044 (−0,0099 tới +0,0150) |
| họ gene, kiểm trên thời kỳ cũ | 0,0809 (0,0799 tới 0,0823) | 0,0944 | +0,0136 (+0,0121 tới +0,0145) | +0,0091 |
| họ gene, kiểm trên thời kỳ mới | 0,0392 (0,0354 tới 0,0413) | 0,0630 | +0,0238 (+0,0217 tới +0,0276) | +0,0386 |

Ba điều phải sửa lại cách nói:

1. **Con số đầu đề là +0,115 gộp, hoặc +0,161 trung bình theo thuốc.** Không phải +0,173. Hai thống
   kê lệch nhau vì các thuốc ít ca kháng thì hỏng nặng hơn, mà trung bình không trọng số lại đếm
   chúng ngang với AMP và TET.
2. **Khoảng cách ở thời kỳ mới cắt qua 0** (từ −0,0118 tới +0,0157). Mạnh hơn bản đầu: không chỉ là
   "nhỏ hơn", mà là **không phân định được với 0**.
3. **Mô hình 30 cột thì ngược chiều.** Ở thời kỳ mới nó mất +0,0238, nhiều hơn mô hình accessory
   (+0,0057). Nên câu đúng không phải "mô hình nhỏ luôn vững hơn", mà hẹp hơn: **mô hình nhiều
   chiều gãy khi phải đoán ngược về thời kỳ cũ**, và chỉ ở chỗ đó. Cả bốn ô còn lại đều dưới 0,04.

Mục 3 (P4) cũng phải đọc lại: con số "giảm 18,5 phần trăm" tính trên một lần chia phần, mà khoảng
dao động của chính khoảng cách đó qua 10 hạt là 0,05. Nên 18,5 phần trăm **không phân giải được**
với nhiễu chia phần. Điều còn đúng là kết luận định tính: muốn P4 trượt thì khoảng cách phải tụt
xuống dưới 0,087, mà nó ở 0,141, ngoài hẳn dải dao động.

## 9. Đợt R: giả thuyết "mô hình chỉ đang nhớ dòng" đã bị bác

Chốt trước ở `PREREGISTRATION_R.md`, viết sau khi có P và trước khi đo R. Giả thuyết: nội dung
accessory gần như là chữ ký của dòng, nên mô hình nhiều chiều chỉ đang tra "dòng này có kháng
không", và khi đổi thời kỳ thì tập dòng đổi nên tra cứu đó hỏng.

**Cả ba dự đoán đều trượt.**

| | dự đoán | kết quả | |
|---|---|---|---|
| R1 | mô hình chỉ dùng dòng K150 bỏ sót trong 0,05 của mô hình accessory, chia ngẫu nhiên | 0,5323 so với 0,1700, lệch 0,3623 | **trượt** |
| R2 | mô hình chỉ dùng dòng mất ít nhất bằng mô hình accessory khi vượt thời kỳ | nó **tốt lên** 0,1327 | **trượt** |
| R3 | bốn thuốc không chênh tỉ lệ kháng: từ 0,25 số ca kháng cũ nằm ở dòng không có ca kháng mới | 0,1281 theo K150 | **trượt** |

Mô hình chỉ dùng danh tính dòng bỏ sót hơn một nửa số ca kháng, dù chia ngẫu nhiên. Nên mô hình
4.073 cột **không** phải chỉ là một bảng tra dòng: nó dùng thông tin bên trong dòng, và thông tin
đó mới là thứ không qua được ranh giới thời kỳ. R2 thì gần như vô nghĩa về mặt số: mô hình một nóng
huấn luyện ở thời kỳ kia gặp phần lớn cụm chưa từng thấy nên trả về mức nền, và mức nền ấy tình cờ
bắt được nhiều ca hơn chính nó khi chia ngẫu nhiên. Không được đọc R2 như bằng chứng cho điều gì.

R3 ở K300 thì đạt ngưỡng (0,2956), nhưng phép kiểm đã chốt trước là K150, nên nó tính là trượt.
Ghi lại để không ai chọn thước đo sau khi xem kết quả.

Một chú thích về R2: ngưỡng của nó ("khoảng cách từ 0,173 trở lên") lấy từ con số đã bị thay ở
mục 8. Ngưỡng đúng lẽ ra là 0,115. Việc này **không** đổi kết quả: mô hình chỉ dùng dòng không
tệ đi mà còn tốt lên 0,133, nên nó trượt dưới cả hai ngưỡng.

**Vậy câu hỏi "bốn thuốc không chênh tỉ lệ kháng đang rò rỉ cái gì" vẫn chưa có lời đáp.** Hai giả
thuyết đã loại: mức nền theo thời kỳ (P5, chỉ phủ 3 trên 7 thuốc) và nhớ dòng (R1 tới R3).

## 10. Đợt T: giả thuyết thứ ba, "dấu đã thay", cũng chỉ đúng một nửa

Chốt trước ở `PREREGISTRATION_T.md`. Ý: mô hình học trên thời kỳ mới sẽ bám vào các cột accessory
đi kèm kháng **ở thời kỳ mới** (xương sống plasmid, phage, gene hàng xóm). Nếu những cột đó hết gắn
với kháng ở thời kỳ cũ thì mô hình mất chỗ bám, còn họ gene không bị vì họ gene **là** cơ chế.

Cách đo: với mỗi thuốc, lấy 20 cột có |phi| lớn nhất **tính trên 713 bộ gen thời kỳ mới**, rồi tính
lại phi của đúng 20 cột đó trên 454 bộ gen thời kỳ cũ. Bắt buộc có đối chứng, vì chọn cột ở một tập
rồi đo ở tập khác thì phi luôn tụt do hồi quy về trung bình: đối chứng là chọn trên một nửa thời kỳ
mới rồi đo trên nửa kia của chính thời kỳ mới, 20 lần.

| | giữ lại thô | đối chứng trong cùng thời kỳ | tỉ số |
|---|---|---|---|
| cột accessory | 0,777 | 0,942 | **0,823** |
| cột họ gene | 0,806 | 0,978 | **0,827** |

**T1 trượt** (dự đoán accessory giữ lại dưới 0,50; thực tế 0,777). **T2 đạt** (họ gene từ 0,80;
thực tế 0,806). Và sau khi chuẩn theo đối chứng thì hai không gian **giống hệt nhau**, 0,823 so với
0,827. Nên dấu accessory **không** phai nhanh hơn dấu cơ chế. Giả thuyết thứ ba sai ở phần quan
trọng nhất của nó.

**Nhưng T3 đạt, và đạt tuyệt đối: 7 trên 7 thuốc.** Trung vị tần suất của 20 dấu thời kỳ mới, tính
trong nhóm **kháng**, thấp hơn hẳn ở thời kỳ cũ: CHL 0,515 xuống 0,184, AMP 0,387 xuống 0,247,
TET 0,490 xuống 0,301, FIS 0,393 xuống 0,240.

Ghép T1 và T3 lại thì câu đúng là: **dấu không hỏng, dấu vắng mặt.** Ở đâu còn dấu thì nó vẫn gắn
với kháng y như cũ; chỉ là bộ gen kháng của thời kỳ cũ thường không mang nó.

### Đo thêm (làm sau): điểm bị loãng

Nếu dấu chỉ vắng mặt thì mô hình lẽ ra vẫn bắt được qua cột cơ chế, vì ma trận accessory **có chứa**
các gene cơ chế: 8 dấu mạnh nhất của TET gồm `tet(A)`, `tetR(A)` và `sul2`. Vậy tại sao nó vẫn bỏ sót?

Vì mô hình trải trọng số rất rộng: hồi quy logistic trên 4.073 cột đặt trọng số **dương** lên
**1.450 tới 2.120 cột**, tuỳ thuốc. Cột cơ chế chỉ góp một phần điểm. Đo tổng trọng số dương mà một
bộ gen thu được:

| | trung vị, ca kháng thời kỳ mới | trung vị, ca kháng thời kỳ cũ | trung vị, ca **bị bỏ sót** |
|---|---|---|---|
| AMP | 22,50 | 20,78 | 15,52 |
| AXO | 18,80 | 16,07 | 12,58 |
| FOX | 19,25 | 15,18 | 11,85 |
| TET | 22,25 | 21,61 | 14,74 |

Ca kháng thời kỳ cũ nói chung chỉ hụt khoảng 10 phần trăm (tỉ số 0,895 trung bình 7 thuốc), nhưng
các ca **bị bỏ sót** hụt tới một phần ba. Cột cơ chế vẫn bật, nhưng không đủ một mình đẩy tổng điểm
qua 0,5 khi các bạn đồng hành vắng mặt.

Đây là một giải thích **một phần**, không phải lời đáp dứt điểm: số cột top 30 mà các ca bị bỏ sót
mang theo chỉ thấp hơn rõ ở AXO, CHL và AMP, còn FOX và FIS thì không. Em ghi là chưa xong.

### Ba giả thuyết, ba lần không trọn
1. **Mức nền theo thời kỳ** (P5): chỉ phủ 3 trên 7 thuốc.
2. **Nhớ dòng** (R1 tới R3): trượt cả ba, mô hình chỉ dùng dòng bỏ sót hơn một nửa số ca kháng.
3. **Dấu phai** (T1): trượt; sau khi chuẩn theo đối chứng, dấu accessory bền ngang dấu cơ chế.

Thứ còn đứng là một mô tả, chưa phải một cơ chế: mô hình đặt trọng số dương lên khoảng hai nghìn
cột, ca kháng của thời kỳ cũ mang ít cột trong số đó hơn, và những ca mang ít nhất thì rơi xuống
dưới ngưỡng. Nói cách khác, mô hình không đọc cơ chế, nó cộng dồn bằng chứng yếu từ cả nghìn chỗ,
và cách cộng đó không bền khi thành phần hệ gene đổi.

## 11. Đợt U: đổi một chữ trong mã thì mức phạt gần như biến mất

Chốt trước ở `PREREGISTRATION_U.md`. Ý: nếu vấn đề là mô hình trải trọng số lên hai nghìn cột, thì
ép nó thưa lại phải chữa được. Hiện mã dùng `LogisticRegression(C=1.0)`, tức phạt L2 mặc định.

Quét bốn mức phạt L1 cạnh mức L2 hiện nay, cùng dữ liệu, cùng cách chia, bảy thuốc chính:

| phạt | thời kỳ | bỏ sót, ngẫu nhiên | bỏ sót, khác thời kỳ | khoảng cách | F1 khác thời kỳ | cột khác 0 |
|---|---|---|---|---|---|---|
| **L2, C=1 (hiện nay)** | cũ | 0,1477 | 0,2639 | +0,1162 | 0,8261 | 4.066 |
| | mới | 0,1634 | 0,1654 | +0,0020 | 0,8322 | 3.906 |
| **L1, C=1** | cũ | **0,1041** | **0,1259** | **+0,0218** | **0,9245** | **60** |
| | mới | **0,1102** | 0,1614 | +0,0512 | **0,8838** | **47** |
| L1, C=0,1 | cũ | 0,2252 | 0,3075 | +0,0823 | 0,8000 | 14 |
| L1, C=0,03 | cũ | 0,4576 | 0,5254 | +0,0678 | 0,6144 | 4 |
| L1, C=0,01 | cũ | 0,4770 | 0,6828 | +0,2058 | 0,4596 | 2 |

**L1 ở C bằng 1 hơn L2 ở mọi con số, không trừ cái nào.** Bỏ sót chia ngẫu nhiên 0,1041 so với
0,1477; bỏ sót vượt thời kỳ 0,1259 so với 0,2639; báo nhầm 7 ô so với 19 ô; F1 vượt thời kỳ 0,9245
so với 0,8261. Và nó dùng **60 cột** thay vì 4.066. Mức phạt vượt thời kỳ tụt từ +0,1162 xuống
+0,0218, tức mất đi **81 phần trăm**.

| | dự đoán | kết quả | |
|---|---|---|---|
| U1 | có một mức L1 với khoảng cách dưới 0,05 | C bằng 1, khoảng cách +0,0218 | **đạt** |
| U2 | ở mức đó, bỏ sót chia ngẫu nhiên không tệ hơn 0,02 so với L2 | tốt hơn 0,0436 | **đạt** |
| U3 | dưới 100 cột khác 0 | 60 cột | **đạt** |

Siết quá tay thì hỏng: C bằng 0,1 chỉ còn 14 cột và bỏ sót vọt lên 0,2252. Nên đây không phải "càng
thưa càng tốt", mà là mức L2 mặc định đang ở sai chỗ hẳn trên đường cong.

**Nhưng thứ tự không đổi:** luật tra gene vẫn hơn, bỏ sót 0,0702 và 0,0177 với F1 0,9588 và 0,9842.
L1 chỉ làm mô hình học bớt tệ, không làm nó vượt lên.

### Việc nên làm, cụ thể

Đổi `penalty` của hồi quy logistic trên đặc trưng accessory từ L2 sang L1 với C bằng 1
(`solver="liblinear"`). Đây là một chữ trong mã, không cần dữ liệu mới, không cần nhãn mới, và nó
cải thiện **mọi** con số dự án đang báo cho mô hình đó. Cảnh báo kèm theo: C bằng 1 là điểm lưới
đầu tiên trong bốn điểm em quét, và nó tình cờ tốt nhất ở cả bốn trục, nên không có chuyện chọn
theo tập đo; nhưng lưới chỉ có bốn điểm, và mức tối ưu thật có thể nằm giữa 1 và 0,1.

---

## 12. Một câu sai của deck 58, và chỗ nó dẫn tới

Deck 58 slide 5 viết: *"luật không huấn luyện, nên điểm của nó là phép đo chính tập kiểm, và tập
kiểm không hề khó hơn: nó bỏ sót 29 trên 413 ca kháng ở thời kỳ cũ và 9 trên 508 ở thời kỳ mới."*

**Câu đó sai.** 29 trên 413 là 0,0702, còn 9 trên 508 là 0,0177. Tức luật bỏ sót **gấp bốn lần** ở
thời kỳ cũ. Em đặt hai con số đếm cạnh nhau rồi đọc chúng như thể chúng bằng nhau. Tập kiểm thời kỳ
cũ **có** khó hơn, với mọi mốc.

Phần lập luận còn đúng, nhưng phải nói hẹp lại: so **trên cùng một tập kiểm là thời kỳ cũ**, luật bỏ
sót 0,0702, mô hình accessory bỏ sót 0,1489 khi chia ngẫu nhiên và 0,2639 khi phải vượt thời kỳ.
Phần 0,115 tăng thêm đó là của riêng mô hình, vì luật đứng yên theo định nghĩa. Nhưng không được nói
"tập kiểm không khó hơn".

### Và câu sai đó dẫn tới một con số đáng giá

Nếu thời kỳ cũ khó hơn với luật thì khó hơn vì cái gì? Bỏ 20 bộ gen "kháng mà trống gene" (18 trong
số đó ở thời kỳ cũ) rồi đo lại chính luật đó:

| | thời kỳ cũ | thời kỳ mới | tỉ số |
|---|---|---|---|
| luật tra gene, cả 1.167 bộ gen | 0,0702 (29 trên 413) | 0,0177 (9 trên 508) | 4,0 |
| luật tra gene, đã bỏ 20 bộ gen | **0,0054** (2 trên 371) | **0,0040** (2 trên 499) | 1,4 |

**Với luật tra gene, 20 bộ gen đó giải thích gần như toàn bộ chênh lệch giữa hai thời kỳ.** Bỏ
chúng đi thì hai thời kỳ gần như bằng nhau, 2 ô bỏ sót mỗi bên.

Với mô hình accessory thì không: bỏ đúng 20 bộ gen ấy chỉ làm khoảng cách vượt thời kỳ giảm 18,5
phần trăm (mục 3).

Đây là so sánh sạch nhất có được trong cả hai đợt. Phần "thời kỳ cũ khó hơn" là **chuyện của nhãn**,
và nó nằm gọn trong 20 bộ gen đã biết. Phần "mô hình tệ thêm khi vượt thời kỳ" thì **không** nằm ở
nhãn, vì bỏ hết các nhãn đáng ngờ rồi nó vẫn còn bốn phần năm.

## 13. Đợt W: giả thuyết thứ tư, phủ sóng, cũng chết, và chết ngược chiều

Chốt trước ở `PREREGISTRATION_W.md`. Ý: đợt cũ nằm xa đám mây của đợt mới hơn là ngược lại, nên mô
hình huấn luyện ở thời kỳ mới phải ngoại suy.

| khoảng cách Jaccard tới láng giềng gần nhất ở thời kỳ kia | accessory | cosine |
|---|---|---|
| trung vị, bộ gen **cũ** tới đám mây **mới** (đã cắt cỡ về 454) | 0,1223 | 0,0647 |
| trung vị, bộ gen **mới** tới đám mây **cũ** | 0,1641 | 0,0893 |
| tỉ số | **0,74** | **0,72** |

**W1 trượt, và trượt ngược chiều.** Bộ gen thời kỳ cũ nằm **gần** đám mây mới hơn 26 phần trăm, chứ
không xa hơn. Nên không phải ngoại suy: mô hình có đủ ví dụ gần, và vẫn hỏng.

W4 (30 cột họ gene) thì **suy biến, không tính là đạt**: ở không gian 30 chiều nhị phân, trung vị
khoảng cách Jaccard tới láng giềng gần nhất là **0**, tức quá nửa bộ gen có bản sao y hệt ở thời kỳ
kia. Phép kiểm không có nội dung ở đó.

**W2 và W3 đạt**, nhưng đối chứng giết luôn phần giải thích:

- W2: ca kháng bị bỏ sót nằm xa đám mây kháng của thời kỳ huấn luyện gấp **1,95** lần ca bắt được.
- W3: một mô hình 1 láng giềng gần nhất cũng cho đúng hình bất đối xứng (bỏ sót 0,2542 ở thời kỳ cũ
  so với 0,1772 ở thời kỳ mới), nên đây không phải chuyện riêng của hồi quy logistic.
- **X1 trượt:** làm đúng phép đo W2 theo chiều ngược lại thì tỉ số là **2,02**, gần như y hệt 1,95.
  Nên "xa ví dụ huấn luyện thì bị bỏ sót" là chuyện chung của cả hai chiều, **không** giải thích
  được tính bất đối xứng.
- X2 đạt: so với đám mây kháng của **chính thời kỳ mình**, ca bị bỏ sót lại **gần hơn** ca bắt được
  (tỉ số 0,79). Nên sự cô lập là cô lập so với tập huấn luyện, không phải cô lập tự thân.

### Bốn giả thuyết, bốn lần chết

| | giả thuyết | chết vì |
|---|---|---|
| P5 | thời kỳ cho một mức nền miễn phí | chỉ 3 trên 7 thuốc chênh tỉ lệ kháng |
| R | mô hình nhớ dòng nào kháng | mô hình chỉ dùng dòng bỏ sót 0,53 so với 0,17 |
| T | các dấu nó học được phai qua thời kỳ | sau đối chứng, bền ngang dấu cơ chế (0,823 so với 0,827) |
| W | đợt cũ nằm ngoài vùng phủ của đợt mới | nó nằm **gần hơn** 26 phần trăm, không xa hơn |

Em vẫn không nói được vì sao. Thứ đã chắc là **ở đâu**: phần do nhãn nằm gọn trong 20 bộ gen và chỉ
ảnh hưởng tới luật; phần còn lại là của riêng mô hình nhiều chiều, và nó mất đi 81 phần trăm khi
đổi L2 sang L1 (mục 11).

---

## 14. Đợt Y: lời đáp, và một phép kiểm em đã chấm bằng thống kê sai

Chốt trước ở `PREREGISTRATION_Y.md`. Nhìn lại bảng của đợt P, phần bất đối xứng có một mặt thứ hai
mà em đã bỏ qua: huấn luyện thời kỳ mới rồi kiểm thời kỳ cũ thì **109 ô bỏ sót và 19 ô báo nhầm**;
chiều ngược lại thì **84 ô bỏ sót và 87 ô báo nhầm**. Bỏ sót nhiều đi với báo nhầm ít. Đó là dấu
hiệu của **ngưỡng lệch**, không phải của mô hình mất tri thức.

| gộp 7 thuốc | thời kỳ cũ | thời kỳ mới |
|---|---|---|
| bỏ sót ở ngưỡng 0,5, chia ngẫu nhiên | 0,1477 | 0,1634 |
| bỏ sót ở ngưỡng 0,5, vượt thời kỳ | 0,2639 | 0,1654 |
| **khoảng cách ở ngưỡng 0,5** | **+0,1162** | +0,0020 |
| bỏ sót ở **ngưỡng thần**, chia ngẫu nhiên | 0,1259 | 0,1673 |
| bỏ sót ở **ngưỡng thần**, vượt thời kỳ | 0,1550 | 0,1772 |
| **khoảng cách ở ngưỡng thần** | **+0,0291** | +0,0099 |
| AP, chia ngẫu nhiên | 0,9328 | 0,9366 |
| AP, vượt thời kỳ | 0,8910 | 0,9113 |
| AUC, chia ngẫu nhiên | 0,9743 | 0,9828 |
| AUC, vượt thời kỳ | 0,9566 | 0,9712 |

- **Y1 đạt.** AP chỉ tụt **0,042** và AUC tụt **0,018**, trong khi tỉ lệ bỏ sót ở ngưỡng 0,5 tụt
  0,116. Thứ tự xếp hạng gần như nguyên vẹn.
- **Y2 đạt.** Với ngưỡng thần (chọn trên chính tập kiểm, nên là **chặn trên**), khoảng cách còn
  **+0,0291**. Tức **75 phần trăm** mức phạt thời kỳ là chuyện đặt ngưỡng, không phải chuyện biết.
- **Y3 đạt.** Mô hình vượt thời kỳ dự đoán dương 0,1024 trên thời kỳ cũ, nơi tỉ lệ kháng thật là
  0,1312, tức **gọi thiếu**; trên thời kỳ mới nó dự đoán dương 0,1029 và tỉ lệ thật là 0,1023, tức
  đúng. Chính là hình của một ngưỡng mang theo từ nền thấp sang nền cao.

**Vậy lời đáp là: nền kháng khác nhau giữa hai thời kỳ, và mô hình mang theo ngưỡng của nền nó
được huấn luyện.** Luật tra gene miễn nhiễm vì nó không có ngưỡng học được.

### Phép kiểm P5 em đã chấm bằng thống kê sai

P5 hỏi "có từ 4 trên 7 thuốc chênh tỉ lệ kháng từ 0,05 không", ra 3 nên em ghi **trượt** và dùng
đúng chỗ đó để loại giả thuyết mức nền. Ba thuốc chênh là AMP, FIS, TET, và chúng chiếm **290 trên
413** ô kháng của thời kỳ cũ, tức **70 phần trăm**. Đếm thuốc là thống kê sai cho câu hỏi này; đáng
lẽ phải cân theo số ô. Giả thuyết mức nền **không** đáng bị loại ở P5, và Y cho thấy nó đúng.

Em ghi đây là lỗi của em, không phải của dữ liệu: ngưỡng chốt trước thì phải giữ, nhưng chọn **đại
lượng nào** để chốt là việc phải nghĩ kỹ hơn, và ở P5 em chọn sai.

### Phải rút lại những gì

- Deck 58 slide "Nó đánh rơi cả những ca có gene bày ra" kết: *"Nó không học rằng mang gene thì
  kháng. Nó học một thứ có hình dáng thời kỳ, và khi đổi thời kỳ thì thứ đó mất."* **Quá mạnh.**
  AP chỉ tụt 0,042 và AUC tụt 0,018, nên thứ nó học vẫn còn gần như nguyên; cái mất là chỗ cắt.
- Deck 59 kết "thứ còn lại là một mô tả, chưa phải nguyên nhân". Giờ đã có nguyên nhân cho **75
  phần trăm**. Phần 25 phần trăm còn lại (khoảng cách +0,029 ở ngưỡng thần) thì vẫn chưa rõ.
- Mục 5 và mục 10 của chính tệp này cũng phải đọc lại trong ánh sáng đó: 109 ô bị bỏ sót là thật,
  nhưng 45 trong số đó quay lại chỉ bằng việc hạ ngưỡng.

### Việc này đổi gì về mặt thực dụng

Không được dùng ngưỡng 0,5 cố định khi nền kháng của nơi triển khai khác nền của tập huấn luyện. Đây
là chuyện hiệu chỉnh, có cả một tủ phương pháp sẵn, và dự án chưa chạm tới. Lưu ý: ngưỡng thần ở
trên là chặn trên, **không** phải một cách dùng được, vì nó nhìn nhãn của tập kiểm.

---

## 15. Đợt AA: chữa được chỗ cắt không, mà không nhìn nhãn tập kiểm

Chốt trước ở `PREREGISTRATION_AA.md`. Y đo phần ngưỡng bằng **ngưỡng thần**, tức ngưỡng chọn trên
tập kiểm **có nhãn**. Đó là chặn trên, không dùng được. Câu hỏi: có cách nào không nhìn nhãn mà lấy
lại phần đó không.

### AA1 trượt: hiệu chỉnh tiên nghiệm bằng EM gần như không ăn thua

Thuật toán Saerens, Latinne, Decaestecker: chỉ dùng điểm của mô hình trên tập kiểm **không nhãn** để
ước lượng tỉ lệ kháng rồi chỉnh posterior theo đó.

| gộp 7 thuốc, thời kỳ cũ | bỏ sót | khoảng cách so với chia ngẫu nhiên |
|---|---|---|
| ngưỡng 0,5 | 0,2639 | +0,1162 |
| sau hiệu chỉnh EM | 0,2615 | **+0,1138** |
| ngưỡng thần (chặn trên) | 0,1550 | +0,0291 |

EM lấy lại được **0,0024 trên 0,0871**, tức khoảng 3 phần trăm. Trượt hẳn dự đoán AA1 (dưới 0,0727).

**AA2 đạt** nhưng không cứu được: tỉ lệ EM ước lượng **có** gần sự thật hơn tỉ lệ tập huấn luyện
(sai số trung bình 0,0254 so với 0,0341 ở thời kỳ cũ). Nó chỉ đi được một phần ba quãng đường, mà
điểm của mô hình ở các ca bị bỏ sót lại thấp hẳn (trung vị 0,047, mục 5), nên một dịch chuyển nhỏ
của tiên nghiệm không đẩy được ai qua 0,5. **AA3 đạt**: ở chiều ngược EM làm xấu đi 0,0059, tức
dùng nó không gây hại.

### AA4 và AA5 (làm sau): thứ thật sự chữa được là cắt ở phân vị, với một tỉ lệ lấy từ bên ngoài

Thay vì chỉnh posterior, chỉ cần **gọi kháng đúng tỉ lệ phần trăm cao điểm nhất**, với tỉ lệ lấy từ
giám sát dịch tễ. Không cần nhãn từng bộ gen, chỉ cần một con số.

| gộp 7 thuốc, thời kỳ cũ | bỏ sót | khoảng cách | báo nhầm |
|---|---|---|---|
| ngưỡng 0,5, chia ngẫu nhiên | 0,1380 | mốc | 21 ô |
| ngưỡng 0,5, vượt thời kỳ | 0,2639 | +0,1259 | 19 ô |
| cắt ở phân vị, tỉ lệ của **tập huấn luyện** | 0,2857 | +0,1477 | 28 ô |
| cắt ở phân vị, tỉ lệ do **EM ước** | 0,2470 | +0,1090 | 24 ô |
| cắt ở phân vị, **tỉ lệ thật của nơi triển khai** | **0,1453** | **+0,0073** | 60 ô |

Biết tỉ lệ kháng thật của nơi triển khai thì mức phạt thời kỳ **biến mất**: +0,0073 thay cho
+0,1259. Ngưỡng tương ứng ở thời kỳ cũ là **0,093**, không phải 0,5; ở thời kỳ mới là 0,435.

Giá phải trả: báo nhầm từ 19 ô lên 60 ô, trên 454 bộ gen và 7 thuốc, tức 60 trên khoảng 2.765 ô
nhạy. Đổi 41 ô báo nhầm lấy 49 ca kháng bắt lại được. Với sàng lọc kháng thuốc thì đó là đổi có lợi,
nhưng là một lựa chọn vận hành, không phải một sự thật.

### Kết của đợt AA

Chỗ cắt chữa được, nhưng **không tự chữa được từ dữ liệu**. Phải có một con số từ bên ngoài. EM ước
con số đó chưa đủ tốt (lấy lại 3 phần trăm), còn giám sát dịch tễ thì cho con số đó sẵn. Nên khuyến
nghị là: **lấy tỉ lệ kháng của nơi triển khai từ số liệu giám sát, rồi cắt ở phân vị tương ứng, thay
vì cắt ở 0,5.** Đừng cố đoán tỉ lệ đó từ chính dữ liệu.

## Không được nói (bổ sung cho các mục mới)

- "Tỉ lệ thật của nơi triển khai" ở AA4 lấy từ chính tập kiểm, nên về mặt đo đạc nó vẫn là một dạng
  oracle, chỉ là oracle một con số chứ không phải oracle từng nhãn. Nó hợp lý vì trong thực tế con
  số ấy có từ giám sát, nhưng không được trình bày như thể đã kiểm trên một nguồn tỉ lệ độc lập.
- Cắt ở phân vị ép số ca gọi kháng đúng bằng tỉ lệ cho trước. Nếu tỉ lệ cho trước sai thì nó sai
  theo, và nó không có cơ chế nào để nói cho ta biết.

---

## 16. Đợt Q: GCN dưới cách chia theo thời kỳ

Huấn luyện lại GCN của dự án bằng chính `code/gr1_gcn/train.py`, không sửa một dòng nào của kiến
trúc, optimizer, số epoch hay ngưỡng. Chỉ đổi cách chia: tập kiểm là trọn một thời kỳ, tập huấn
luyện và kiểm tra là thời kỳ kia chia 90 và 10. Mười lần chạy, 200 epoch mỗi lần, 77 phút CPU.

**Lưu ý về nhãn, phải đọc trước khi so với các mục khác:** `graphs.npz` gộp mức **trung gian vào
kháng** cho AUG, CHL và FOX (AUG y=1 gồm cả 71 ca R lẫn 68 ca I). Mọi mục khác của hai đợt đêm nay
**bỏ** mức I. Nên các con số ở mục này tự nhất quán với nhau nhưng **không** so được từng ô với
mục 2 hay mục 14.

| gộp 5 thuốc của GCN | bỏ sót, kiểm thời kỳ cũ | bỏ sót, kiểm thời kỳ mới |
|---|---|---|
| GCN, huấn luyện ở thời kỳ kia | **1,0000** (269 trên 269) | **0,9792** (330 trên 337) |
| LR accessory, huấn luyện ở thời kỳ kia | 0,4238 | 0,2552 |
| luật tra gene, không huấn luyện | **0,2230** | **0,1306** |

GCN gọi kháng **đúng 0 lần** ở chiều thứ nhất và 20 lần ở chiều thứ hai.

### Nhưng đó không phải lỗi của cách chia

Chính các tệp đã công bố của dự án, chia ngẫu nhiên, 234 bộ gen tập kiểm:

| GCN đã công bố | xác suất cao nhất từng cho | số lần gọi kháng | diện tích ROC |
|---|---|---|---|
| ceftriaxone | 0,067 | 0 trên 234 | 0,669 |
| cefoxitin | 0,152 | 0 trên 234 | 0,649 |
| chloramphenicol | 0,434 | 0 trên 234 | 0,848 |
| ampicillin | 0,523 | 12 trên 234 | 0,789 |
| amoxicillin clavulanic | 0,501 | 4 trên 234 | 0,835 |

Ở ba thuốc nó **không bao giờ** vượt 0,5 với bất kỳ bộ gen nào, nên nó là một bộ phân loại hằng và
F1 bằng không là phép tính. Chuyện F1 gần không thì bảng F1 ngày 07/12 đã ghi (GCN gốc F1 0,094, bỏ
sót 0,941), nên **không mới**. Cái mới là **vì sao**: diện tích ROC 0,65 tới 0,85 nói rằng thứ tự
nó xếp có thông tin thật, mà ngưỡng 0,5 vứt sạch.

Diện tích ROC theo ba cách chia:

| | AMP | AUG | AXO | CHL | FOX | trung bình |
|---|---|---|---|---|---|---|
| đã công bố, chia ngẫu nhiên | 0,789 | 0,835 | 0,669 | 0,848 | 0,649 | 0,758 |
| huấn luyện thời kỳ mới, kiểm thời kỳ cũ | 0,799 | 0,812 | 0,702 | 0,635 | 0,688 | 0,727 |
| huấn luyện thời kỳ cũ, kiểm thời kỳ mới | 0,815 | 0,792 | 0,611 | 0,684 | 0,639 | 0,708 |

Đổi sang chia theo thời kỳ làm diện tích ROC của GCN tụt 0,03 tới 0,05, cùng cỡ với 0,018 của hồi
quy logistic ở mục 14. **Chia theo thời kỳ không làm GCN hỏng. Nó vốn đã không dùng được ở một
ngưỡng cố định.** Đây là đúng cái bệnh của mục 14, ở dạng tận cùng.

### Việc nên làm với GCN

Báo GCN bằng diện tích ROC hoặc AP, hoặc bằng bỏ sót ở ngưỡng khớp ngân sách như mục AB của nhánh
`gr1_catalog_20261208`. Báo F1 ở ngưỡng 0,5 cho một mô hình chưa bao giờ vượt 0,5 là báo số không
mang thông tin gì. Nhưng kể cả sửa ngưỡng thì diện tích ROC 0,71 tới 0,76 vẫn kém xa luật tra gene,
nên việc này làm con số trung thực hơn chứ không cứu được mô hình.

---

## 17. Đợt AD: tập gene G3 dưới cách chia theo thời kỳ

Chốt trước ở `PREREGISTRATION_AD.md`. Điều treo số 5 của `DEM_20261208_VI.md`. GCN ở mục 16 là một
bộ phân lớp hằng nên nó không nói được gì về chỗ đặt ngưỡng. G3 thì khác: xác suất của nó lên tới
1,0 và F1 từ 0,72 trở lên, nên nó có một ngưỡng để nói chuyện.

**Lưu ý phải đọc trước mọi con số dưới đây.** Nhãn ở đây lấy từ `data/gr1_gcn/graphs.npz`, đúng của
G3 và GCN, và bảng ấy **gộp lớp trung gian vào kháng** ở AUG, CHL và FOX. Nên luật tra gene ở mục
này bỏ sót 0,2230 chứ không phải 0,0702 như mọi mục khác: các ca trung gian không mang gene nào.
Tôi giữ nguyên bảng ấy để so được với bản công bố của G3, và mọi con số của mục này, kể cả của luật,
đều dùng chung bảng ấy.

Bản công bố của G3 **chưa bao giờ** được chấm trên 234 bộ gen giữ lại, vì giao thức của nó chỉ chấm
train và validation. Mục này chấm, dùng chính các tệp `*_best.pt` đã lưu, không huấn luyện lại.

| | AP | diện tích ROC | bỏ sót ở 0,5 | bỏ sót ở ngưỡng thần | luật bỏ sót |
|---|---|---|---|---|---|
| chia ngẫu nhiên, 234 bộ gen giữ lại | 0,9055 | 0,9607 | 0,1653 | 0,1570 | 0,1818 |
| huấn luyện thời kỳ mới, kiểm thời kỳ cũ | 0,8777 | 0,9554 | 0,2454 | 0,1599 | 0,2230 |
| huấn luyện thời kỳ cũ, kiểm thời kỳ mới | 0,8825 | 0,9630 | 0,2107 | 0,1662 | 0,1306 |

- **AD1 trượt.** Tôi đoán mô hình to hơn thì mất nhiều hơn, từ 0,042 AP. G3 chỉ tụt **0,0278**,
  tức **ít hơn** hồi quy logistic. Nên không phải cứ nhiều tham số là chịu mức phạt nặng hơn.
- **AD3 đạt, và đạt mạnh hơn cả hồi quy logistic.** Ngưỡng thần xóa **96,4 phần trăm** khoảng cách
  bỏ sót của G3 (0,0801 còn 0,0029), so với 75 phần trăm ở mục 14. Vậy câu "mức phạt thời kỳ là
  chỗ đặt ngưỡng" đúng ở một họ mô hình hoàn toàn khác, và ở đây gần như đúng trọn.
- **AD4 đạt.** Luật tra gene vẫn bỏ sót ít hơn G3 ở cả hai chiều: 60 so với 66 ô ở thời kỳ cũ, 44
  so với 71 ô ở thời kỳ mới. Mà luật ở đây đang bị chấm trên bảng nhãn khắc nghiệt hơn với nó
  (gộp trung gian vào kháng), nên kết quả này mạnh hơn chứ không yếu hơn.
- **AD5 trượt, sát mép.** Tôi đoán G3 hơn G2_wide dưới 0,02 AP khi vượt thời kỳ; ra **+0,0212** ở
  chiều kiểm thời kỳ cũ (và +0,0045 ở chiều kia). Trên chia ngẫu nhiên khoảng hơn là +0,0141. Nên
  đường tập gene cộng chú ý giúp **hơn một chút** khi phải đoán sang thời kỳ khác, nhưng 0,021 trên
  năm thuốc thì không đủ để dựa vào.

### AD2 đạt, nhưng cách đọc của tôi thì sai

Tôi chốt trước rằng G3 gọi kháng **hụt** ở thời kỳ cũ, và đúng: nó gọi 0,1009 trên tập mà tỉ lệ
kháng thật là 0,1185. Nhưng ở chiều ngược lại nó cũng hụt: gọi 0,0853 trên tập có tỉ lệ thật
0,0945, mà thời kỳ **huấn luyện** của nó là thời kỳ cũ với tỉ lệ 0,1185. Nếu nó mang theo tỉ lệ
được huấn luyện thì ở chiều ấy nó phải gọi **thừa**.

Nên G3 hụt ở **cả hai chiều**: nó đơn giản là một mô hình dè dặt, không phải một mô hình mang theo
mức nền. Cơ chế của mục 14 là của hồi quy logistic, không phải của mọi mô hình. Điều đúng chung cho
cả hai họ là **kết quả**: ngưỡng 0,5 đặt sai, và sửa chỗ cắt lấy lại gần hết.

---

## 18. Đợt AG: thay thế ngoài cohort, và một trận sụp đổ

Chốt trước ở `PREREGISTRATION_AG.md`. Mọi mục trên chạy trên một cohort duy nhất, 1.167 bộ gen
Typhimurium. Hôm nay mới soi ra `results/seqgraph_data/external_meta.csv` **có cột năm**, 2.463
trên 2.518 bộ gen ngoài, trải từ 1949 tới 2024. Vậy phép thay thế ngoài cohort làm được.

Chia theo mốc 2016 cố định thì thời kỳ gần như trùng với serovar (Anatum 343 bộ gen cũ so với 6 bộ
gen mới, Heidelberg 337 so với 6). Một phép chia như thế đo serovar chứ không đo thời kỳ. Nên mục
này chia **trong từng serovar**, ở trung vị năm của chính serovar ấy. Bảy serovar đủ điều kiện,
24 ô (serovar, chiều, thuoc) có từ 10 ca kháng và 10 ca nhạy.

Gộp cả hai chiều, mô hình họ gene L2:

| | bỏ sót |
|---|---|
| nhánh ngẫu nhiên trong serovar, ngưỡng 0,5 | 0,0481 và 0,0247 |
| nhánh vượt thời kỳ, ngưỡng 0,5 | **0,3508** và 0,0899 |
| nhánh vượt thời kỳ, ngưỡng thần | 0,0438 và 0,0180 |
| luật tra gene | 0,0311 và 0,0135 |

- **AG3 trượt, và trượt rất xa.** Tôi đoán mô hình 30 cột họ gene chịu mức phạt dưới 0,05 như ở nội
  bộ. Gộp lại nó chịu **0,2109**, gấp gần hai lần mức phạt 0,116 của mô hình 4.073 cột ở nội bộ.
  Nên mức phạt thời kỳ **không** phải chuyện số cột, và nội bộ là trường hợp nhẹ, không phải chuẩn.
- **AG2 đạt, và đạt gần trọn.** Ngưỡng thần xóa **98,1 phần trăm** khoảng cách ở chiều khó và
  **100 phần trăm** ở chiều dễ (gộp: 0,2109 còn 0,0035). Ngoài cohort, mức phạt thời kỳ **hầu như
  toàn bộ** là chỗ đặt ngưỡng, không phải 75 phần trăm.
- **AG4 đạt.** Luật bỏ sót ít hơn mô hình khớp ngân sách ở cả hai chiều, cả hai hình phạt.
- **AG5 đạt.** Serovar lệch nhiều nhất cũng là serovar chênh mức nền nhiều nhất: Anatum, cả hai.

### Anatum: một lô mẫu một năm xóa sạch mô hình, và không chạm vào luật

Đây là chỗ đáng xem nhất của cả hai đêm. Anatum, tetracycline:

| nửa | số bộ gen | kháng | tỉ lệ | mang gene `tet` | luật bỏ sót |
|---|---|---|---|---|---|
| sớm, 2002 tới 2015 | 215 | 146 | 0,6791 | 143 | **4** |
| muộn, chủ yếu 2016 | 130 | 1 | 0,0077 | 1 | 0 |

Nửa muộn là 128 bộ gen của riêng năm 2016 cộng hai bộ gen 2017 và 2018. Huấn luyện trên lô ấy thì
mô hình học được rằng Anatum nhạy tetracycline, và nó gọi kháng **không bộ gen nào** ở nửa sớm, bỏ
sót cả **146 ô**. Luật tra gene đọc cùng dữ liệu ấy bỏ sót **4 ô**, vì 143 trong 146 bộ gen kháng
mang một gene `tet`.

Một lô mẫu của một năm đủ xóa sạch mô hình học và không chạm vào luật. Và đây là **mức nền**, đúng
cái giả thuyết tôi đã chôn ở P5 bằng cách đếm thuốc.

### AG1 trượt, 7 trên 24 ô

Tôi chốt trước rằng mô hình mang theo tỉ lệ kháng của thời kỳ **huấn luyện**, như ở mục 14. Ngoài
cohort thì ngược: trong 17 trên 24 ô, tỉ lệ nó gọi kháng gần tỉ lệ của thời kỳ **kiểm** hơn. Ở vài
ô nó trùng khít: Heidelberg tetracycline gọi 0,5000 trên tập có tỉ lệ thật 0,5000; Saintpaul
tetracycline gọi 0,6917 trên 0,6917.

Lý do, đọc sau khi thấy số: trên 30 cột họ gene, quan hệ gene với kiểu hình gần như tất định, nên
mô hình thực chất **là** luật, và tỉ lệ nó gọi bằng tỉ lệ gene, tức bằng tỉ lệ kháng thật. Nó
không dùng tới một tiên nghiệm học được. Chỉ khi thời kỳ huấn luyện gần như không có ca kháng nào
thì nó mới sụp về gọi không, và đó là Anatum.

Vậy cơ chế "mang theo mức nền" là của mô hình nhiều cột trên cohort nội bộ. Điều thay thế được
ngoài cohort là **kết quả**, không phải cơ chế: ngưỡng 0,5 đặt sai, và chỗ cắt lấy lại gần hết.

---

## 19. Đợt AF: hai khuyến nghị cộng lại, và một khuyến nghị phải hẹp lại

Chốt trước ở `PREREGISTRATION_AF.md`. Điều treo số 2 và số 3. Đêm nay sinh ra hai khuyến nghị,
mỗi cái đã đo riêng; chưa ai đo cộng lại, và đợt AB kết luận kết luận trung tâm đứng vững thì lại
so bằng L2. Nếu L1 cộng chỗ cắt đúng mà vượt được luật thì kết luận trung tâm đổ.

Cohort nội bộ, ma trận accessory 4.073 cột, gộp bảy thuốc chính:

| | bỏ sót thời kỳ cũ | báo nhầm | bỏ sót thời kỳ mới | báo nhầm |
|---|---|---|---|---|
| luật tra gene | **0,0702** | 4 ô | **0,0177** | 7 ô |
| L2 ở ngưỡng 0,5 | 0,2639 | 19 ô | 0,1654 | 87 ô |
| L1 ở ngưỡng 0,5 | 0,1259 | 8 ô | 0,1634 | 31 ô |
| L1 khớp ngân sách của luật | 0,1017 | 17 ô | 0,1122 | 55 ô |
| L1 cắt ở phân vị tỉ lệ thật | 0,0969 | 40 ô | 0,1122 | 57 ô |

- **AF1 đạt.** L1 khớp ngân sách vẫn bỏ sót nhiều hơn luật ở cả hai chiều: **42 so với 29 ô** ở
  thời kỳ cũ, **57 so với 9 ô** ở thời kỳ mới. **Kết luận trung tâm của dự án đứng vững, và đứng
  với cả cấu hình mô hình tốt nhất đã biết.** L1 đóng được hai phần ba chỗ thua của L2 (chỗ thua
  38 ô còn 13 ô ở thời kỳ cũ) nhưng không đóng hết.
- **AF2 đạt.** L1 cắt ở phân vị ứng với tỉ lệ kháng thật của thời kỳ cũ bỏ sót 0,0969, cách tỉ lệ
  bỏ sót của chính nó trên chia ngẫu nhiên ở ngưỡng 0,5 (0,1041) có 0,0072, tức **thấp hơn**. Mức
  phạt thời kỳ biến mất với L1 y như với L2.

### Luật cộng mô hình: mô hình không góp được một ô nào

Dự án luôn hỏi "mô hình **thay** luật" mà chưa hỏi "mô hình **cộng** luật". Luật bỏ sót 29 ô ở thời
kỳ cũ, phần lớn là của 18 bộ gen kháng mà trong gene không thấy gì. Phép đo: giữ nguyên mọi ô luật
gọi kháng, rồi thêm k ô có điểm mô hình cao nhất **trong số ô luật gọi nhạy**.

- Với k bằng số ô luật báo nhầm (4 ô ở thời kỳ cũ): vớt được **0 ô**, thêm 4 ô báo nhầm.
- Với k gấp năm (20 ô): vớt được **0 ô**, thêm 20 ô báo nhầm.
- Trong 27 ô kháng của 18 bộ gen ấy mà luật bỏ sót: vớt được **0 ô**.

**AF3 và AF4 đều đạt, theo hướng cực đoan nhất.** Mô hình không chỉ không vượt luật, nó còn không
**giúp** được luật: mọi ô nó gọi thêm đều là báo nhầm. Các ô luật bỏ sót là ô không có cơ chế nào
để thấy, và mô hình accessory cũng không thấy.

### AF5 trượt, và khuyến nghị L1 phải hẹp lại

Tôi chốt trước rằng L1 và L2 khớp ngân sách lệch dưới 5 ô trên cohort ngoài 30 cột họ gene. Ra
**19 ô, và L1 tệ hơn**: 79 ô bỏ sót so với 60 ô của L2, trên 2.350 ca kháng.

Nên khuyến nghị "đổi L2 sang L1" **chỉ đúng cho ma trận nhiều cột** (4.073 cột accessory), nơi L1
giữ 60 cột và bỏ 4.006 cột. Trên ma trận 30 cột họ gene, mỗi cột đều mang cơ chế, và L1 cắt đi thì
mất thật. Câu đúng: *L1 ở C bằng 1 cho ma trận accessory; giữ L2 cho ma trận họ gene.*

---

## 20. Đợt AC: một phần tư cuối không phải thời kỳ, mà là phép so của tôi

Chốt trước ở `PREREGISTRATION_AC.md`. Điều treo số 4, và nó đóng lại.

Mục 14 đo được rằng ngưỡng thần xóa 75 phần trăm mức phạt, còn lại +0,0291 "có thật và chưa giải
thích được". Deck 60 nói thế. Nhưng đọc lại bảng của đợt P thì thấy một chỗ hở trong **phép so của
tôi**: đợt P có một nhánh **cắt cỡ**, cắt tập huấn luyện xuống đúng cỡ của thời kỳ kia nhưng vẫn
lấy bộ gen từ cả hai thời kỳ, để tách riêng phần tệ đi chỉ vì ít dữ liệu. Ở ngưỡng 0,5, ít dữ liệu
một mình đáng **0,0436**. Mà mục 14 lại đem ngưỡng thần của nhánh vượt thời kỳ so với ngưỡng thần
của nhánh ngẫu nhiên **đủ cỡ**: 713 bộ gen huấn luyện so với khoảng 933.

Mười hạt, gộp bảy thuốc, thời kỳ cũ, ở ngưỡng thần:

| nhánh | bỏ sót |
|---|---|
| ngẫu nhiên đủ cỡ, khoảng 933 bộ gen huấn luyện | 0,1259 |
| ngẫu nhiên **cắt cỡ**, 713 bộ gen huấn luyện | 0,1450 |
| vượt thời kỳ, 713 bộ gen huấn luyện | 0,1550 |

- **AC1 đạt.** Cỡ tập huấn luyện đáng **+0,0191 [+0,0094; +0,0303]** ngay cả khi chỗ cắt đã được
  cho không.
- **AC2 đạt.** Khoảng cách so với nhánh **cắt cỡ** là **+0,0099**, dưới 0,015 tôi chốt trước.
- **AC3 đạt.** Khoảng 10 tới 90 phân vị là **[−0,0034; +0,0242]**, có chứa số không.
- **AC4 đạt.** Với L1 ở C bằng 1, khoảng cách là **−0,0010 [−0,0073; +0,0048]**, tức không có gì.

Nên câu đúng là: **hai phần ba của cái một phần tư ấy là cỡ tập huấn luyện, và phần còn lại không
phân định được với không.** Deck 60 slide "Ba phần tư là chỗ cắt" nói 0,029 là "phần thật còn lại,
chưa giải thích được". Đó là **nói quá**, và lỗi là ở phép so của tôi, không phải ở dữ liệu. Bản
đúng: 75 phần trăm là chỗ cắt, 16 phần trăm nữa là cỡ tập huấn luyện, phần còn lại 0,0099 không đo
được.

Một bản phụ 100 hạt, không chốt trước, cho +0,0151 [−0,0061; +0,0327]. Trung bình nhảy 0,005 giữa
10 hạt và 100 hạt, tức **đúng cỡ của thứ đang đo**. Đó là lý do phải viết "không đo được" chứ không
phải "bằng không".

### AC6: một ngưỡng thật thà, không phải ngưỡng thần

Ngưỡng thần đọc đáp án nên nó chỉ là chặn trên. Phép đo dùng được: chia ô của tập kiểm làm hai nửa,
chọn ngưỡng cho F1 cao nhất trên nửa thứ nhất, đọc bỏ sót trên nửa thứ hai, lặp 20 lần mỗi hạt.

| | L2 | L1 |
|---|---|---|
| ngẫu nhiên đủ cỡ | 0,1587 | 0,1297 |
| ngẫu nhiên cắt cỡ | 0,1742 | 0,1357 |
| vượt thời kỳ | 0,1895 | **0,1323** |

**AC6 đạt** (+0,0153, trong khoảng 0,00 tới 0,06 tôi chốt trước). Và với L1, nhánh vượt thời kỳ
**tốt hơn** nhánh cắt cỡ. Vậy với L1 cộng một ngưỡng chọn từ vài chục nhãn của nơi triển khai,
mức phạt thời kỳ không còn gì. Việc này **không** cần biết tỉ lệ kháng từ giám sát dịch tễ, chỉ
cần vài chục nhãn; đó là một đường thứ hai, rẻ hơn, cho khuyến nghị số 3.

### AC5 trượt, và trượt ngược chiều

Tôi đoán các ô bị bỏ sót thêm giàu "ô kháng mà trong gene không thấy gì" gấp từ hai lần mức nền
7,02 phần trăm. Gộp 10 hạt có **3 trên 175 ô**, tức 1,71 phần trăm, **nghèo đi 0,24 lần**. Nên phần
dư không phải các ca khó; nó là các ô bình thường, và dồn vào tetracycline (44 trên 175 ô).

### AC7 trượt

Tôi đoán cỡ tập huấn luyện chiếm từ một nửa chỗ AP tụt. Ra **43,1 phần trăm** (0,0181 trên 0,0421).
Nên với AP, chuyện thời kỳ thật sự còn một phần hơn một nửa, khác với chuyện tỉ lệ bỏ sót. Hai đại
lượng, hai câu trả lời, phải nói riêng.

---

## Đợt AI, 08/12/2026: nửa AP của mức phạt thời kỳ (điều treo số 6)

Chốt trước ở `PREREGISTRATION_AI.md`. Năm dự đoán, **ba trượt**: AI1, AI2, AI4. Script `part_ai.py`,
số `ai_branches.csv`, `ai_precision_recall.csv`, `ai_by_drug.csv`.

### Nghịch lý phải giải

Đợt AC đã tách mức phạt ở **số ô bỏ sót**: cắt cỡ tập huấn luyện đáng 0,0191, phần thời kỳ còn
0,0099 với khoảng chứa số không. Nhưng ở **AP** thì cỡ đáng 0,0181 và thời kỳ còn **0,0239**. Ở
ngưỡng thần khoảng cách gần như bằng không, ở AP nó không. AP tóm cả đường cong; ngưỡng thần là
một điểm. Vậy thời kỳ làm hỏng chỗ nào của bảng xếp hạng.

### Câu trả lời: nó nằm ở recall từ 0,9 trở lên, và chỉ ở đó

Độ chính xác cao nhất đạt được tại từng mức recall, gộp bảy thuốc, 10 hạt, L2:

| recall | đủ cỡ | cắt cỡ | vượt thời kỳ | khoảng cách |
|---|---|---|---|---|
| 0,50 | 0,9903 | 0,9822 | 0,9818 | **0,0004** |
| 0,70 | 0,9773 | 0,9605 | 0,9343 | 0,0262 |
| 0,80 | 0,9548 | 0,9253 | 0,8836 | 0,0417 |
| 0,90 | 0,8161 | 0,7424 | 0,6399 | **0,1025** |
| 0,95 | 0,6085 | 0,5251 | 0,4498 | 0,0753 |
| 0,99 | 0,3010 | 0,2858 | 0,2477 | 0,0381 |

Tại recall 0,50 khoảng cách là **0,0004**, tức mô hình vượt thời kỳ chính xác y như mô hình đã cắt
cỡ. Tại recall 0,95 nó là 0,0753, tức **188 lần** lớn hơn. AI3 đạt, và nó là câu trả lời: 0,0239
kia nằm ở chỗ không ai vận hành. Với L1 thì ngay cả chỗ ấy cũng gần hết: khoảng cách 0,0006 tại
recall 0,50 và 0,0199 tại 0,95, có hai mức recall khoảng cách âm.

### Hai chỗ em đoán sai

**AI1 trượt sát.** Với L1, khoảng cách AP sau khi cắt cỡ là **+0,0026**, và khoảng bootstrap 10 tới
90 phân vị trên cặp (hạt, thuốc) là [+0,0002; +0,0049], **không** chứa số không. Em đoán là chứa.
Phải nói rõ hai chuyện: khoảng 95 phần trăm của cùng phép bootstrap là [−0,0012; +0,0060] và **có**
chứa số không, và khoảng theo phân vị giữa 10 hạt, tức cách đợt AC đã dùng, là [−0,0020; +0,0078]
và cũng chứa. Phép bootstrap trên 70 dòng coi mỗi (hạt, thuốc) là một đơn vị độc lập, mà thuốc thì
cố định qua các hạt, nên nó cho khoảng **hẹp hơn thực tế**. Em chấm theo đúng thống kê đã chốt
trước, nên AI1 trượt; nhưng con số 0,0026 nhỏ hơn 0,0239 của L2 khoảng mười lần.

**AI2 trượt.** Em đoán phần lớn chỗ tụt AP là máy móc do tỉ lệ kháng, nên AUC sẽ tụt dưới một nửa.
AUC tụt **0,0132**, bằng **55 phần trăm** của 0,0239. Vậy hơn một nửa chỗ tụt AP là bảng xếp hạng
xấu đi thật, không phải hiệu ứng tỉ lệ. Em đoán sai về cơ chế, và AI3 mới là chỗ đúng: xếp hạng xấu
đi thật, nhưng xấu ở đuôi.

**AI4 trượt.** Hai thuốc nặng nhất, `AXO` và `FOX`, gánh 42,3 phần trăm chứ không phải từ 60. Mức
phạt AP rải đều bảy thuốc, không dồn vào một hai thuốc.

### AI5: nối AP về lại một quyết định thật

Ở ngân sách gọi kháng bằng đúng số lần luật gọi, trên 413 ô kháng của thời kỳ cũ:

| | luật | đủ cỡ | cắt cỡ | vượt thời kỳ |
|---|---|---|---|---|
| L2 | 29 ô | 56,8 | 63,2 | 67,0 |
| L1 | 29 ô | 42,1 | 43,5 | **42,0** |

Với L1, vượt thời kỳ bỏ sót **ít hơn** nhánh đã cắt cỡ 1,5 ô. Mức phạt thời kỳ ở quyết định thật,
với cấu hình tốt nhất, là **không**.

### Câu đúng cho điều treo số 6

Phần dư AP là thật, hơn một nửa nó là xếp hạng xấu đi chứ không phải hiệu ứng tỉ lệ, **và toàn bộ
nó nằm ở recall từ 0,9 trở lên.** Ở recall 0,5 tới 0,8 mô hình vượt thời kỳ chính xác bằng mô hình
cùng cỡ dữ liệu. Với L1 phần dư còn 0,0026, và ở ngân sách bằng luật thì không còn gì. Điều treo số
6 đóng lại, và nó không đòi khuyến nghị mới nào: hai khuyến nghị đã có, L1 cho ma trận nhiều cột và
đừng báo ở mức 0,5 cố định, là đủ.

---

## Đợt AJ, 08/12/2026: đoán trước cú sụp mà không cần nhãn nào

Chốt trước ở `PREREGISTRATION_AJ.md`. Sáu dự đoán, **một trượt**: AJ4. Script `part_aj.py`, số
`aj_dau_hieu.csv`, `aj_canh_bao.csv`.

### Câu chưa ai hỏi

Dự án đã nói đủ lần rằng luật hơn mô hình. Câu ngược lại: có **đoán trước** được chỗ mô hình sẽ sụp
không. Người triển khai không có nhãn của nơi triển khai, nếu có thì họ đã không cần mô hình. Nhưng
họ có tập huấn luyện của chính họ, và tập ấy đã đủ để nhìn thấy lô Anatum 2016: 1 ca kháng trên 130
bộ gen.

### Dấu hiệu đọc được, rất rõ

Trên 24 ô (serovar, chiều, thuốc) của đợt AG, tương quan Spearman với tỉ lệ bỏ sót của mô hình:

| dấu hiệu | Spearman | khoảng 95 phần trăm |
|---|---|---|
| số ca kháng trong tập huấn luyện | **−0,7645** | [−0,9085; −0,4891] |
| tỉ lệ kháng trong tập huấn luyện | −0,7648 | [−0,9222; −0,4571] |
| số năm trong tập huấn luyện | −0,4016 | [−0,7454; +0,0488] |
| tỉ lệ bộ gen thuộc năm đông nhất | +0,3504 | [−0,1313; +0,7214] |

AJ1 đạt. Tập huấn luyện có bao nhiêu ca kháng là dấu hiệu mạnh nhất, và nó không đòi một nhãn nào
của nơi triển khai.

### Nhưng nó không cứu được mô hình

Luật canh báo "nếu tập huấn luyện có dưới k ca kháng thì dùng luật", gộp 1.152 ô kháng:

| | luôn dùng mô hình | canh báo k=10 | luôn dùng luật |
|---|---|---|---|
| L2 | 288 ô | **131 ô** | **28 ô** |
| L1 | 209 ô | 52 ô | 28 ô |

AJ2 đạt: canh báo cắt được hơn một nửa số ô bỏ sót. AJ3 cũng đạt: nó vẫn tệ hơn luật **4,7 lần**.
Ở k bằng 20 còn 65 ô, ở k bằng 50 còn 57 ô, tức càng nới ngưỡng càng tốt lên, mà nới ngưỡng chỉ có
nghĩa là "dùng luật nhiều hơn". Kết luận trung tâm không lung lay.

### AJ6 và chỗ hẹp của đợt này

Đúng **2** trên 24 ô có dưới 10 ca kháng trong tập huấn luyện, và cả hai là Anatum: `AMP` (17 ô
kháng, mô hình bỏ sót cả 17, luật bỏ sót 2) và `TET` (146 ô, mô hình bỏ sót cả 146, luật bỏ sót 4).
Anatum một mình gánh 163 trên 288 ô mà mô hình bỏ sót, tức **57 phần trăm**. Nên ở k bằng 10, luật
canh báo này thực chất là "luật Anatum", và em gọi đúng tên nó: một mô tả trên chính 24 ô đã dùng
để tìm ra dấu hiệu, không phải một phép kiểm độc lập. Muốn chắc thì phải có cohort thứ ba.

### AJ5 và AJ4

**AJ5 đạt.** Nội bộ, 14 ô của phép chia thời kỳ có từ 21 ca kháng trở lên trong tập huấn luyện
(thấp nhất là `FOX` kiểm thời kỳ mới), nên luật canh báo **không nổ lần nào** ở cohort nội bộ. Dấu
hiệu này là cho triển khai sang serovar khác, không phải cho phép chia thời kỳ nội bộ.

**AJ4 trượt.** Em đoán tỉ lệ bộ gen thuộc năm đông nhất không thêm gì ngoài số ca kháng, vì ô
Anatum đã bị bắt bằng số ca kháng một mình. Trong hồi quy hai dấu hiệu đã chuẩn hóa, hệ số của nó
là **+0,1807 [+0,0426; +0,2471]**, không chứa số không. Vậy "tập huấn luyện dồn vào một năm" có
thêm thông tin thật. Phải kèm một lời cảnh báo: 24 ô, hai dấu hiệu tương quan với nhau, và 10 trên
24 ô là Heidelberg, nên hệ số này mong manh.

---

## Đợt AP, đêm thứ năm: nhãn nhiễu ở phía huấn luyện có phải lý do mô hình thua luật không

Chốt trước ở `PREREGISTRATION_AP.md`. Sáu dự đoán, **năm trượt**, cả năm cùng một hướng. Hai đường
cài đặt độc lập (`part_ap.py`, `code/gr1_audit/recheck_ap.py`) trùng nhau ở mọi con số, kể cả phép
tái lập bắt buộc (12, 49 và 61). Agent trọng tài của đợt này không chạy được; em tự so hai bảng gộp
(`ap_khac_thoi_ky_gop.csv` và `recheck_ap_pooled.csv`): trùng từng ô.

Đợt AH đặt các bộ gen nghi sang một bên **khi chấm**, nhưng chúng vẫn nằm trong tập **huấn luyện**.
Ba cách huấn luyện, cùng một cách chấm (L1, khác thời kỳ, ngân sách bằng luật, chỉ đếm ô sạch):

| | kiểm 2015 và 2016 | kiểm 2017 tới 2022 | gộp |
|---|---|---|---|
| V0, như cũ | 12 | 49 | 61 |
| V1, bỏ 20 bộ gen nghi khỏi tập huấn luyện | 11 | 36 | **47** |
| V2, giữ nhưng sửa nhãn | 11 | 37 | **48** |
| luật tra gene | 2 | 2 | 4 |

Em đoán V1 và V2 lệch không quá 3 ô so với 61. Chúng lệch 14 và 13. Báo nhầm của L1 ở ngưỡng 0,5
giảm một nửa (31 xuống 15), AP sạch tăng 0,012. Lý do em viết trong AP1 ("nhãn nhiễu chỉ đẩy hệ số
chặn") sai cả hai vế: L1 của liblinear không có hệ số chặn để đẩy, và thứ hạng **có** đổi.

Theo luật đọc đã chốt (tụt từ 10 ô trở lên): **một phần chỗ thua là do nhãn**, và câu so sánh ở deck
62 và 63 phải sửa thành **luật 4 ô, mô hình 47 hoặc 48 ô** trên 870 ô kháng sạch. Luật vẫn bỏ sót
ít hơn chừng mười hai lần.

Hiệu ứng là của riêng 20 bộ gen ấy (hậu nghiệm): bỏ 18 bộ gen cũ **khác** rút ngẫu nhiên, 80 lần,
không lần nào xuống dưới 45. Nhánh chia ngẫu nhiên cho cùng hướng ở cả 10 hạt, cả L1 lẫn L2, nên đây
không phải chuyện riêng của cách chia thời kỳ. Và một phần cái các đợt trước gọi là mức phạt thời kỳ
là nhãn nhiễu dồn vào 2015 và 2016: khoảng cách giữa vượt thời kỳ và chia ngẫu nhiên, chiều huấn
luyện cũ, tụt từ 24,3 xuống 14,3 ô khi bỏ 20 bộ gen.

Ba lưu ý của bản kiểm lại: (1) con số 61 phụ thuộc hạt của liblinear (61 tới 65 trên 10 hạt; hạt 0
là đáy), còn mức tụt cùng hạt là 13 tới 16 ô; (2) ép hội tụ thật chặt thì mức tụt còn 9 tới 11 ô,
tức ngưỡng 10 ô của luật đọc nằm sát biên, và theo giao thức đã chốt vẫn là 13 và 12; (3) sklearn
1.9 báo tham số `penalty` sẽ bị bỏ ở bản 1.10, nên giao thức L1 của cả dự án sẽ hỏng khi nâng cấp.

AP6 đạt chỉ vì nó viết cho một chiều: ở chiều kia L2 ngưỡng 0,5 tệ đi (74 lên 85) khi chỉ bỏ 2 trên
713 bộ gen. L2 ở ngưỡng 0,5 rất nhạy với thay đổi nhỏ của tập huấn luyện.

---

## Đợt AQ, đêm thứ năm: lô Anatum năm 2016 là một nguồn nộp khác

Chốt trước ở `PREREGISTRATION_AQ.md`. Bảy dự đoán, **bảy đạt**. Hai đường và trọng tài trùng mọi con
số. Em chốt với mức tin 40 tới 85 phần trăm, kỳ vọng chừng 4 dự đoán đạt; đạt cả bảy, tức em đoán
quá dè dặt.

128 bộ gen Anatum năm 2016 (lô L) đồng nhất trên mọi trục:

| | lô L, 2016 | nhóm sớm E, đến 2015 |
|---|---|---|
| chữ ký nguồn [phương pháp, hãng, chuẩn, năm chuẩn] | [Agar dilution, trống, CLSI, 2018] ở **128 trên 128** | 0 trên 215 mang chữ ký ấy; toàn broth dilution |
| vùng (`geo`) | Oceania, 128 trên 128 | North America ở 50 bộ gen có ghi, 165 trống |
| MLST | ST64 | ST64 |
| mang 0 trên 30 họ gene | 128 trên 128 | 64 trên 215 |
| kháng tetracycline | 0 trên 128 | 146 trên 215 |

Theo luật đọc (AQ1 đạt): mức phạt 0,2109 của đợt AG phải gọi lại là **đổi nguồn nộp**. Năm và nguồn
trùng khít trong Anatum, nên dữ liệu không tách được một tác động thời gian riêng; câu đúng là "chỗ
cắt theo năm ở Anatum thực ra là chỗ đổi nguồn". Em chạy lại đúng phép chia của đợt AG sau khi bỏ
265 bộ gen Oceania (`code/gr1_audit/xac_minh_ag_oceania.py`): **0,0850** gộp, 0,1222 ở chiều khó,
ngang nội bộ. AQ6 đạt theo kiểu "không gene, không kháng": lô L không có ô kháng nào để thử độ nhạy.

Điều treo số 2 đổi từ "hỏi về lô ấy" thành một mô tả cụ thể: nguồn Oceania, agar dilution theo CLSI
2018, khối BioSample SAMN18617587 tới SAMN18618262. Tên người nộp không có trên máy; tra được từ số
BioSample.

Hậu nghiệm: cùng chữ ký ấy có ở **263 bộ gen của năm serovar** (Anatum 130, Enteritidis 76, Infantis
37, Newport 18, Montevideo 2), cả 263 là Oceania, nằm gọn trong hai khối BioSample. Enteritidis 2017
mang nó ở 75 trên 77 bộ gen nhưng không sạch gene. Nhóm sớm E cũng không phải một nguồn: tỉ lệ kháng
tetracycline đi theo lô nộp (lô Thermo 2015 là 65 trên 79, lô 2014 mang mã bài 28784677 là 55 trên
56, phần còn lại 26 trên 80), nên "67,9 phần trăm ở nửa sớm" cũng không phải một mức nền sạch theo
thời gian. Và chuyện treo từ đêm 06/12 (mục D3: mô hình của BV-BRC gọi kháng chloramphenicol ở chừng
250 bộ gen mà lab ghi nhạy) giờ có địa chỉ: đó chính là các bộ gen của nguồn này (129 bản ghi nhạy
của Anatum là 128 bộ gen lô L cộng một bộ năm 2018). Vì sao mô hình ấy sai ở đó thì vẫn chưa biết.

## Đợt AY, đêm thứ tám: khuyến nghị L1 của đợt U dưới phép chọn siêu tham số trung thực

Chốt trước ở `PREREGISTRATION_AY.md`. Bảy dự đoán, **ba trượt** (AY4, AY6, AY7), và hai cái trượt cuối
là hai chỗ đáng giá nhất của đêm. Script `part_ay.py`, đường kiểm thứ hai ở khối "dem thu tam" của
`verify.py`.

Đợt U chọn C bằng cách đo năm điểm lưới trên **chính thời kỳ giữ lại** mà nó dùng để báo cải thiện, và
chỉ cho L2 đúng một điểm (C bằng 1, mặc định). Đợt này quét bảy giá trị C cho cả hai phạt, chọn C bằng
CV 5 phần **chỉ trong thời kỳ huấn luyện**, và chạy năm hạt.

### Khuyến nghị đứng, nhưng con số đã công bố thì lạc quan

| gộp bảy thuốc, kiểm trên thời kỳ cũ | bỏ sót khác thời kỳ | cột khác 0 |
|---|---|---|
| L2 C bằng 1 (mã hiện nay) | 0,2663 | 4.066 |
| L2, C chọn trung thực | 0,3099 | 4.066 |
| L1, C chọn trung thực | **0,1308** | 78 |
| L1, C chọn theo tập đo (mốc lạc quan) | 0,1090 | |
| L1 C bằng 1 (con số đợt U báo) | 0,1259 | 60 |
| luật tra gene (không huấn luyện) | 0,0702 | |

- **AY1 đạt:** L1 chọn trung thực vẫn bỏ sót 0,1308 so với 0,2663 của L2 mặc định. Dòng "đổi sang L1"
  sống sót qua phép chọn trung thực, và sống khá thoải mái.
- **AY2 đạt:** nhưng 0,1308 **tệ hơn** 0,1259 mà đợt U đã báo. Con số công bố là con số của một C được
  chọn khi đã nhìn tập đo.
- **AY3 đạt:** độ lạc quan của phép chọn đúng **0,0218** (0,1308 so với 0,1090), và ở thời kỳ mới cũng
  0,0217. Nên mỗi lần dự án quét một lưới rồi báo điểm tốt nhất, phải trừ đi chừng hai điểm phần trăm.
- **AY5 đạt:** 78 cột khác 0 trung bình, vẫn là một mô hình thưa.
- **AY4 trượt, và trượt ngược chiều em đoán:** L2 với C chọn trung thực **tệ hơn** L2 mặc định (0,3099
  so với 0,2663). CV trong thời kỳ huấn luyện đẩy L2 về C bằng 0,01 hay 0,03 ở bốn trên bảy thuốc, tức
  siết quá tay. Nên câu "một phần của L1 hơn thật ra là C mặc định đặt sai chỗ" **sai**: với L2 thì C
  mặc định đang ở chỗ tốt, và cái hơn của L1 là thật.

### Lưới của đợt U cụt một đầu

Đợt U quét C từ 0,01 tới 1 và lấy điểm cuối cùng, tức điểm biên. Quét rộng ra thì vùng tốt nằm **bên
kia** biên ấy:

| L1, kiểm trên thời kỳ cũ | C=0,1 | C=0,3 | C=1 | C=3 | C=10 |
|---|---|---|---|---|---|
| bỏ sót khác thời kỳ | 0,3099 | 0,1550 | 0,1259 | **0,1162** | **0,1162** |
| khoảng cách so với chia ngẫu nhiên | +0,0988 | +0,0339 | +0,0170 | **+0,0058** | +0,0092 |

Nên lời cảnh báo mà đợt U tự ghi ("lưới chỉ có bốn điểm, mức tối ưu thật có thể nằm giữa 1 và 0,1")
chỉ sai hướng: nó nằm giữa 1 và 10. Với L1 ở C bằng 3, mức phạt vượt thời kỳ gần như biến mất hẳn
(+0,0058), chứ không phải tụt 81 phần trăm.

### AY6 trượt: các con số "tất định" không tái lập đúng từng ô

Em đoán các ô khác thời kỳ của bảng đợt P tái lập chính xác, vì phép đo vượt thời kỳ không có hoán vị
ngẫu nhiên nào. Thực tế em được 0,2663 ở thời kỳ cũ (đợt P và U báo 0,2639) và 0,1634 ở thời kỳ mới
(đợt P báo 0,1654). Lệch đúng **một ô** mỗi bên, và nguyên nhân là của chính em: để so công bằng giữa
hai phạt em dùng `solver="liblinear"` cho cả L2, còn `part_u.py` để sklearn tự chọn `lbfgs`. Hai bộ
giải cho hai nghiệm hơi khác nhau trên 4.073 cột.

Bài học không phải "số sai" mà là: một con số bỏ sót gộp bảy thuốc ở cohort này **lung lay một ô chỉ
vì đổi bộ giải**, nên không nên báo nó tới bốn chữ số thập phân.

### AY7 trượt, và đây là chỗ nặng nhất của đêm

Em đoán tỉ lệ bỏ sót chia ngẫu nhiên của L2 ở thời kỳ cũ biến thiên không quá 0,02 qua năm hạt. Thực tế:

| hạt | 20261208 | 1 | 2 | 3 | 4 |
|---|---|---|---|---|---|
| ô bỏ sót | 53 | 59 | 67 | 63 | 63 |
| tỉ lệ | 0,1283 | 0,1429 | 0,1622 | 0,1525 | 0,1525 |

Biên độ **0,0339**, gấp rưỡi điều em đoán. Và hai con số mà dự án đã công bố cho **cùng một ô** nằm gọn
trong khoảng ấy: đợt P báo 0,1356, đợt U báo 0,1477. Chúng không mâu thuẫn nhau; chúng chỉ là hai hạt.

Hệ quả thì rộng: "khoảng cách thời kỳ" của dự án là hiệu của một con số vượt thời kỳ (tất định tới một
ô) trừ một con số chia ngẫu nhiên (lung lay ±0,017). Mọi lần dự án báo khoảng cách ấy tới bốn chữ số
thập phân, nó đang báo một chữ số mà dữ liệu không đỡ nổi. Cái không đổi là **thứ hạng**: khoảng cách
của L2 nằm quanh 0,12 ở mọi hạt, của L1 quanh 0,01 tới 0,02, và luật tra gene thì không có khoảng cách
nào.

### Đọc theo luật đã chốt

Luật chốt trước: AY1 đạt và AY3 nhỏ thì giữ dòng bàn giao, chỉ thêm con số trung thực. AY3 ra đúng
0,0218, tức bằng ngưỡng em gọi là "lớn", nên em viết lại dòng ấy cho chặt:

> Đổi phạt của hồi quy logistic trên đặc trưng accessory từ L2 sang **L1**, và **chọn C bằng CV trong
> tập huấn luyện** chứ không lấy một giá trị cố định. Với lưới 0,01 tới 10, cách ấy cho bỏ sót vượt
> thời kỳ 0,1308 ở thời kỳ cũ (so với 0,2663 của L2 mặc định). Con số 0,1259 mà đợt U báo là của một C
> chọn sau khi nhìn tập đo; con số trung thực là 0,1308. Vùng C tốt nằm ở 1 tới 10, không phải dưới 1.

Và một dòng mới cho mọi bảng của dự án: con số chia ngẫu nhiên phải báo kèm biên độ qua ít nhất năm
hạt, hoặc làm tròn tới hai chữ số thập phân.

## Đợt BB, đêm thứ chín: mức phạt thời kỳ là chuyện ngưỡng hay chuyện phạt L2

Chốt trước ở `PREREGISTRATION_BB.md`. Bảy dự đoán, **hai trượt** (BB1, BB4), và BB4 là một phép tái lập
chứ không phải phép thử mới. Script `part_bb.py`.

Dự án có hai lời giải thích cho cùng một hiện tượng. Đợt Y nói 75 phần trăm mức phạt là chuyện đặt
ngưỡng; đợt AY đêm qua nói đổi sang L1 thì mức phạt gần như biến mất. Đợt này đặt ba cấu hình cạnh bốn
ngưỡng để tách chúng ra.

### Bảng chính, bỏ sót gộp bảy thuốc, kiểm trên thời kỳ cũ

| cấu hình và ngưỡng | chia ngẫu nhiên | vượt thời kỳ | mức phạt |
|---|---|---|---|
| L2 C bằng 1, ngưỡng 0,5 | 0,1477 | 0,2663 | **+0,1186** |
| L2, ngưỡng thần | 0,1138 | 0,1501 | +0,0363 |
| L2, cắt khớp nền huấn luyện | 0,2688 | 0,2857 | +0,0169 |
| L2, cắt khớp nền thật | 0,1065 | 0,1453 | +0,0388 |
| L1 C trung thực, ngưỡng 0,5 | 0,1090 | 0,1308 | +0,0218 |
| L1 C trung thực, ngưỡng thần | 0,1017 | 0,1017 | +0,0000 |
| L1 C bằng 3, ngưỡng 0,5 | 0,1090 | 0,1162 | +0,0072 |
| luật tra gene | 0,0702 | 0,0702 | 0 |

### BB1 trượt, và chỗ trượt là chỗ em đặt câu hỏi sai

Em đoán **phần ngưỡng** của L1 nhỏ hơn 75 phần trăm mà đợt Y báo cho L2, nghĩ rằng nếu L1 không có mức
phạt thì lời giải thích bằng ngưỡng phải là tính chất riêng của L2. Thực tế phần ngưỡng của L1 là
**100 phần trăm**: mức phạt của nó, vốn đã nhỏ (0,0218), biến mất **sạch** khi đổi ngưỡng.

Nên câu hỏi em đặt sai. "Phần ngưỡng" là một tỉ lệ, và một tỉ lệ của một lượng gần bằng không thì không
nói được gì. Điều thật sự khác nhau là **độ lớn tuyệt đối**: L2 để lại +0,0363 sau khi chữa ngưỡng, L1
để lại 0. Lời giải thích của đợt Y không sai, nó chỉ chưa đủ: ngưỡng giải thích hết phần phạt của cả
hai, nhưng L2 còn một phần **không** phải ngưỡng mà L1 thì không có.

### BB4 trượt sát nút, và đó là một chỗ đáng ghi

Đợt Y báo ngưỡng thần bỏ đi **75 phần trăm** mức phạt của L2. Em tính lại được **69,4 phần trăm**, dưới
cái ngưỡng 70 em chốt. Lệch là vì hai chỗ: em lấy trung bình xác suất qua ba hạt cho nhánh chia ngẫu
nhiên, còn đợt Y dùng một hạt; và "ngưỡng thần" của em chọn theo F1 lớn nhất, đợt Y không ghi rõ tiêu
chí. Nên con số 75 phần trăm nên được đọc là "khoảng bảy phần mười", đúng tinh thần điều AY7 đêm qua đã
chỉ ra về chữ số thập phân.

### Hai cách cắt triển khai được, và một cái bẫy

- **BB2 đạt nhưng là một cái bẫy.** Cắt sao cho tỉ lệ dự đoán dương bằng nền của **thời kỳ huấn luyện**
  đưa mức phạt của L2 từ +0,1186 xuống +0,0169. Nhưng nhìn con số tuyệt đối thì cả hai nhánh đều **tệ
  đi**: bỏ sót vượt thời kỳ 0,2857 so với 0,2663 ở ngưỡng 0,5. Khoảng cách nhỏ lại vì hai bên cùng tụt,
  chứ không phải vì bên kém được kéo lên. Đây đúng là kiểu con số mà một bảng chỉ có cột "mức phạt" sẽ
  khoe ra và giấu mất.
- **BB3 đạt và là cách chữa thật.** Cắt sao cho tỉ lệ dự đoán dương bằng nền **thật của nơi triển
  khai** đưa bỏ sót vượt thời kỳ từ 0,2663 xuống **0,1453**, và mức phạt còn +0,0388. Cách này chỉ cần
  biết tỉ lệ kháng ở nơi triển khai, không cần nhãn từng mẫu, nên nó dùng được.

### Ba dự đoán còn lại

- **BB5 đạt:** AP của L1 chỉ tụt 0,0158 qua ranh giới thời kỳ, so với 0,0369 của L2. Thứ L1 học được
  gần như không mất gì khi đổi thời kỳ.
- **BB6 đạt:** ở cả bốn ngưỡng, L1 bỏ sót ít hơn L2 ở thời kỳ cũ, không có ngoại lệ.
- **BB7 đạt:** không cấu hình nào ở ngưỡng nào xuống dưới 0,0702 của luật tra gene; tốt nhất là 0,0896.
  Sau chín đêm và hai lần sửa mô hình, luật không huấn luyện vẫn hơn.

### Đọc theo luật đã chốt

Luật chốt trước nói: BB1 đạt thì câu "75 phần trăm là chuyện ngưỡng" là tính chất của L2. BB1 trượt, nên
em viết câu đúng như sau: **mức phạt thời kỳ của cả hai cấu hình đều là chuyện ngưỡng, nhưng L2 để lại
một phần không chữa được bằng ngưỡng còn L1 thì không.** Và dự án có một cách chữa triển khai được, là
cắt theo nền kháng thật của nơi triển khai.

## Đợt BG, đêm thứ mười: chiều bất đối xứng của đợt P là tính chất của cấu hình, không phải của dữ liệu

Chốt trước ở `PREREGISTRATION_BG.md`. Sáu dự đoán, **không trượt cái nào**; BG3 đã khai trước là không
phải phép thử mới. Script `part_bg.py`, đọc lại bảng của đợt BB và đếm thêm hai đại lượng trên ma trận
họ gene, không chạy lại mô hình nào.

Điều đọc thứ hai của đợt P được chép khắp dự án: *"454 bộ gen của đợt cũ dạy được về đợt mới, còn 713
bộ gen của đợt mới thì không dạy được về đợt cũ"*, dựa trên mức phạt +0,1732 ở thời kỳ cũ so với
+0,0088 ở thời kỳ mới, tức bất đối xứng `A` chừng +0,164.

### `A` đổi dấu khi đổi cấu hình

| cấu hình | ngưỡng 0,5 | ngưỡng thần | cắt nền huấn luyện | cắt nền thật |
|---|---|---|---|---|
| L2 C bằng 1 | **+0,1108** | trừ 0,0011 | trừ 0,0205 | **+0,0151** |
| L1 C trung thực | trừ 0,0412 | trừ 0,0591 | trừ 0,0153 | trừ 0,0503 |
| L1 C bằng 3 | trừ 0,0538 | trừ 0,0762 | trừ 0,0173 | trừ 0,0669 |

- **BG1 đạt:** với L1 chọn C trung thực ở ngưỡng 0,5, `A` là **âm** (trừ 0,0412): chiều bất đối xứng
  **lật** so với đợt P.
- **BG5 đạt:** trong mười hai ô, **mười ô âm và hai ô dương**, và cả hai ô dương đều là L2.
- **BG6 đạt:** trị tuyệt đối của `A` lớn nhất đúng ở L2 ngưỡng 0,5, tức đúng cấu hình mà đợt P dùng.
- **BG2 đạt:** với L2 ở cắt khớp nền thật, `|A|` còn 0,0151, dưới một nửa của 0,1108.

### Dữ liệu có một chút bất đối xứng, nhưng nhỏ hơn một bậc

Hai đại lượng không qua mô hình:

- **BG4 đạt, nhưng sát:** tỉ lệ bộ gen kháng có kiểu gene chưa từng thấy ở thời kỳ kia là **0,2333** ở
  thời kỳ cũ và **0,2031** ở thời kỳ mới. Đúng chiều đợt P đoán, chênh 0,03. Ở nhóm bộ gen **nhạy** thì
  ngược lại (0,0090 so với 0,0154).
- Tỉ lệ kháng gộp bảy thuốc: 0,1321 ở thời kỳ cũ và 0,1026 ở thời kỳ mới, chênh +0,0295. Đây chính là
  nguồn của ngưỡng lệch mà đợt Y chỉ ra.
- **BG3, không phải phép thử mới:** luật tra gene bỏ sót 0,0702 ở thời kỳ cũ so với 0,0177 ở thời kỳ
  mới, nên tập kiểm cũ khó hơn ở mọi mốc.

### Đọc theo luật đã chốt

Luật chốt trước: BG1 hoặc BG5 đạt thì điều đọc thứ hai của đợt P là tính chất của **cấu hình mô hình**.
Cả hai đạt, nên câu phải viết lại:

> Với hồi quy logistic phạt L2 ở C bằng 1 và ngưỡng 0,5, mức phạt khi vượt thời kỳ nặng hơn hẳn ở thời
> kỳ cũ. Chiều ấy **lật** khi đổi sang L1 hoặc khi hiệu chỉnh ngưỡng, nên nó không phải là câu "đợt cũ
> dạy được đợt mới". Dữ liệu có nghiêng theo chiều ấy, nhưng chỉ 0,03 trên đại lượng kiểu gene chưa
> từng thấy và 0,0295 trên tỉ lệ kháng, tức nhỏ hơn +0,164 một bậc.

Nói cách khác: thứ đợt P đo được chủ yếu là một mô hình dày đặc mang ngưỡng của nền thấp sang nền cao,
đúng như đợt Y đã bắt đầu nói và đợt AY với BB nói hết.

## Đợt BK, đêm thứ mười hai: mô hình thưa chọn cột nào, và không gian đặc trưng không có beta lactamase

Chốt trước ở `PREREGISTRATION_BK.md`. Sáu dự đoán, **bốn trượt** (BK1, BK2, BK4, BK6). Script
`part_bk.py`. Nhưng đêm nay chỗ đáng kể nhất không nằm ở phần chấm, mà ở điều em thấy khi đi tìm lý do
mình sai.

### Mô hình thưa **không** tìm lại danh mục

Em đoán rằng nếu lời giải thích "loãng điểm" của đợt T đúng thì L1, chỉ dùng chừng 78 cột, phải chọn
đúng các cột cơ chế. Nó không chọn:

| thuốc | cột khác 0 của L1 | cột cơ chế được chọn với hệ số dương | cột hệ số lớn nhất |
|---|---|---|---|
| AMP | 139 | **không cột nào** | `CKP39_24515` |
| AUG | 85 | **không cột nào** | `FKE51_24750` |
| AXO | 73 | **không cột nào** | `merT` |
| FOX | 60 | **không cột nào** | `FKE51_24750` |
| CHL | 77 | `floR` | `merT` |
| FIS | 120 | `sul2`, `sul1` | `CFE76_24815` |
| TET | 168 | `tet(A)`, `tet(G)`, `tet(B)` | `tet(B)` |

**BK1 trượt** (chỉ 1 trên 7 thuốc có cột lớn nhất là cột cơ chế), **BK6 trượt** (chỉ 3 trên 7 thuốc
chọn được một cột cơ chế), **BK2 trượt** (trung vị tỉ lệ cột AMR là 0). **BK3 đạt** (L1 vẫn chứa nhiều
cột cơ chế trong top 20 hơn L2) và **BK5 đạt** (6 cột cơ chế khác nhau, đúng trong khoảng đã chốt).

**BK4 trượt theo chiều ngược:** tỉ số thiếu hụt điểm của L1 là 0,293 còn của L2 là 0,633, tức mô hình
thưa thiếu hụt **nặng hơn**. Hợp lý khi nghĩ lại: dùng ít cột thì mất một cột đau hơn.

### Và đây là lý do, lần đầu dự án có một lời giải thích cơ chế

Đi tìm xem vì sao bốn thuốc beta lactam không chọn được cột cơ chế nào, em đếm lại cột:

> Trong **toàn bộ 18.125 cột** của ma trận accessory có **đúng một** cột beta lactamase: `blaTEM`. Nó
> có mặt ở **1 trên 1.167** bộ gen, nên phép lọc tần suất (1 tới 99 phần trăm) loại nó. Trong 4.073
> cột mà mọi mô hình của dự án được huấn luyện, **không có một cột beta lactamase nào**.

Không có `blaCMY`, không `blaCARB`, không `blaHERA`, không `blaFOX`. Với AMP, AUG, AXO và FOX, mô hình
**không có gì để nhìn**: nó buộc phải đoán kháng beta lactam qua các cột đi kèm, và các cột nó chọn
đúng là như thế, `merT` và `merA` (kháng thủy ngân, dấu của plasmid) cùng các mã locus không tên.

Hậu nghiệm, mức phạt thời kỳ tách theo đúng ranh giới ấy:

| thuốc | cột cơ chế trong ma trận | mức phạt thời kỳ (L2, ngưỡng 0,5) |
|---|---|---|
| FIS | 2 | +0,0700 |
| CHL | 1 | +0,0816 |
| TET | 3 | +0,1183 |
| AMP | **0** | +0,1340 |
| FOX | **0** | +0,2857 |
| AUG | **0** | +0,2963 |
| AXO | **0** | +0,3077 |

Ba thuốc **có** cột cơ chế phạt trung bình +0,0900; bốn thuốc **không có** phạt trung bình +0,2559, và
hai nhóm **tách hoàn toàn**. Xương sống plasmid đổi giữa hai thời kỳ, cơ chế thì không, nên mô hình
nào phải mượn plasmid làm đại diện cho gene sẽ gãy khi đổi thời kỳ.

Đây là quan sát **hậu nghiệm**, chỉ bảy thuốc, không có ý nghĩa thống kê, và em không chốt trước. Nhưng
sau bốn giả thuyết chết (P5, R, T, W) thì đây là lần đầu dự án có một lời giải thích **cơ chế** cho mức
phạt thời kỳ, và nó kiểm được: chỉ cần thêm các cột beta lactamase vào ma trận rồi chạy lại. Đó là việc
cho một đêm sau, chốt trước.

## Đợt BM, đêm thứ mười hai: mô hình có góp thêm được gì lên trên luật không

Chốt trước ở `PREREGISTRATION_BM.md`. Sáu dự đoán, **một trượt** (BM5); BM1 đã khai trước là được
thông tin một phần từ đợt AF. Script `part_bm.py`.

| ô sai gộp bảy thuốc | thời kỳ cũ | thời kỳ mới |
|---|---|---|
| luật một mình | **34** | **15** |
| luật cộng mô hình, cộng điểm, vượt thời kỳ | 34 | 25 |
| luật cộng mô hình, chỉ được lật ô luật nói nhạy | 38 | 23 |
| luật cộng mô hình, chia ngẫu nhiên | 36 | 19 |

- **BM1 đạt:** cộng điểm cho **đúng** 34 ô sai, y hệt luật một mình, ở thời kỳ cũ. **BM2 đạt** (36 so
  với 34 ở nhánh chia ngẫu nhiên). **BM3 đạt** (cách chỉ lật ô nhạy *thêm* 12 ô sai chứ không bớt).
- **BM5 trượt:** không thuốc nào mà cộng điểm bớt được 3 ô sai. Nó không bớt được ô nào ở đâu cả.
- **BM6 đạt tuyệt đối:** khi đưa dự đoán của luật vào làm một cột, **hệ số của chính cột ấy là hệ số
  dương lớn nhất ở 7 trên 7 thuốc** của thời kỳ cũ (13 trên 14 gộp cả hai thời kỳ), với độ lớn 7,7 tới
  9,5 trong khi cột accessory lớn nhất chỉ 0,15 tới 1,4. Mô hình, khi được cho luật, dùng luật và coi
  mọi thứ còn lại gần như là nhiễu.
- **BM4 đạt:** phần thêm AP là +0,0211 ở thời kỳ cũ và +0,0090 ở thời kỳ mới.

### Đọc theo luật đã chốt

BM1 và BM3 đạt, nên câu cho bản bàn giao là: **trên dữ liệu này, trong không gian accessory của chính
dự án, mô hình không thêm được gì lên trên một danh mục gene đúng.** Câu ấy nay đã được thử với cả L2
(đợt AF) lẫn L1 thưa có C chọn trung thực (đợt này), và với cả ba cách gộp. Lời cảnh báo kèm theo thì
đợt BK vừa làm mạnh thêm: không gian accessory ấy **không có cột beta lactamase**, nên "mô hình không
thêm được gì" có thể một phần là vì mô hình không được cho thứ cần nhìn.

## Đợt BN, đêm thứ mười ba: giả thuyết của chính em đêm qua, và nó bị bác

Chốt trước ở `PREREGISTRATION_BN.md`. Sáu dự đoán, **ba trượt** (BN1, BN2, BN5), và cái trượt đầu là
cái quan trọng nhất. Script `part_bn.py`.

Đêm qua đợt BK thấy ma trận accessory không có cột beta lactamase nào, và mức phạt thời kỳ tách hoàn
toàn theo ranh giới "có cột cơ chế hay không". Em đã ghi rõ đó là hậu nghiệm và kiểm được trong một
tối. Đêm nay em kiểm, bằng một thiết kế chéo giữa **số chiều** và **có cơ chế**:

| mức phạt bốn thuốc beta lactam, L2, thời kỳ cũ | có cột bla | không có |
|---|---|---|
| nhiều chiều | (c) accessory cộng tám cột: **+0,1754** | (a) accessory: **+0,1754** |
| ít chiều | (b) ba mươi cột: **+0,0000** | (d) hai mươi hai cột: **+0,0409** |

### BN1 trượt, và trượt tuyệt đối

Thêm tám cột beta lactamase vào ma trận accessory đổi mức phạt **đúng 0,0000**. Không một phần nghìn.
Gộp bảy thuốc cũng vậy: +0,1186 trước và sau. **Giả thuyết đêm qua, đọc như một nguyên nhân, sai.**

- **BN2 trượt sát:** bỏ tám cột khỏi ma trận 30 cột làm mức phạt bốn thuốc beta lactam tăng từ 0,0000
  lên **+0,0409**, dưới ngưỡng 0,05 em chốt. Nên ở không gian ít chiều thì cơ chế **có** vai trò, chỉ
  nhỏ hơn em đoán.
- **BN5 trượt:** trong thiết kế chéo, hiệu của **số chiều** là +0,1550 còn hiệu của **cơ chế** chỉ
  +0,0205. Số chiều áp đảo.
- **BN3 đạt:** ở không gian 4.081 cột, L1 vẫn chọn cột beta lactamase với hệ số dương ở **cả bốn**
  thuốc (`blaTEM` 6,91 cho AMP; `blaCMY` 4,32 cho AUG; 3,94 cho AXO; 5,04 cho FOX). Nhưng L1 vốn đã
  gần như không bị phạt (+0,0058), nên việc nó chọn được không cứu được L2.
- **BN4 đạt** (ba thuốc đối chứng đổi đúng 0,0000), **BN6 đạt** (không không gian nào xuống dưới
  0,0702 của luật; thấp nhất là 0,0775).

### Chỗ em nhầm nằm ở đâu

Bốn thuốc beta lactam cũng chính là bốn thuốc **ít ca kháng nhất** ở thời kỳ cũ:

| thuốc | ca kháng | mức phạt | cột cơ chế |
|---|---|---|---|
| FOX | 21 | 0,2381 | 0 |
| AXO | 26 | 0,3077 | 0 |
| AUG | 27 | 0,2963 | 0 |
| CHL | 49 | 0,0612 | 1 |
| TET | 93 | 0,0968 | 3 |
| AMP | 97 | 0,0928 | 0 |
| FIS | 100 | 0,0700 | 2 |

Tương quan hạng Spearman với mức phạt: số ca kháng **trừ 0,679**, số cột cơ chế **trừ 0,571**. Hai biến
trùng nhau gần hết trên bảy điểm, và em đã đọc biến sai làm nguyên nhân. Phép thử đêm nay tách được
chúng ra, và câu trả lời là: **không phải cột cơ chế**.

### Phải sửa gì ở deck 71 và bản bàn giao

Deck 71 và phần bổ sung đêm thứ mười hai của `BAN_GIAO_canon.md` trình bày chuyện thiếu cột beta
lactamase như "lần đầu dự án có một lời giải thích cơ chế". Câu ấy **phải rút**. Thứ còn đúng:

1. Ma trận accessory thật sự không có cột beta lactamase nào (sự thật về dữ liệu, không đổi).
2. Ở không gian ít chiều, bỏ các cột ấy đi làm mức phạt bốn thuốc beta lactam tăng từ 0 lên +0,0409.
3. Ở không gian nhiều chiều, thêm chúng vào **không** đổi gì, vì L2 trải trọng số bất kể.
4. Mức phạt vẫn là hiện tượng của **L2 trên không gian nhiều chiều**, đúng như đợt AY, BB và BG đã nói.
5. Mức phạt theo thuốc tương quan mạnh hơn với **số ca kháng** (ít ca thì phạt nặng) so với với cột cơ
   chế.

---

## Đợt BQ, đêm thứ mười bốn: bản kiểm toán nhóm ngưỡng nằm trên đĩa một tuần mà không ai đọc

Chốt trước ở `gr1_audit_20261208/PREREGISTRATION_BQ.md`, viết trước khi mở bất cứ console nào. Mười dự
đoán, **hai trượt** (BQ6, BQ7). Cả mười **không** tính là phép thử mới, vì đáp án đã nằm trên đĩa từ
07/12, đúng luật đã dùng cho mười hai dự đoán ở đêm thứ năm.

**Chuyện gì đã xảy ra.** `KIEM_TOAN_VI.md` ghi nhóm W, Y, Z, AA không chạy vì hết hạn mức. Thật ra kiểm
toán viên đã viết mười hai tệp mã và chạy chín phần (C1 tới C7b) trong khoảng 17:54 tới 18:48 ngày 07/12,
rồi hết hạn mức trước khi viết báo cáo; console nằm ở `gr1_audit_20261208/thr_yab_*`. Đêm nay em đọc hết,
và chỗ nào kiểm toán viên nói khác bản gốc thì em tính lại bằng đường thứ ba (`code/gr1_audit/xac_minh_bq.py`,
Jaccard tự tính bằng tích ma trận, không dùng mã của bên nào).

| phần | bản gốc nói | kiểm toán viên | em tính lại |
|---|---|---|---|
| C1, W1 | bộ gen cũ gần đám mây mới hơn 26 phần trăm (0,74) | 0,7448; dưới 1 ở 2.000 trên 2.000 lần rút | không cần |
| C1, X2 | ca bỏ sót gần đám mây kháng của chính thời kỳ hơn (0,79) | 0,791 theo cách gốc, **2,223** nếu chỉ bỏ chính nó | 0,791 và **2,223**; cách gốc bỏ cả nhóm, là lỗi mã |
| C1b | chưa đo theo hiệu | ô kháng cũ xa thêm +0,0624, mới +0,0294 | +0,0619 và +0,0296 |
| C2, Y | +0,1162; +0,0291; 75 phần trăm; AP tụt 0,042 | tái lập đúng; 75 phần trăm thành 48 tới 77 tùy cách so | không cần |
| C4, Z | AP của L1 hơn 0,0627 | tái lập; riêng bỏ sót thì trong nhiễu | không cần |
| C5, AA | cắt phân vị theo tỉ lệ thật thì mức phạt +0,0073, "biến mất" | nhánh ngẫu nhiên lấy từ lần rút thứ hai; cùng cắt thì +0,0292 (100 hạt) | +0,0295 ở cũ, +0,0256 ở mới, 0 trên 10 hạt dưới 0 |
| C5b | "đừng đoán tỉ lệ từ dữ liệu" | EM sau Platt lấy lại 84 phần trăm, BBSE 64 | **76** và **59** phần trăm; chiều mới báo nhầm 87 lên 171 và 151 |
| C6 | lbfgs ở `tol` mặc định | dừng sớm, điểm lệch tới 0,42; số ô đổi tối đa 3 | 109 thành 112, 84 thành 85 |
| C7 | chỉ đếm bỏ sót | tổng lỗi thua +42,1 ở cũ, +46,1 ở mới | +40,6 và +46,2 |

Phần trăm "lấy lại" của em thấp hơn của kiểm toán viên vì hai bên tính mốc khác nhau: em lấy mốc là cắt ở
tỉ lệ thật với 60 ô bỏ sót, kiểm toán viên ở C5b lấy 64.

**Một phép kiểm miễn phí trên đĩa** (`ay_luoi.csv`, đêm thứ tám; không phải dự đoán): tính tổng lỗi trên cả
lưới C thì sự đối xứng ở mục C7 chỉ có với L2 quanh C bằng 1 tới 3 (+43,0 và +40,8 ô ở C bằng 1). Ở C bằng
0,01 L2 thua +27,6 và +5,2. Với L1 thì ngược hẳn: ở C bằng 3, chiều kiểm thời kỳ cũ −2,8 ô, chiều kiểm thời
kỳ mới **+50,8** ô.

| dự đoán | kết quả |
|---|---|
| BQ1, mọi con số đầu đề tái lập | **đạt** |
| BQ2, khi hội tụ khoảng cách vẫn từ 0,08 | **đạt**: +0,1259 ở hạt gốc, +0,1195 trung bình sáu hạt |
| BQ3, phần của chỗ cắt vẫn trong 60 tới 90 phần trăm | **đạt**: 71,2 và 72,1 |
| BQ4, khi hội tụ AP của L1 vẫn hơn từ 0,03 | **đạt**: 0,9535 so với 0,8942 |
| BQ5, EM gồm cả ô trung gian vẫn dưới 10 phần trăm | **đạt**: 1 ô, 2,8 phần trăm |
| BQ6, EM sau Platt lấy lại dưới một nửa | **trượt**: 76 phần trăm (kiểm toán viên 84) |
| BQ7, BBSE dưới một nửa | **trượt**: 59 phần trăm (kiểm toán viên 64) |
| BQ8, đếm tổng lỗi thì phần của chỗ cắt dưới 75 phần trăm | **đạt**: 39,9 |
| BQ9, tỉ số W1 dưới 1 ở từ 95 phần trăm lần rút | **đạt**: 2.000 trên 2.000 |
| BQ10, đo theo hiệu thì thời kỳ cũ xa thêm nhiều hơn | **đạt**, sát ở mọi bộ gen (+0,0406 so với +0,0384), rõ ở ô kháng (+0,0619 so với +0,0296) |

**Chấm lại một dự đoán cũ.** X2 (chốt trong `part_w4.py`) từng ghi **đạt**; với cách đo đúng nó **trượt**
(2,223 không thấp hơn 1,952). Đó là một phép thử thật, nên số trượt thật tăng một.

**Kiểm toán viên còn tính một thứ đáng giữ** (C6 phần 4): nếu tỉ lệ đưa vào lấy từ một mẫu giám sát cỡ m
bộ gen mỗi thuốc, cắt ở phân vị cho bỏ sót 0,185 với m bằng 100, 0,169 với 200, 0,156 với 454, so với 0,1453
khi biết đúng tỉ lệ. Và nó rất nhạy với ước thấp: nhân tỉ lệ thật với 0,8 thì bỏ sót về 0,2518, gần bằng
ngưỡng 0,5.

---

## Đợt BR, đêm thứ mười bốn: ở chỗ cắt bằng nhau, mô hình đang khuyến nghị bị phạt thật ở chiều xuôi thời gian

Chốt trước ở `PREREGISTRATION_BR.md`. Ba dự đoán, **một trượt** (BR1). Kiểm nhất quán trước khi chấm: ở
ngưỡng 0,5, cả 50 ô thuốc nhân cấu hình nhân chiều trùng đúng bảng của đợt BN và BO.

| cấu hình | chiều | phạt bỏ sót ở 0,5 | phạt ở chỗ cắt bằng nhau |
|---|---|---|---|
| nội bộ, accessory, L1 chọn C | kiểm cũ | +0,0145 | **+0,0000** (38 so với 38) |
| nội bộ, accessory, L1 chọn C | kiểm mới | +0,0472 | **+0,0650** (65 so với 32) |
| ngoài, 30 cột, L2 C bằng 1 | kiểm cũ | +0,0245 | +0,0090 |
| ngoài, 30 cột, L2 C bằng 1 | kiểm mới | +0,0307 | +0,0058 |
| ngoài, 30 cột, L1 chọn C | kiểm cũ | +0,0292 | +0,0165 |
| ngoài, 30 cột, L1 chọn C | kiểm mới | +0,0219 | +0,0012 |
| tham chiếu (BQ): nội bộ, accessory, L2 C bằng 1 | kiểm cũ; kiểm mới | +0,1186; +0,0079 | +0,0295; +0,0256 |

- **BR1 trượt.** Với L1 nội bộ hai chiều cách nhau **0,0650** ở chỗ cắt bằng nhau, xa hơn cả ở 0,5
  (0,0327).
- **BR2 đạt.** Bốn ô ngoài cohort nằm trong 0,0012 tới 0,0165.
- **BR3 đạt.** Năm trên sáu ô dương; ô thứ sáu (L1 nội bộ, kiểm cũ) đúng bằng 0.

**Đọc theo luật đã chốt cho trường hợp BR1 trượt:** với mô hình đang khuyến nghị, bất đối xứng **không**
phải chuyện chỗ cắt, và phần thời kỳ thật nằm ở **chiều xuôi thời gian**, chiều duy nhất có nghĩa khi
triển khai. L1 huấn luyện trên 2015 và 2016 rồi kiểm 2017 tới 2022, gọi kháng đúng bằng số ca kháng thật,
vẫn bỏ sót 65 trên 508 ô kháng; nhánh chia ngẫu nhiên của chính nó bỏ sót 32. Theo thuốc: CHL +0,1212, AMP
+0,0784, TET +0,0686, AXO +0,0667, FIS +0,0654; AUG và FOX bằng 0. Đó là mất xếp hạng, không phải mất chỗ cắt.

Hai điều phải nói cùng lúc. Một: tính số tuyệt đối thì L1 vẫn hơn L2 ở chiều xuôi (bảng đợt BN: bỏ sót 73
so với 83, báo nhầm 51 so với 85), nên khuyến nghị L1 vẫn đứng. Hai: con số chia ngẫu nhiên của L1 nói
quá năng lực triển khai của nó chừng 33 ca bỏ sót trên 508 ô kháng, dù cho nó một chỗ cắt hoàn hảo. Ở cohort
ngoài thì ngược lại: mức phạt 0,02 tới 0,03 ở ngưỡng 0,5 phần lớn là chỗ cắt.

Và câu kết của đêm thứ mười ba, "mức phạt lớn chỉ sống ở đúng một tổ hợp", sai ngay trên bảng của đợt BN:
ở chiều xuôi thời gian L1 đã bị phạt +0,0472 ở 0,5. Đính chính ở đầu `gr1_catalog_20261208/SUMMARY_VI.md`,
ở đầu chỉ mục, và trên slide 2 của deck 72.

---

## Đợt BS, đêm thứ mười bốn: ước tỉ lệ từ dữ liệu không nhãn thì mang sang được, cái lợi thì không

Chốt trước ở `PREREGISTRATION_BS.md`. Bốn dự đoán, **không trượt cái nào**.

Một chỗ phải khai: lần chạy đầu khớp Platt bằng sklearn ở `tol` mặc định, và `verify.py` (khớp Platt bằng
scipy, ước tỉ lệ bằng cực đại hóa hàm hợp lý) lệch đúng một ô. Chỗ lệch là AXO ở chiều kiểm mới: n nhân tỉ
lệ ước là 43,4994 ở lần đầu và 43,6685 khi hội tụ, nên số bộ gen gọi kháng làm tròn thành 43 hay 44. Cũng
là bệnh dừng sớm mà kiểm toán viên tìm ra ở C6, lần này ở một bài toán hai tham số. Em chạy lại với `tol`
chặt; bảng dưới là bản hội tụ (bản đầu giữ ở `part_bs_console_tol_mac_dinh.txt`). Không dự đoán nào đổi.

| cấu hình | sai số tỉ lệ, kiểm cũ: huấn luyện, EM thô, EM sau Platt | sai số tỉ lệ, kiểm mới | tổng lỗi gộp hai chiều: 0,5; EM sau Platt; tỉ lệ thật |
|---|---|---|---|
| nội bộ, L1 chọn C | 0,0341; 0,0119; 0,0092 | 0,0341; 0,0094; 0,0152 | 183; 232,0; 206,0 |
| ngoài, L2 C bằng 1 | 0,0459; 0,0485; 0,0054 | 0,0459; 0,0114; 0,0060 | 223; 237,4; 230,8 |
| ngoài, L1 chọn C | 0,0459; 0,0326; 0,0054 | 0,0459; 0,0841; 0,0060 | 222; 244,4; 266,3 |

- **BS1 đạt.** Ở chiều tỉ lệ tăng, bỏ sót giảm ở cả ba: 51 xuống 40; 118 xuống 88,5; 123 xuống 118,9.
- **BS2 đạt.** Ở chiều tỉ lệ giảm, báo nhầm tăng từ 20 phần trăm ở hai trên ba: 51 lên 101; 7 lên 12,2;
  ô thứ ba chỉ 8 lên 8,8.
- **BS3 đạt.** Gộp hai chiều, tổng lỗi tăng ở cả ba cấu hình.
- **BS4 đạt.** EM sau Platt gần tỉ lệ thật hơn tỉ lệ huấn luyện ở sáu trên sáu ô.

**Đọc.** Ước tỉ lệ từ dữ liệu không nhãn **làm được** ở mọi nơi đã thử, miễn là điểm được hiệu chỉnh trước
(sai số 0,005 tới 0,015). EM trên điểm thô thì không tin được: ở một ô ngoài cohort nó ước sai 0,084 và gọi
hơn 430 báo nhầm. Nhưng cắt ở phân vị là một **cuộc đổi**, không phải một cách chữa: với L1 nội bộ, bỏ sót 124
xuống 98 và báo nhầm 59 lên 134, chừng 2,9 báo nhầm cho mỗi ca bắt lại; kể cả đưa tỉ lệ thật vào thì cũng
2,1 báo nhầm mỗi ca (124 xuống 103, 59 lên 103). Ngay cả với tỉ lệ thật, tổng lỗi gộp tăng ở **cả ba** cấu
hình; chỉ L2 nội bộ, vốn đặt ngưỡng 0,5 lệch nặng, là giảm (299 xuống 278).

**Việc này đổi gì.** Câu của đợt AA ("đừng đoán tỉ lệ từ dữ liệu") rút lại ở mọi nơi. Câu của đợt BB và chỉ
mục ("cắt theo nền kháng của nơi triển khai") phải nói thành một lựa chọn: đáng làm khi một ca bỏ sót đắt
hơn chừng hai tới ba báo nhầm, và chỉ khi có lý do tin rằng tỉ lệ ở nơi triển khai **cao hơn** tập huấn
luyện; ở chiều ngược lại nó chủ yếu thêm báo nhầm.

---

## Đợt BT, đêm thứ mười lăm: L1 mất xếp hạng ở chiều xuôi vì dựa vào cột đánh dấu, và họ gene gộp chữa được

Chốt trước ở `PREREGISTRATION_BT.md`. Năm dự đoán, **không trượt**; BT2 và BT5 đã được thông tin sẵn từ bảng
của đợt BN nên không tính là phép thử mới. Kiểm nhất quán: không gian (a) trùng đợt BR ở 14 trên 14 ô.

| chiều xuôi, chỗ cắt bằng nhau | (a) accessory | (e) accessory cộng 30 họ | (b) 30 họ một mình |
|---|---|---|---|
| CHL, FIS, TET | +0,0800 (40 so với 18) | **−0,0005** (7,9 so với 8,0) | −0,0021 (8,4 so với 9,0) |
| AMP, AUG, AXO, FOX | +0,0472 (25 so với 14) | +0,0215 (15 so với 10) | −0,0007 (10,8 so với 11,0) |
| bảy thuốc | +0,0650 (65 so với 32) | +0,0096 (22,9 so với 18,0) | −0,0014 (19,3 so với 20,0) |

- **BT1 đạt, và đây là phép thử thật.** Ba thuốc mà ma trận accessory vốn đã có cột cơ chế: thêm 30 cột họ
  gene đưa mức phạt chiều xuôi từ +0,0800 về **−0,0005**.
- **BT2 đạt, sát** (thông tin sẵn): bốn thuốc beta lactam +0,0472 xuống +0,0215, dưới ngưỡng 0,0236. AXO vẫn
  +0,0667 (3 ô trên 45).
- **BT3 đạt.** Ở không gian (a), **56 trên 65** ô bỏ sót của nhánh vượt thời kỳ (86 phần trăm) là bộ gen mang
  một gene mà luật bắt được, so với 23 trên 32 (72 phần trăm) ở nhánh chia ngẫu nhiên.
- **BT4 đạt.** Học trên thời kỳ cũ ở không gian (e), L1 cho hệ số dương cho họ của chính thuốc ở 7 trên 7
  thuốc: `blaTEM` 4,74 (AMP), `blaCMY` 2,34, 1,15 và 2,80 (AUG, AXO, FOX), `floR` 3,47 (CHL), `sul` 5,15 (FIS),
  `tet` 3,49 (TET).
- **BT5 đạt** (thông tin sẵn): 30 họ một mình −0,0014.

**L1 đã dựa vào cái gì ở không gian (a).** Cột hệ số lớn nhất khi học trên 2015 và 2016: CHL `CE329_21105` 4,75,
`group_1740` 2,75, `GR980_004837` 2,39; FIS `GR980_004996` 4,39, `CFE76_24815` 2,81, rồi `tet(A)` 2,76; TET
`L4W31_004113` 4,79 **trên cả** `tet(B)` 3,85, `tetR(A)` 3,43 và `tet(A)` 2,87. Tức là mã locus của plasmid đi kèm
gene kháng trong các dòng 2015 và 2016 (`L4W31_004113` có mặt ở cả ba thuốc), và một gene kháng tetracycline làm
dấu cho sulfisoxazole. Sang thời kỳ mới các dấu ấy rời khỏi cơ chế. Họ gene gộp các allele lại nên mang sang
được qua thời kỳ; có chúng thì L1 chọn chúng, và mức phạt mất.

**Việc này đổi gì.** Mức phạt chiều xuôi của mô hình đang khuyến nghị (đợt BR) nay có lời giải thích đã kiểm
ngoài mẫu. Nếu dùng mô hình học, phải cho nó 30 cột họ gene: ở ngưỡng 0,5 chiều xuôi nó bỏ sót 22 trên 508 (không
gian e), 17 nếu chỉ dùng 30 họ. Luật vẫn tốt hơn: 9 trên 508.

---

## Đợt BU, đêm thứ mười lăm: triển khai từng năm, mức phạt giảm một nửa, luật vẫn thắng mọi năm

Chốt trước ở `PREREGISTRATION_BU.md`. Bốn dự đoán, **không trượt**. Kiểm nhất quán: luật bỏ sót tổng 9 trên 508
ở 2017 tới 2022, đúng con số đã biết.

| năm kiểm | ô kháng | luật: bỏ sót, báo nhầm | L1 ở 0,5 | L2 ở 0,5 | phạt L1 ở chỗ cắt bằng nhau |
|---|---|---|---|---|---|
| 2017 | 98 | 1, 3 | 13, 6 | 9, 12 | +0,0204 |
| 2018 | 130 | 1, 1 | 22, 11 | 38, 11 | +0,0731 |
| 2019 | 116 | 7, 1 | 18, 2 | 19, 7 | +0,0086 |
| 2020 | 81 | 0, 1 | 3, 5 | 2, 6 | +0,0370 |
| 2021 | 52 | 0, 0 | 4, 2 | 8, 12 | 0,0000 |
| 2022 | 31 | 0, 1 | 4, 4 | 8, 3 | 0,0000 |
| sáu năm | 508 | **9, 7** | **64, 30** | **84, 51** | **+0,0305** |

- **BU1 đạt.** Luật bỏ sót ít hơn L1 ở cả sáu năm (1 so với 13, 1 so với 22, 7 so với 18, rồi 0 so với 3, 4, 4).
- **BU2 đạt, sát:** gộp sáu năm, mức phạt +0,0305, vừa trên ngưỡng 0,03.
- **BU3 đạt.** Ba năm cuối +0,0183, ba năm đầu +0,0363.
- **BU4 đạt.** L2 bỏ sót nhiều hơn L1 ở bốn trên sáu năm.

**Đọc.** Huấn luyện lại hằng năm cắt mức phạt chiều xuôi của L1 từ +0,0650 (hai khối) xuống +0,0305, và còn
+0,0183 khi cửa sổ đã có năm năm trở lên. Nhưng nó không thu hẹp được khoảng cách tới luật: ba năm cuối luật bỏ
sót 0 trên 164 ô kháng, L1 11, L2 18. Năm 2022 chỉ có 49 bộ gen, nên từng năm dao động nhiều.

---

## Đợt BV, đêm thứ mười lăm: GCN của bài báo, khi được trao đúng ngân sách của luật

Chốt trước ở `PREREGISTRATION_BV.md`. Bốn dự đoán, **không trượt**. Đây là việc đợt Q khuyến nghị mà chưa ai làm.

| 234 bộ gen tập kiểm đã công bố, nhãn chỉ R, gộp năm thuốc | bỏ sót trên 103 ô kháng |
|---|---|
| luật tra gene (gọi 98, báo nhầm 0) | **5** |
| L1, gọi đúng 98 bộ gen điểm cao nhất | 7 |
| GCN đã công bố, gọi đúng 98 | **59** |
| GCN đã công bố, ở 0,5 (gọi 14) | 94 |

Trên trọn hai thời kỳ, GCN vượt thời kỳ ở ngân sách của luật: thời kỳ cũ bỏ sót 134 trên 220 (luật 15), thời kỳ
mới 220 trên 299 (luật 7). Với nhãn của chính GCN (gộp trung gian vào kháng): 121 ô, luật 22, GCN 71.

- **BV1 đạt.** GCN bỏ sót nhiều hơn luật ở cả năm thuốc (15 so với 2, 12 so với 1, 13 so với 0, 9 so với 2, 10
  so với 0).
- **BV2 đạt.** Gấp 11,8 lần.
- **BV3 đạt.** Mười trên mười ô.
- **BV4 đạt.** L1 bỏ sót 7, GCN 59.

**Đọc.** Thứ tự GCN xếp có thông tin thật, nhưng ở ngân sách của luật thông tin ấy bắt được 44 trên 103 ca
kháng, so với 98 của luật và 96 của L1. Câu của deck 60, "thứ tự có thông tin mà ngưỡng 0,5 vứt đi", là đúng
nhưng không được đọc thành "sửa chỗ cắt thì GCN dùng được". Một lần chạy mỗi thuốc mỗi chiều, không có biên độ
hạt.

---

## Chấm đêm thứ mười lăm: mười ba dự đoán, không trượt cái nào, và đó không phải tin tốt về em

Theo chính độ tin em ghi, kỳ vọng trượt chừng **3,75** cái trên mười ba; nếu các độ tin ấy đúng và độc lập
thì xác suất không trượt cái nào chừng một phần trăm. Nên ít nhất một phần là em đặt độ tin quá thấp, nhất là
ở BV (luật bỏ sót 5 trên 103, chuyện có thể đoán chắc hơn). Hai cái đạt sát ngưỡng: BU2 (0,0305 so với 0,03)
và BT2 (0,0215 so với 0,0236). BT2 và BT5 đã được thông tin sẵn. Cộng mười lăm đêm: **270 dự đoán, 75 sai**;
chỉ tính phép thử thật **227 và 71**.

---

## Đợt BW, đêm thứ mười sáu: GCN của bài báo học ít hơn một bảng tra dòng

Chốt trước ở `PREREGISTRATION_BW.md`. Bốn dự đoán, **không trượt**.

**Sự thật tra được, không phải dự đoán.** Chỉ 812 trong 18.125 cột accessory (810 protein) ánh xạ được sang
STRING và trở thành nút của đồ thị. Trong 35 cột mang tên gene kháng chỉ có `aphA`, `aadA`, `aac(6')` là nút, và cả
ba có mặt ở 1.154 tới 1.165 trên 1.167 bộ gen, tức bản tương đồng trên nhiễm sắc thể. **Không một gene kháng thu nhận
nào** nằm trong đồ thị (`tet(A)`, `tet(B)`, `sul1`, `sul2`, `floR`, `aadA1`, `blaTEM` đều không ánh xạ được), và các
cột đánh dấu của đợt BT cũng không. Mỗi bộ gen có 663 tới 757 trên 810 nút. Tập nút em dựng lại khớp số nút đã lưu
của từng bộ gen.

| diện tích ROC, 234 bộ gen tập kiểm, nhãn của GCN | GCN | năm con số đồ thị | chỉ dòng | cùng nút, có định danh | accessory |
|---|---|---|---|---|---|
| AMP | 0,789 | 0,763 | 0,909 | 0,923 | 0,981 |
| AUG | 0,835 | 0,792 | 0,910 | 0,880 | 0,979 |
| AXO | 0,669 | 0,749 | 0,891 | 0,926 | 1,000 |
| CHL | 0,848 | 0,837 | 0,891 | 0,881 | 0,905 |
| FOX | 0,649 | 0,566 | 0,758 | 0,819 | 0,965 |
| trung bình | **0,758** | **0,741** | **0,872** | **0,886** | **0,966** |

Chỉ số nút một mình thì vô dụng (0,571), vì gần như bộ gen nào cũng có gần đủ nút.

- **BW1 đạt.** Năm con số tóm tắt đồ thị cho 0,741, trong vòng 0,02 của GCN, và hơn GCN ở AXO.
- **BW2 đạt.** Chỉ biết cụm dòng `k300` đã hơn GCN ở cả năm thuốc.
- **BW3 đạt.** Hồi quy L1 trên đúng tập 810 protein ấy, khi biết protein nào là protein nào, hơn GCN ở cả năm thuốc.
- **BW4 đạt.** Accessory hơn tập nút có định danh 0,080.

**Đọc theo luật đã chốt.** Thứ tự của GCN tái tạo được bằng cỡ đồ thị và kém một bảng tra dòng: nó đang nhận ra **bộ
gen giống dòng nào**, không phải gene kháng nào. Hai lựa chọn thiết kế đã vứt tín hiệu đi: đồ thị chỉ giữ protein có
trong bộ protein tham chiếu Typhimurium, nên gene kháng trên plasmid không bao giờ vào được; và đặc trưng nút bỏ định
danh, nên mạng không phân biệt được protein này với protein khác ngoài bậc và độ dài.

**Việc này đổi gì.** Với báo cáo cuối kỳ, đây là điều quan trọng hơn mọi chuyện ngưỡng: không được mô tả GCN như một mô
hình học cơ chế kháng. Nó là một bộ nhận dòng trên những đồ thị không chứa gene kháng nào.

---

## Đợt BY, đêm thứ mười sáu: bất đồng với luật là một chuông báo không cần nhãn

Chốt trước ở `PREREGISTRATION_BY.md`. Bốn dự đoán, **không trượt**.

| L1, tỉ lệ bất đồng giữa mô hình và luật, gộp bảy thuốc | thời kỳ huấn luyện (CV) | thời kỳ triển khai | tỉ số chuông |
|---|---|---|---|
| accessory, chiều xuôi | 0,0144 | 0,0234 | **1,627** |
| accessory, chiều ngược | 0,0145 | 0,0096 | 0,660 |
| cộng 30 họ gene, chiều xuôi | 0,0035 | 0,0036 | 1,033 |
| cộng 30 họ gene, chiều ngược | 0,0040 | 0,0016 | 0,396 |

- **BY1 đạt.** Chiều xuôi, ma trận accessory: 1,627.
- **BY2 đạt.** Có họ gene: 1,033.
- **BY3 đạt.** Qua bảy thuốc, mức tăng bất đồng theo sát mức phạt của từng thuốc: Spearman **0,811**.
- **BY4 đạt.** Chiều ngược, nơi không có mức phạt: 0,660.

**Đọc.** Chuông kêu đúng chỗ mô hình mục và im ở hai chỗ nó không mục, mà không cần một nhãn kiểu hình nào của năm
triển khai, chỉ cần chạy luật trên cùng bộ gen. Nếu một mô hình học được chạy cạnh luật, nên theo dõi tỉ lệ bất đồng;
tăng quá nửa so với mức CV của thời kỳ huấn luyện là dấu hiệu thôi tin mô hình. Một cohort, một cách cắt thời kỳ, bảy
điểm cho Spearman.

---

## Chấm đêm thứ mười sáu: mười hai dự đoán, hai trượt

Hai cái trượt (BX3, BX4) là trượt thật: em nửa tin chỗ lệch phiên bản là gene mới, và nó là một lô. Lời cảnh báo về
độ tin của đêm qua vẫn đứng: mọi dự đoán em cho từ 55 tới 85 phần trăm đều đạt, bảy trên bảy; các dự đoán em cho từ 50
phần trăm trở xuống thì đạt ba trên năm, tức chỉ ở dải ấy em mới chấm đúng mức. Hai đêm gộp lại: 25 dự đoán, 2 trượt,
trong khi độ tin em ghi kỳ vọng chừng 9. Cộng mười sáu đêm: **282 dự đoán, 77 sai**; chỉ tính phép thử thật **239 và 73**.

---

## Đợt BZ, đêm thứ mười bảy: trong cùng một dòng, GCN của GR1 xếp ngược

Chốt trước ở `PREREGISTRATION_BZ.md`. Bốn dự đoán, **không trượt**. Kiểm nhất quán: diện tích ROC toàn bộ của bốn mô hình
khớp đợt BW ở cả năm thuốc.

| diện tích ROC trong cùng cụm dòng, gộp năm thuốc | cụm `k150` (1.872 cặp) | cụm `k300` (830 cặp) |
|---|---|---|
| GCN của GR1 | **0,397** | **0,309** |
| năm con số đồ thị | 0,376 | 0,302 |
| L1 trên cùng nút, có định danh | 0,649 | 0,571 |
| L1 trên accessory | 0,900 | 0,818 |

- **BZ1 đạt, và mạnh hơn em đoán.** Không chỉ gần tung đồng xu: trong cùng một dòng, GCN xếp bộ gen kháng **thấp hơn** bộ
  gen nhạy.
- **BZ2 đạt** (0,900). **BZ3 đạt** (+0,251). **BZ4 đạt:** cụm `k150` giải thích trung bình 0,604 phương sai điểm GCN (AMP
  0,83, AUG 0,85, CHL 0,78, AXO 0,23, FOX 0,33).

**Phần làm sau khi chấm, và một đoán sai của em.** Em đoán bộ gen kháng có ít nút hơn bạn cùng dòng. Không phải: từng con số
đồ thị riêng lẻ đều quanh 0,5 trong cụm (số nút 0,496, số cạnh 0,497, bậc 0,519, điểm STRING 0,578, độ dài 0,563). Chỗ đảo
chiều nằm ở **tổ hợp** mà mô hình học được: một mẫu hình giữa các dòng, chỉ ngược chiều khi nhìn trong từng dòng.

**Đọc.** Trên dữ liệu Salmonella, GCN của GR1 là bộ nhận dòng theo đúng nghĩa đen, và bên trong một dòng thì thứ tự của nó tệ
hơn tung đồng xu.

---

## Đợt CA, đêm thứ mười bảy: triển khai từng năm, mô hình chỉ có họ gene đến gần luật

Chốt trước ở `PREREGISTRATION_CA.md`. Bốn dự đoán, **hai trượt** (CA2, CA4).

| năm kiểm | ô kháng | luật: bỏ sót, báo nhầm | 30 họ một mình | accessory cộng 30 họ |
|---|---|---|---|---|
| 2017 | 98 | 1, 3 | 4, 3 | 5, 3 |
| 2018 | 130 | 1, 1 | 4, 1 | 7, 3 |
| 2019 | 116 | 7, 1 | 8, 1 | 8, 1 |
| 2020 | 81 | 0, 1 | 0, 0 | 0, 0 |
| 2021 | 52 | 0, 0 | 0, 0 | 3, 1 |
| 2022 | 31 | 0, 1 | 0, 1 | 0, 1 |
| sáu năm | 508 | **9, 7** | **16, 6** | **23, 9** |

- **CA1 đạt.** Chỉ họ gene: 16 bỏ sót, trong vòng gấp đôi luật.
- **CA2 trượt.** Cộng accessory: 23.
- **CA3 đạt.** Mức phạt ở chỗ cắt bằng nhau của mô hình cộng accessory +0,0049; của mô hình chỉ họ gene −0,0008.
- **CA4 trượt.** Luật bỏ sót ít hơn ở 3 trên 6 năm; ba năm cuối cả hai đều 0, hòa.

**Đọc.** Mô hình thưa chỉ được cho đúng đầu vào của luật, huấn luyện lại hằng năm, bỏ sót 16 so với 9 của luật và báo nhầm 6 so
với 7; tổng lỗi 22 so với 16. Thêm ma trận accessory làm nó tệ đi (23), đúng chuyện cột đánh dấu của đợt BT. Mô hình tốt nhất dự
án có đến gần luật nhưng không hơn, và luật không cần huấn luyện.

---

## Đợt CD, đêm thứ mười tám: GCN của GR1 xếp ngược trong dòng cả ở các lần chạy vượt thời kỳ, và nhận dòng mang sang được qua thời kỳ

Chốt trước ở `PREREGISTRATION_CD.md`. Hai dự đoán, **một trượt** (CD2).

- **CD1 đạt.** Diện tích ROC trong cùng cụm `k150` và cùng thời kỳ của GCN vượt thời kỳ là **0,454** (17.950 cặp), lại dưới tung đồng xu.
- **CD2 trượt.** Bảng tra dòng học trên thời kỳ kia **hơn** GCN vượt thời kỳ ở cả năm thuốc (trung bình hai chiều: AMP 0,886 so với 0,807;
  AUG 0,917 so với 0,802; AXO 0,886 so với 0,656; CHL 0,889 so với 0,660; FOX 0,845 so với 0,663). Em đoán dòng không mang sang được qua
  thời kỳ; thật ra chỉ 6 tới 20 phần trăm bộ gen kiểm nằm ở cụm vắng mặt ở thời kỳ kia.

**Đọc.** Chỗ xếp ngược trong dòng là tính chất của GCN của GR1 trên dữ liệu này, không phải của một lần chạy; và kể cả qua thời kỳ, một bảng
tra dòng vẫn xếp hạng tốt hơn nó ở mọi thuốc.

---

## Đợt CH, đêm thứ mười chín: trong cùng một dòng, luật phân biệt tốt nhất, nhưng không tới mức em đoán

Chốt trước ở `PREREGISTRATION_CH.md`. Ba dự đoán, **hai trượt** (CH1, CH3).

Diện tích ROC trong cùng cụm `k150`, gộp bảy thuốc, nhãn dự án, 52.645 cặp: **luật 0,895**, L1 accessory 0,865, L1 30 họ 0,834. Theo thuốc, luật hơn
L1 accessory ở 6 trên 7 (thua ở AMP: 0,844 so với 0,874).

- **CH1 trượt:** 0,895, dưới 0,93. Luật cho điểm 0 hoặc 1, nên mỗi bộ gen kháng mà nó bỏ sót trong một dòng lớn tạo ra cả một loạt cặp hòa.
- **CH2 đạt:** luật hơn L1 accessory.
- **CH3 trượt:** mô hình chỉ có họ gene 0,834.

**Đọc.** Chỗ hơn của luật có nằm ở việc phân biệt bên trong dòng, nhưng biên không lớn (0,03), và nó bị giới hạn bởi chính các ca kháng không có gene.

## Đợt CK, đêm thứ hai mươi: chuông báo không cần nhãn cần vài trăm tới hơn một nghìn bộ gen (tiêu đề sửa trong đêm, xem cuối mục)

Chốt trước ở `PREREGISTRATION_CK.md`. Bốn dự đoán, **một trượt** (CK3). Script `part_ck.py`, bảng `ck_theo_nam.csv`, `ck_co_mau.csv`,
`ck_lam_sau_fisher.csv`. Số đếm khớp lại đúng đợt BY trước khi dùng (mức nền (a) 45 trên 3.126 ô, (e) 11 trên 3.126).

| năm triển khai | bộ gen | tỉ số (a), mô hình hỏng | tỉ số (e), mô hình không hỏng |
|---|---|---|---|
| 2017 | 118 | **1,62** | 1,39 |
| 2018 | 165 | **1,63** | 0,99 |
| 2019 | 135 | 1,33 | 0,30 |
| 2020 | 144 | 1,32 | 0,28 |
| 2021 | 102 | **1,86** | **2,81** |
| 2022 | 49 | **2,87** | 0,84 |

- **CK1 đạt** (chuông của (a) kêu 4 trên 6 năm) và **CK2 đạt** (chuông của (e) kêu 1 trên 6 năm, năm 2021, với 7 ô bất đồng).
- **CK3 trượt:** với 100 bộ gen rút ngẫu nhiên, chuông của (a) kêu 0,567 số lần và của (e) kêu **0,293**, quá nhiều cho một mô hình không hỏng.
- **CK4 đạt:** với 200 bộ gen chuông của (a) chỉ kêu 0,628 số lần; với 400 là 0,744.

Vì sao CK3 trượt: mức nền của (e) chỉ là 11 ô bất đồng, nên ở 100 bộ gen (chừng 700 ô) kỳ vọng chưa tới 3 ô, và chỉ 4 ô là đủ vượt 1,5. Một
ngưỡng tỉ số cố định không biết số đếm nhỏ tới đâu.

**Phần làm sau, không phải dự đoán.** Thay ngưỡng tỉ số bằng phép Fisher một phía (mẫu so với mức nền, p dưới 0,05): xác suất kêu của (e) còn
0,052 ở 100 bộ gen và 0 ở 400, tức đúng mức sai đã định; của (a) là 0,460 ở 100, 0,611 ở 200, **0,873 ở 400**. Theo năm, (a) kêu ở 2018, 2021, 2022,
và (e) vẫn kêu ở 2021 (p 0,035).

**Đọc theo luật đã chốt.** CK4 đạt, nên khuyến nghị ở mục treo 6 phải nói kèm cỡ mẫu: với mô hình hỏng cỡ này (tỉ số chừng 1,6), chuông cần chừng
bốn trăm bộ gen chưa nhãn, tức chừng ba năm số liệu ở cỡ cohort này (mỗi năm 102 tới 165 bộ gen), và nên dùng một phép thử trên số đếm thay cho ngưỡng tỉ số 1,5. CK3 trượt,
nên một lô nhỏ cỡ trăm bộ gen không đủ.

Một chỗ sai trong chính tệp chốt trước: luật đọc của CK4 viết "vài trăm bộ gen, tức chừng một năm số liệu". Vế sau sai về số học, vì mỗi năm của
thời kỳ mới chỉ có 102 tới 165 bộ gen. Em để nguyên tệp chốt trước và sửa ở đây: bốn trăm bộ gen là chừng ba năm.

**Sửa trong đêm, sau một phản biện độc lập** (agent đọc tệp chốt trước, script và console, không đọc kết luận của em). Bốn chỗ sai trong mục này:

1. **Câu đầu đề "chừng bốn trăm bộ gen" không đứng.** Với ngưỡng tỉ số đã chốt, ở 400 bộ gen chuông của (a) chỉ kêu 0,744 số lần, dưới chính mốc 0,8 của CK4; con
   số 0,873 là của phép Fisher làm sau. Và cả hai con số bị thổi phồng vì em rút **không hoàn lại** từ chỉ 713 bộ gen (ở 400 là 56 phần trăm kho; ở 713 chuông kêu
   chắc chắn). Rút **có hoàn lại**, như một lô bộ gen mới thật (`ck_lam_sau_co_hoan_lai.csv`, làm sau): ngưỡng tỉ số bắt mô hình hỏng 0,660 ở 400, 0,736 ở 800,
   0,804 ở 1.500 bộ gen, và kêu nhầm ở mô hình không hỏng 0,165 ở 400; phép Fisher bắt 0,735 ở 400, 0,902 ở 800, kêu nhầm 0,041 ở 400. Câu đúng: **ở mức hỏng này,
   bốn trăm bộ gen chưa đủ cho một chuông đáng tin; cần chừng tám trăm với phép Fisher, chừng một nghìn rưỡi với ngưỡng tỉ số**, và thiết kế rút từ chính 713 bộ
   gen không đặt được cỡ mẫu chính xác.
2. Năm 2022 chỉ có 49 bộ gen, nên mỗi năm là 49 tới 165 bộ gen (trung bình chừng 119), không phải 102 tới 165.
3. CK3 trượt ở **cả hai** vế: (a) 0,567 dưới 0,6, và (e) 0,293 trên 0,2; em chỉ giải thích vế (e).
4. Tệp `PREREGISTRATION_CK.md` mang dấu thời gian sau console, vì em sửa một chữ sau khi chạy rồi khôi phục (ghi ở trên). Nội dung hiện tại là bản trước khi chạy,
   nhưng dấu thời gian không chứng minh được điều đó.

## Đợt CN, đêm thứ hai mươi: chữa đầu ra thì GCN của GR1 xếp đúng trong dòng

Chốt trước ở `PREREGISTRATION_CN.md`, viết sau khi đọc thí nghiệm `readout_20261114` của tháng 11 (xem đính chính đêm thứ hai mươi ở đầu tệp). Script
`part_cn.py`, bảng `cn_ban_chuan_hoa.csv`. Đo lại trên dự đoán tập kiểm đã lưu của bản chuẩn hóa readout; diện tích ROC khớp số tháng 11 ở cả năm thuốc,
và bản đã công bố khớp đúng đợt BZ (0,3972, eta bình phương 0,6044).

| trong dòng k150, tập kiểm | bản đã công bố | bản chuẩn hóa |
|---|---|---|
| AMP | 0,461 | 0,763 |
| AUG | 0,249 | 0,500 |
| AXO | 0,376 | 0,556 |
| CHL | 0,419 | 0,727 |
| FOX | 0,408 | 0,612 |
| gộp năm thuốc | **0,397** | **0,661** |
| cụm giải thích phương sai điểm | 0,604 | **0,925** |

- **CN1 đạt.** Bản chuẩn hóa xếp đúng trong dòng, 0,661. Chuyện xếp ngược của đợt BZ và CD thuộc về bản đã sụp, không thuộc kiến trúc.
- **CN2 trượt, theo chiều ngược.** Cụm dòng giải thích **nhiều hơn** phương sai điểm của bản chuẩn hóa (0,925 so với 0,604). Em đoán chữa đầu ra sẽ làm
  điểm bớt bám dòng; thật ra điểm bám dòng chặt hơn, chỉ là phần nhỏ còn lại bên trong dòng giờ đi đúng chiều. Để so: chính nhãn tập kiểm có eta bình phương
  chừng 0,48 theo cụm, nên điểm của bản chuẩn hóa bám dòng chặt hơn cả nhãn (sửa trong đêm: bản đầu viết "điểm bản đã công bố gần như phẳng", em chưa đo).
- **CN3 đạt:** CL hơn bản chuẩn hóa 0,072 ở trung bình (0,969 so với 0,897), và CL xếp trong dòng 0,918.

Một chỗ sai trong tệp chốt trước CN (dòng 15): câu "bỏ toàn bộ cạnh chỉ làm AP validation giảm 0,013" là của hai readout khác của tháng 11 (ba moment,
có trọng số), không phải của bản chuẩn hóa; chưa có lần chạy bỏ cạnh nào của bản chuẩn hóa. Em để nguyên tệp chốt trước.

**Đọc theo luật đã chốt.** CN1 đạt, nên đợt BZ và CD nói hẹp lại thành "bản đã công bố". Ba đặc trưng cấu trúc vẫn chủ yếu mang dòng (0,925), nhưng
không còn mang ngược.

## Đợt CR, đêm thứ hai mươi: bảng tra đoán MIC tốt hơn hẳn GCN hồi quy của GR1

Chốt trước ở `PREREGISTRATION_CR.md`. Ba dự đoán, **một trượt** (CR3). Script `part_cr.py`, bảng `cr_hoi_quy.csv`. RMSE và MAE của GCN tính lại khớp số
đã công bố ở cả năm thuốc.

Bộ đoán hai mức: lấy MIC trung bình (hoặc trung vị) của các bộ gen huấn luyện mà bảng tra gọi kháng, và của các bộ gen nó không gọi, rồi đoán cho tập kiểm.

| tập kiểm, mg/L | RMSE GCN | RMSE bảng tra | MAE GCN | MAE bảng tra | R bình phương GCN | R bình phương bảng tra |
|---|---|---|---|---|---|---|
| AMP | 9,44 | 2,87 | 5,05 | 0,37 | 0,34 | **0,94** |
| AUG | 6,31 | 4,09 | 3,37 | 1,27 | 0,40 | 0,75 |
| AXO | 3,96 | 2,26 | 1,29 | 0,34 | 0,23 | 0,75 |
| CHL | 6,09 | 3,23 | 3,87 | 1,81 | 0,39 | 0,83 |
| FOX | 5,68 | 1,82 | 2,85 | 0,77 | 0,28 | **0,93** |

- **CR1 đạt** (RMSE thấp hơn ở 5 trên 5) và **CR2 đạt** (MAE thấp hơn ở 5 trên 5).
- **CR3 trượt.** Dự đoán của GCN hồi quy không bị nén mạnh: độ lệch chuẩn bằng 0,48 tới 0,65 của MIC thật, chỉ CHL dưới 0,5. Nhánh hồi quy không có dấu hiệu sụp
  rõ như nhánh phân loại; nó chỉ yếu.

**Đọc theo luật đã chốt.** Kết luận trung tâm mở rộng sang nhánh hồi quy: hai con số (MIC của nhóm có gene và của nhóm không có) giải thích 75 tới 94 phần trăm
phương sai MIC tập kiểm, GCN 23 tới 40. Báo cáo GR1 nên so GCN hồi quy với bộ đoán hai mức này, không chỉ với trung bình và trung vị. Một lưu ý: MIC ở nhóm kháng
phần lớn nằm ở đỉnh dải đo bị chặn (AMP 32), nên bộ đoán hai mức được lợi từ chính chỗ chặn ấy; đó là điều dữ liệu cho phép, không phải độ chính xác lâm sàng.

## Đợt CS, đêm thứ hai mươi: bản GCN chuẩn hóa mù đúng ở ca kháng lạc dòng

Chốt trước ở `PREREGISTRATION_CS.md`. Một dự đoán, **đạt**. Script `part_cs.py`, bảng `cs_lac_dong.csv`. Tổng bỏ sót kỳ vọng khớp đợt CQ (36).

Ở ngân sách của luật, bản chuẩn hóa readout bỏ sót 35 ca kháng (xác suất được gọi dưới 0,5) và gọi được 68. **Tỉ lệ kháng của dòng** (trên tập huấn luyện)
ở ca bị bỏ sót có trung vị **0,040**, ở ca được gọi **0,598**; Mann Whitney một phía p dưới 0,00001. 19 trong 35 ca bỏ sót nằm trong dòng có tỉ lệ kháng dưới
0,05.

- **CS1 đạt.** Bản chuẩn hóa xếp chủ yếu theo dòng, và chỗ mù của nó là ca kháng lạc dòng: bộ gen mang gene kháng trong một dòng phần lớn nhạy, đúng chỗ
  bảng tra bắt được vì nó nhìn gene. CF (chỉ định danh) bỏ sót theo đúng kiểu ấy (trung vị 0,040 ở 19 ca bỏ sót), còn CL chỉ bỏ sót 2 ca sau những thuốc đã xong.

Phản biện độc lập trong đêm cho rằng CS1 gần như đã được ngụ ý bởi eta bình phương 0,925 của đợt CN. Em giữ nó là phép thử, vì eta bình phương không nói ca
bỏ sót nằm ở dòng nào; nhưng độ tin 70 phần trăm của em là thấp so với những gì đã biết.

## Đợt CU, đêm thứ hai mươi: khi triển khai, bảng tra ngang mô hình họ gene trong dao động, và hơn hẳn mô hình accessory

Chốt trước ở `PREREGISTRATION_CU.md`. Hai dự đoán, **cả hai đạt**. Script `part_cu.py`, bảng `cu_du_doan_tung_o.csv`, `cu_bootstrap.csv`. Khớp lại gốc lăn sáu năm và
lưu dự đoán từng ô; tổng khớp đúng đợt BU và CA (bảng tra 9 bỏ sót, 7 báo nhầm; L1 họ gene 16 và 6; L1 accessory 64 và 30). 713 bộ gen, 4.952 ô.

| triển khai 2017 tới 2022, bootstrap theo bộ gen | hiệu tổng lỗi so với bảng tra | khoảng 95 phần trăm |
|---|---|---|
| L1 trên 30 họ gene | +6 | −1 tới +15 |
| L1 trên ma trận accessory | +78 | +52 tới +107 |

- **CU1 đạt.** Hiệu giữa mô hình họ gene và bảng tra nằm trong dao động.
- **CU2 đạt, nhưng không phải phép thử** (sửa trong đêm sau phản biện): với tổng 94 so với 16 ô sai đã biết trước khi chạy, khoảng ấy gần như chắc chắn
  không chứa 0.

**Đọc theo luật đã chốt.** Sổ cái phải nói: khi triển khai từng năm, bảng tra **ngang** mô hình chỉ có họ gene trong dao động (16 so với 22 ô sai), và **hơn hẳn**
mô hình trên ma trận accessory; không nói bảng tra thắng mọi mô hình học khi triển khai. Bảng tra vẫn có lợi thế không cần huấn luyện và không trôi theo thời gian.

## Đợt CF, đêm thứ hai mươi: định danh nút kéo GCN của GR1 lên, nhưng không hơn một bước chuẩn hóa

Chốt trước ở `PREREGISTRATION_CF.md` (viết ở đêm thứ mười chín). Bốn dự đoán, **một trượt** (CF3). Huấn luyện `code/gr1_gcn/train_identity.py`, chấm `part_cf_cl.py`,
bảng `cf_cl_ket_qua.csv`. Tệp chốt trước **không** dẫn pilot định danh của tháng 11 (`identity_pilot_20261108`, chỉ AMP, chỉ validation) và bản chuẩn hóa readout; em
chưa đọc chúng khi chốt. Kết quả tập kiểm của CF chưa có ở đâu trên đĩa, nên bốn dự đoán vẫn là phép thử thật.

| diện tích ROC, 234 bộ gen tập kiểm | đã công bố | chuẩn hóa readout (tháng 11) | CF, định danh nút | L1 trên nút có định danh (BW) |
|---|---|---|---|---|
| AMP | 0,789 | 0,894 | 0,886 | 0,923 |
| AUG | 0,835 | 0,900 | 0,851 | 0,880 |
| AXO | 0,669 | 0,944 | 0,919 | 0,926 |
| CHL | 0,848 | 0,916 | 0,889 | 0,881 |
| FOX | 0,649 | 0,831 | 0,786 | 0,819 |
| trung bình | 0,758 | **0,897** | **0,866** | 0,886 |

- **CF1 đạt** (0,866), **CF2 đạt** (hơn bản đã công bố ở cả năm thuốc), **CF4 đạt** (vẫn dưới 0,886).
- **CF3 trượt:** trong dòng 0,535, dưới 0,60; cao hơn bản đã công bố (0,397) nhưng thấp hơn bản chuẩn hóa (0,661).
- Ghép cặp trên cùng bộ gen, bootstrap: CF hơn bản đã công bố **+0,108** (khoảng 95 phần trăm +0,072 tới +0,147), nhưng **kém bản chuẩn hóa 0,031** (từ −0,064 tới −0,001).
- F1 ở 0,5: AXO của CF vẫn **bằng 0**: không bộ gen nào được gọi kháng, dù diện tích ROC 0,919. Định danh không gỡ hẳn chỗ sụp ở đầu ra.
- Ở ngân sách của luật, CF bỏ sót 36 trên 103 ca kháng, đúng bằng bản chuẩn hóa (CQ3 đạt).

**Đọc theo luật đã chốt.** CF1 và CF2 đạt, nên theo luật: thêm định danh nút là một sửa đổi có ích cho GR1 trên dữ liệu này. **Nói thêm, làm sau:** phần lớn mức
tăng ấy là gỡ chỗ sụp ở đầu ra, việc một bước chuẩn hóa sau phép gộp làm tốt hơn và rẻ hơn (256 tham số so với một bảng nhúng 810 dòng); định danh nút một
mình không mang tới thông tin gene kháng, nên nó vẫn mù ở ca kháng lạc dòng như bản chuẩn hóa.

## Đợt CL, đêm thứ hai mươi: cho GCN của GR1 các họ gene kháng làm nút thì nó tới ngang bảng tra

Chốt trước ở `PREREGISTRATION_CL.md` (viết ở đêm thứ mười chín). Ba dự đoán, **cả ba đạt**. Huấn luyện `code/gr1_gcn/train_identity_amr.py` (thuốc FOX chạy lại sau lần phiên
bị ngắt, cùng hạt 42), chấm `part_cf_cl.py`. Mỗi đồ thị thêm một nút có định danh cho mỗi họ gene kháng mà bộ gen mang (trung bình 0,86 họ mỗi bộ gen).

| diện tích ROC, 234 bộ gen tập kiểm | đã công bố | chuẩn hóa (tháng 11) | CF | **CL** | L1 trên 30 họ gene (đợt CO) |
|---|---|---|---|---|---|
| AMP | 0,789 | 0,894 | 0,886 | **0,987** | 0,974 |
| AUG | 0,835 | 0,900 | 0,851 | **0,968** | 0,980 |
| AXO | 0,669 | 0,944 | 0,919 | **1,000** | 1,000 |
| CHL | 0,848 | 0,916 | 0,889 | **0,947** | 0,911 |
| FOX | 0,649 | 0,831 | 0,786 | **0,944** | 0,961 |
| trung bình | 0,758 | 0,897 | 0,866 | **0,969** | 0,965 |

- **CL1 đạt** (0,969), **CL2 đạt** (hơn CF ở cả năm thuốc), **CL3 đạt** (trong dòng **0,918**).
- Ghép cặp, bootstrap: CL hơn CF +0,103 (+0,060 tới +0,150), hơn bản chuẩn hóa +0,072 (+0,036 tới +0,117), hơn bản đã công bố +0,211.
- F1 ở 0,5 của CL: 0,974; 0,964; 1,000; 0,870; 0,963. Đầu ra không còn sụp ở thuốc nào.

**Đọc theo luật đã chốt.** CL đạt cả ba, nên thông tin gene kháng là thứ GCN của GR1 thiếu trên dữ liệu này. Xem tiếp đợt CO: một hồi quy trên cùng thông tin làm
được như thế.

## Đợt CO, đêm thứ hai mươi: một hồi quy L1 trên 30 họ gene làm được như GCN có họ gene

Chốt trước ở `PREREGISTRATION_CO.md`. Ba dự đoán, **cả ba đạt**. Script `part_co.py`, bảng `co_tuyen_tinh.csv`. L1 trên hiện diện protein khớp đúng đợt BW.

- **CO1 đạt:** L1 trên hiện diện 810 protein cộng 30 họ gene đạt trung bình 0,962, trong vòng 0,01 của CL (0,969).
- **CO2 đạt:** chỉ 30 họ gene đã cho 0,965.
- **CO3 đạt:** thêm hiện diện protein vào họ gene không thêm gì (0,962 so với 0,965).

CL hơn L1 trên họ gene ở AMP (0,987 so với 0,974) và CHL (0,947 so với 0,911), thua ở AUG (0,968 so với 0,980) và FOX (0,944 so với 0,961).

**Đọc theo luật đã chốt.** CO1 đạt: phần thắng của CL là **thông tin** (họ gene), không phải kiến trúc đồ thị. Cùng với thí nghiệm tháng 11 (đồ thị STRING không mang
thêm thông tin đo được), câu đúng cho báo cáo GR1 là: trên dữ liệu này, GCN chỉ tốt khi được cho đúng các gene kháng, và khi ấy một hồi quy trên chính các gene ấy cũng tốt
bằng.

## Đợt CQ, đêm thứ hai mươi: ở ngân sách của luật, chỉ GCN có họ gene đuổi kịp bảng tra

Chốt trước ở `PREREGISTRATION_CQ.md`. Ba dự đoán, ba đạt, nhưng **CQ1 không phải phép thử mới** (dự đoán đã lưu ở 0,5 đã bỏ sót đúng 36, và bảng tập kiểm tháng 11 có
cột VME). Script `part_cq.py`, bảng `cq_ngan_sach.csv`.

| 234 bộ gen tập kiểm mỗi thuốc, nhãn dự án, 103 ca kháng | bỏ sót ở ngân sách của luật |
|---|---|
| bảng tra | 5 |
| GCN đã công bố | 59 |
| chuẩn hóa readout (tháng 11) | 36 |
| CF, định danh nút | 36 |
| **CL, định danh và họ gene** | **5** |

- **CQ2 đạt** (CL bỏ sót 5, ngang bảng tra), **CQ3 đạt** (CF 36).

**Phần làm sau, không phải dự đoán.** 5 ca CL bỏ sót **đúng là** 5 ca bảng tra bỏ sót, cùng bộ gen: ba bộ gen kháng mà không mang họ gene kháng nào,
một bộ gen AUG chỉ có `blaCARB` (nhãn dự án gọi nó kháng, danh mục không có dòng ấy), và một bộ gen CHL không có gene chloramphenicol nào. Ở ngân sách của luật, CL
sao lại chính bảng tra.

## Đợt CW, đêm thứ hai mươi: CL và bảng tra gần như luôn đồng ý; chỗ khác là ca trung gian AUG

Chốt trước ở `PREREGISTRATION_CW.md`. Hai dự đoán, **một trượt** (CW2). Script `part_cw.py`, bảng `cw_bat_dong.csv`.

Trên 1.170 ô tập kiểm (năm thuốc, 234 bộ gen), CL ở 0,5 và bảng tra chỉ khác nhau ở **15 ô**: 14 ô AUG, 1 ô CHL.

- **CW1 đạt:** với nhãn của GCN (gộp trung gian vào kháng), CL đúng ở 13 trên 15 ô; 13 ô đúng đều là AUG, nơi CL học được ca trung gian mang `blaCARB` mà danh mục cố ý
  không có.
- **CW2 trượt, trên 3 ô:** với nhãn dự án (bỏ ô trung gian), chỉ còn 3 bất đồng, bảng tra đúng 2. Em đoán ít nhất 70 phần trăm; 2 trên 3 là 67 phần trăm. Ba ô là quá ít
  để đọc gì.

**Đọc theo luật đã chốt.** CW1 đạt và CW2 trượt, nên không đọc được câu "bên thắng đổi theo nhãn" như đã chốt; cái đọc được là CL gần như sao lại bảng tra, cộng thêm
đúng phần nhãn bài báo gộp vào (ca trung gian AUG).

## Đợt CM, đêm thứ hai mươi mốt: huấn luyện lâu hơn chỉ giúp một chút; đầu ra vẫn sụp, và vẫn xếp ngược trong dòng

Chốt trước ở `PREREGISTRATION_CM.md`. Năm dự đoán, **cả năm đạt**. Huấn luyện `code/gr1_gcn/train_long.py` (giữ nguyên `train.py`, ít nhất 200 epoch, nhiều nhất 1.000,
dừng khi 100 epoch liền không hạ được BCE validation), chấm `part_cm.py`, bảng `cm_lau_hon.csv`. Ba thuốc CHL, FOX, AXO chạy lại sau lần phiên bị ngắt; máy ngủ từ
00:33 tới 13:12 ngày 09/12 nên các tiến trình dừng giữa chừng rồi chạy tiếp, không ảnh hưởng kết quả.

**Kiểm lặp lại, không phải dự đoán:** checkpoint tốt nhất trong 200 epoch đầu cho diện tích ROC tập kiểm trong vòng 0,001 của kết quả đã công bố ở cả năm thuốc, dù khác
phiên bản torch (2.12.1 so với 2.5.1).

| tập kiểm | đã công bố | checkpoint tốt nhất | chạy dài | trong dòng, chạy dài | đơn vị chết trên 64, 200 epoch và chạy dài |
|---|---|---|---|---|---|
| AMP | 0,789 | epoch 994 | 0,814 | 0,514 | 41 và 41 |
| AUG | 0,835 | epoch 587 | 0,870 | 0,320 | 36 và 36 |
| AXO | 0,669 | epoch 23 | 0,669 | 0,376 | 39 và 39 |
| CHL | 0,848 | epoch 943 | 0,876 | 0,382 | 38 và 38 |
| FOX | 0,649 | epoch 608 | 0,766 | 0,399 | 39 và 34 |
| trung bình | 0,758 | | **0,799** | **0,424** | |

- **CM1 đạt** (bốn trên bốn thuốc có checkpoint sau epoch 200), **CM2 đạt** (+0,041), **CM3 đạt** (vẫn dưới 0,897 của bản chuẩn hóa).
- **CM4 đạt:** trong dòng vẫn dưới 0,5 (0,424).
- **CM5 đạt:** AMP vẫn 41 trên 64 đơn vị chết; chỉ FOX bớt được 5.

**Đọc theo luật đã chốt.** CM2 đạt, nên con số 0,758 một phần là của ngân sách 200 epoch: huấn luyện tới khi hội tụ thì lên 0,799, và F1 ở 0,5 thôi bằng 0 ở AMP,
AUG, CHL, FOX. Nhưng CM3, CM4, CM5 cùng đạt cho thấy phần lớn chỗ hỏng không phải thời gian: đơn vị chết không sống lại (đúng như lập luận của thí nghiệm tháng 11),
mô hình vẫn xếp ngược trong dòng, và vẫn kém xa bản chuẩn hóa readout. Câu cho báo cáo: lần chạy đã công bố vừa chưa hội tụ vừa sụp đầu ra; sửa đúng là chuẩn hóa
readout, không phải thêm epoch.

## Đợt CV, đêm thứ hai mươi mốt: GCN có họ gene dựa đúng vào gene cơ chế ở bốn thuốc; ở CHL không tách được

Chốt trước ở `PREREGISTRATION_CV.md`. Năm dự đoán, **một trượt** (CV2). Script `part_cv.py`, bảng `cv_bo_nut.csv`. Dùng các mô hình CL hạt 7 (đợt CP, chạy với
`--save-model`); diện tích ROC khi đồ thị đủ khớp dự đoán đã lưu của hạt 7.

| tập kiểm, CL hạt 7 | họ quan trọng nhất (diện tích ROC tụt khi bỏ nút) | họ thứ hai | bỏ hết 30 nút họ gene |
|---|---|---|---|
| AMP | `blaCMY` 0,036 | `blaTEM` 0,007 | 0,122 |
| AUG | `blaCMY` 0,090 | `blaCARB` 0,007 | 0,369 |
| AXO | `blaCMY` 0,371 | `ant` 0,032 | 0,365 |
| CHL | `blaCMY` 0,002 | `blaTEM` 0,000 | 0,077 |
| FOX | `blaCMY` 0,381 | `aadA` 0,001 | 0,431 |

- **CV1 đạt** (`blaCMY` đứng đầu ở AXO và FOX), **CV3 đạt** (AMP: `blaCMY`), **CV4 đạt** (bỏ hết họ gene tụt trung bình 0,273), **CV5 đạt** (`blaCARB` đứng thứ hai ở AUG).
- **CV2 trượt:** ở CHL, bỏ `floR` một mình không đổi gì (0,000), và không họ nào quan trọng quá 0,002; nhưng bỏ hết 30 nút thì tụt 0,077.

**Vì sao CV2 trượt, phần làm sau.** Trong cohort nội bộ, `floR` không bao giờ đứng một mình: cả 107 bộ gen mang `floR` đều mang `tet`, 106 mang `sul`, 71 mang `aadA`.
Bỏ một nút thì các nút đồng mang còn lại vẫn nói đủ, nên phép bỏ từng nút không đo được đóng góp của `floR`. Đó là giới hạn của phép đo, không phải bằng chứng mô hình
bỏ qua `floR`. Ở AMP, AUG, AXO, FOX thì `blaCMY` tách ra được vì nó là gene duy nhất cho cephamycin và ceftriaxone trong cohort này.

**Đọc theo luật đã chốt.** CV1 tới CV3 là bộ ba để kết luận "CL dựa vào đúng gene cơ chế"; hai đạt, một không tách được, nên câu đúng là: ở bốn thuốc beta lactam, CL
dựa vào đúng gene cơ chế (`blaCMY`, rồi `blaCARB` cho mức trung gian AUG); ở chloramphenicol, phép bỏ từng nút không kết luận được vì các gene đi cùng nhau. CV4 đạt, nên
phần lớn sức của CL thật sự nằm ở các nút họ gene, đúng như đợt CO đã chỉ ra từ phía mô hình tuyến tính.

## Đợt CP, đêm thứ hai mươi mốt: đổi hạt gần như không đổi kết quả

Chốt trước ở `PREREGISTRATION_CP.md`. Hai dự đoán, **cả hai đạt**. Script `part_cp.py`, bảng `cp_hai_hat.csv`.

| diện tích ROC, tập kiểm | định danh, hạt 42 | định danh, hạt 7 | họ gene, hạt 42 | họ gene, hạt 7 |
|---|---|---|---|---|
| AMP | 0,886 | 0,901 | 0,987 | 0,972 |
| AUG | 0,851 | 0,862 | 0,968 | 0,968 |
| AXO | 0,919 | 0,968 | 1,000 | 1,000 |
| CHL | 0,889 | 0,891 | 0,947 | 0,929 |
| FOX | 0,786 | 0,821 | 0,944 | 0,943 |
| trung bình | **0,866** | **0,889** | **0,969** | **0,963** |

- **CP1 đạt:** mô hình có họ gene đổi 0,007 giữa hai hạt.
- **CP2 đạt:** mô hình định danh đổi 0,022, trong mức 0,03 em chốt, nhưng đổi theo một chiều: hạt 7 cao hơn ở cả năm thuốc.

**Phần làm sau.** Chỗ đổi lớn nhất là AXO của mô hình định danh: hạt 42 cho F1 bằng 0 (không gọi kháng bộ gen nào) còn hạt 7 cho 0,67, dù diện tích ROC chỉ đi từ 0,919 lên
0,968. Đó đúng kiểu nhạy hạt mà dự án đã ghi ở lần chạy đã công bố (AMP hạt 7 có F1 bằng 0 so với 0,55 của hạt 42). Nên con số của mô hình định danh phải báo kèm biên độ
hai hạt; con số của mô hình có họ gene thì vững.

## Đợt CT, đêm thứ hai mươi mốt: nhánh hồi quy cũng chưa hội tụ, nhưng huấn luyện thêm không cứu nó

Chốt trước ở `PREREGISTRATION_CT.md`. Ba dự đoán, **một trượt** (CT2). Script `part_ct.py`, bảng `ct_hoi_quy_lau_hon.csv`.

| tập kiểm, mg/L | R bình phương đã công bố | R bình phương chạy dài | epoch tốt nhất | RMSE chạy dài | RMSE bảng tra (đợt CR) |
|---|---|---|---|---|---|
| AMP | 0,341 | 0,448 | 591 | 8,64 | **2,87** |
| AUG | 0,399 | 0,434 | 697 | 6,12 | **4,09** |
| AXO | 0,231 | 0,233 | 158 | 3,95 | **2,26** |
| CHL | 0,385 | 0,528 | 910 | 5,34 | **3,23** |
| FOX | 0,281 | 0,284 | 362 | 5,67 | **1,82** |
| trung bình | 0,327 | **0,385** | | | |

- **CT1 đạt** (bốn trên năm thuốc có checkpoint sau epoch 200), **CT3 đạt** (bộ đoán hai mức từ bảng tra vẫn RMSE thấp hơn ở cả năm thuốc, phần lớn là thấp hơn nhiều).
- **CT2 trượt:** R bình phương trung bình chỉ tăng 0,058, em đoán ít nhất 0,10.

**Một chỗ phải nói: phép kiểm lặp lại của nhánh hồi quy không đạt.** Ở nhánh phân loại (đợt CM), checkpoint 200 epoch đầu lặp lại kết quả đã công bố trong vòng 0,001 ở cả
năm thuốc. Ở nhánh hồi quy thì lệch tới **0,016 ở AMP và 0,020 ở AUG** (AXO, CHL, FOX trong vòng 0,007), vượt mốc 0,01 em đặt. Em chưa biết vì sao: cùng mã, cùng hạt, cùng
tệp đồ thị, chỉ khác phiên bản torch (2.12.1 so với 2.5.1), và mất mát MSE trên MIC đã chuẩn hóa có thể nhạy hơn với khác biệt số học. **Nên mọi so sánh ở mục này phải đọc
là so giữa hai lần chạy của em**, không phải so với con số đã công bố; phần CT3 không bị ảnh hưởng vì nó so chạy dài với bảng tra trên cùng một lần chạy.

**Đọc theo luật đã chốt.** CT2 trượt, nên không nói "con số hồi quy đã công bố chỉ là ngân sách epoch": thêm epoch cho +0,058, còn khoảng cách tới bảng tra là +0,42 tới
+0,70 R bình phương. CT3 đạt: dù huấn luyện tới hội tụ, hai con số từ bảng tra vẫn đoán MIC tốt hơn ở mọi thuốc.
