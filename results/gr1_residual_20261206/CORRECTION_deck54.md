> **Thêm 07/12/2026:** hai mục nữa (cột dự đoán của NARMS chính là luật tra gene, và nó đã mã hoá sẵn việc blaCARB không gây kháng AUG) ở `results/gr1_transfer_20261207/SUMMARY_VI.md` mục 5.

# Đính chính cho deck 54 (06/12/2026)

Deck 54 (`slides/54_findings.pptx`, bản tiếng Việt `slides/54_nghien_cuu_moi_tu_lo_hong.pptx`) dựng
tối 06/12. Đêm cùng ngày, khi kiểm lại để chạy tiếp, em tìm ra ba chỗ phải sửa. Deck chưa sửa; dùng
tệp này kèm theo nó, hoặc dựng lại từ `code/gr1_reads/build_deck_en.py` sau khi sửa số.

## 1. Slide 10, luật AUG ba mức trên cohort ngoài: số sai vì đọc khoá bằng số thực

`newgap2_20261206.py` đọc `external_amr_raw.csv` bằng `pd.read_csv(..., low_memory=False)` nên cột
`genome_id` thành float64, rồi mới đổi sang chuỗi. Khoá `590.12059` và `590.120590` sập vào nhau, và
đuôi `.0` làm hỏng phép nối với bảng chú giải. `code/gr1_scaling/cohort.py` đã cảnh báo đúng lỗi này
từ tháng 11 (13 cặp khoá bị sập); em không đọc kỹ.

| | deck 54 | đúng |
|---|---:|---:|
| bộ gen có MIC AUG đo thật và có chú giải | 1.451 | **1.615** |
| đúng ba mức | 0,933 | **0,929** |
| ca R, luật bắt được | 120 trên 134 | **135 trên 152** |
| ca I | 82 | **95** |
| ca I chỉ mang blaTEM1 | 61 | **70** |
| ca I thuộc Saintpaul | 65 | **74** |
| Saintpaul mang blaTEM1 không CMY: MIC 8 và 16 | 99 và 57 | **106 và 63** |

Kết luận của slide không đổi: phần R chuyển được (135 trên 138 ca đoán R là đúng), phần I không
chuyển được, blaTEM1 nằm ở ranh giới.

## 2. Slide 7 và slide kết luận: câu về streptomycin quá tay

Deck viết "giả thuyết chủng hoang dã ở MIC 32 không được ủng hộ" và "ca bỏ sót nội bộ không phải
chủng hoang dã ở 32". Hai câu đó dựa trên 26 chủng không gene đo chính xác ở cohort ngoài, không ca
nào chạm 32. Đêm nay mổ 29 ca bỏ sót nội bộ (Phần A, mục 1 kết luận Năm):

- 12 ca thuộc các bộ gen kháng nhiều thuốc mà trống gene, tức nhóm có lời giải khác hẳn.
- 17 ca chỉ kháng STR: rải đều theo năm (9 trên 416 hồi cứu, 8 trên 456 đo ngay), không đi thành
  chuỗi số mẫu, dòng ước lượng 0,18 [0,00; 0,44] tức gần dòng của chủng nhạy.

Đó đúng là hình ảnh của chủng hoang dã đọc sát breakpoint, rải rác. Và 26 chủng là quá ít để loại một
đuôi vài phần trăm. Câu được phép viết: *ở cohort ngoài, chủng không gene đo chính xác không chạm 32,
nên breakpoint giải thích phần lớn bất đồng STR ngoài cohort; với 17 ca nội bộ chỉ kháng STR thì chưa
loại được giả thuyết chủng hoang dã, và nội bộ không có MIC để kiểm.*

## 3. Slide 12, "một bảng tra thắng mọi mô hình": đúng số nhưng không mới

Dự án đã có ba kết quả cùng hướng, và deck 54 không nhắc:

| nguồn | kết quả |
|---|---|
| 17/11 mục 7 | luật bốn gene, không tham số, thắng cả kiến trúc và LR 18.125 cột ở AXO (F1 0,963 so với 0,839 và 0,857) và FOX (0,963 so với 0,880 và 0,783), trên đúng 234 mẫu test |
| 17/11 mục 7g và 7l | panel 71 allele hơn pangenome 0,0500 AP; kiến trúc tập gene kém panel 0,0799 AP và 75 ca kháng |
| 21/11 mục 8f | dưới chú giải sạch và nhãn sạch, không thuốc nào mô hình học bỏ sót ít hơn luật; luật 3,2 phần trăm, LR đủ họ gấp đôi |

Phần deck 54 thêm được, và phải nói đúng chừng đó: dùng cột `Resistance Determinants` của NARMS với
luật theo lớp dược lý thì luật thắng ở **cả năm thuốc** chứ không chỉ hai (24 ô so với 0, p dưới
0,000001); và phép so luật không học với panel **có học** trên cùng dữ liệu (44 ô so với 1 ô, Phần A
mục A8) là phép so mà các lượt trước chưa làm.

## 4. Slide 14, bảng tra MIC: cũng có tiền lệ

Exp A ngày 28/09 (`results/mic_essential_agreement.csv`) đã báo RandomForest trên allele đạt EA 0,969
và đúng bậc 0,810. Bảng tra của deck 54 đạt EA 0,980 và đúng bậc 0,814, tức cùng mức. Phần mới duy
nhất của slide đó là **hồi quy GCN gốc đạt EA 0,780, dưới mức sàn 0,884**, con số chưa ai tính.
