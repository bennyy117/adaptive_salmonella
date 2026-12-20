> **Đính chính 06/12/2026:** streptomycin nội bộ không được đo từ 2020 (0 trên 295 bộ gen), nên "báo nhầm 38" là "báo nhầm 7" khi chỉ tính 2015 tới 2019; nhãn đo thật của cohort ngoài nhiều hơn nhiều lần so với con số ở đây; và E2 ở CHL, GEN chỉ lệch trên nhóm agar dilution. Xem `results/gr1_residual_20261206/CORRECTION_cho_20261129.md`.

# Ngày 29/11/2026: ba phép đo ở tầng dữ liệu và tầng nhãn

Ba phép đo, mỗi phép có tệp chốt trước viết trước khi tải dữ liệu:
`gr1_evidence_20261129/`, `gr1_reads_20261129/`, `gr1_str_20261129/`. Mã ở `code/gr1_reads/`.

## 1. Nhãn cohort ngoài gần như toàn là dự đoán của máy

`genome_amr` của BV-BRC chứa hai loại bản ghi: `Laboratory Method` (đo thật) và
`Computational Method` (kiểu hình do "SIR XGBoost Model" của BV-BRC dự đoán, bản 202503101,
có cho mọi bộ gen). `code/seqgraph_pipeline/external_fetch.py` lấy `resistant_phenotype` mà
không lọc `evidence`, nên `results/seqgraph_data/external_labels.csv` trộn cả hai.

| quy tắc chốt trước | kết quả |
|---|---|
| E1: ≥ 10% ô có nhãn là chỉ-máy | **20.286 / 26.732 = 75,9%**, xác nhận |
| E2: nhãn máy trùng nhãn lab | AUG, FOX, NAL, AXO ≥ 0,99; AMP 0,946; TET 0,936; **CHL 0,677; GEN 0,638** |
| E3: nhãn đang dùng trùng nhãn lab ở ô có lab | CHL 0,730; GEN 0,684; TET 0,942; AMP 0,952 (dưới 0,98) |

Trong 668 ô mà lab và máy lệch nhau, nhãn đang dùng đi theo **máy ở 583 ô**, theo lab ở 85 ô.
Saintpaul không có một nhãn lab nào (100% chỉ-máy). Số bộ gen có nhãn lab theo thuốc: AMP 826,
CHL 823, TET 823, CIP 798, GEN 782, NAL 542, AXO 505, FOX 494, AUG 430, FIS 423 (trên 2.675).

Dự đoán của em: E1 đúng. E2 đúng với CHL và GEN, **sai với NAL** (0,996, không dưới 0,90).

**E4, con số đầu bảng chuyển serovar** (huấn luyện Typhimurium, kiểm thử cohort ngoài, hồi quy
logistic trên họ gene, chú giải cũ, trung bình 7 thuốc):

| tập nhãn | accuracy | AUC | VME |
|---|---:|---:|---:|
| đang dùng | 0,9537 | 0,9382 | 0,2522 |
| chỉ lab | 0,9581 | 0,9709 | 0,2155 |
| chỉ broth dilution | 0,9653 | 0,9704 | 0,2110 |
| chỉ-máy | 0,9695 | 0,9527 | 0,1772 |

Con số đầu bảng **đứng vững** trên nhãn lab (VME cao vẫn do FIS với chú giải `sul` cũ).

**Bổ sung thăm dò (không chốt trước), giữ lại một serovar, luật tra catalog so với hồi quy logistic:**

| tập nhãn | số ô | VME luật | VME LR | AP luật (phá hoà) | AP LR |
|---|---:|---:|---:|---:|---:|
| đang dùng, bỏ FIS | 33 | 0,0937 | 0,1367 | 0,8851 | 0,9481 |
| lab, bỏ FIS | 21 | 0,0220 | 0,1173 | 0,9641 | 0,9663 |

Phần hơn về AP của mô hình học so với luật, bỏ CHL và FIS: **0,0554 trên nhãn đang dùng, 0,0043
trên nhãn lab**. Con số 0,0647 của 18/11 phần lớn là mô hình học bắt chước mô hình của BV-BRC.

### Hệ quả
- Cách gọi "nhãn trộn phương pháp" trong các bản tóm tắt cũ là **sai nguyên nhân**: nhóm
  "(unknown)" là dự đoán của máy. Tệp cần đính chính: `results/NEWGAP_*.md`,
  `results/EXPERIMENTS_OVERNIGHT_LOG.md`, `results/ASSESSMENT_AND_ROADMAP.md`,
  `results/gr1_scaling_20261118/SUMMARY_VI.md`, `results/gr1_reannot_20261120/SUMMARY_VI.md`,
  `KICH_BAN_THUYET_TRINH_tieng_viet.md`. Đã gắn dòng đính chính, xem mục 5.
- Mọi kết quả trên "nhãn broth" hay "nhãn sạch" **không bị ảnh hưởng** (chỉ bản ghi lab mới có
  phương pháp).
- Đường cong mở rộng cohort 18/11 (39 ô, toàn bộ nhãn) đo độ khớp với mô hình BV-BRC; đã đo
  lại trên nhãn lab ở mục 4.
- Bảng nhãn đã sửa: `gr1_evidence_20261129/external_labels_lab.csv`.
- Chưa kiểm được: nhãn ngoài của khoá luận (bảng `AMR.tbl.v4`, notebook 17, 18, 25) có cùng
  lỗi hay không; bảng đó không còn trong máy.

## 2. Gene kháng KHÔNG nằm trong read thô của các bộ gen kháng mà trống determinant

Map 600.000 read đầu của R1 (độ sâu mốc trung vị khoảng 30×) vào catalog AMRFinderPlus.

| quy tắc chốt trước | kết quả |
|---|---|
| R1a: đối chứng dương, gene của bảng NARMS được gọi `đủ` | **54 / 54** |
| R1b: đối chứng âm có họ thu nhận `đủ` | **0 / 12** |
| R2: ca đánh giá được có họ kỳ vọng `đủ` | **1 / 16**, giả thuyết lắp ráp thiếu bị bác |
| R3: ca chỉ kháng STR có gene STR | **0 / 14** |

35/36 ca có dữ liệu (một ca không có run trên ENA). 34/35 ca **không có** gene giải thích kiểu
hình trong read. Ca duy nhất có (2019AM-1167, SSuTGen): `tet(A)`, `sul1`, `aac(3)-VIa`, `aadA1`,
`qacE` ở độ sâu 0,06 tới 0,39 lần nhiễm sắc thể, tức một integron chỉ có ở một phần quần thể.
Hai dự đoán R2 và R3 của em đều đúng.

Nghĩa là sàn bỏ sót khoảng 3% của cohort nội bộ **không hạ được bằng tin sinh học**: DNA được
giải trình tự không mang gene. Còn lại ba khả năng mà dữ liệu này không tách được: mẫu đo kháng
sinh đồ khác mẫu giải trình tự, sai số AST, hoặc cơ chế ngoài catalog. Ca kháng tới 5 hoặc 9
thuốc mà không có một gene nào (2015AM-3013, 2019AM-3554) khó là cơ chế mới.

**Sai sót của em, giữ trong hồ sơ:** lần phán xử đầu cho R1a = 39/54 và theo quy tắc phải dừng.
Nguyên nhân là script so tên allele của NARMS (`blaCMY-2`) với trường họ của catalog (`blaCMY`)
bằng phép bằng chuỗi; cả 15 ô "vắng" đều có độ phủ 0,0 đúng tuyệt đối vì không tìm thấy dòng,
trong khi tệp per_family cho thấy gene phủ đủ. Sửa bằng bảng tra allele sang họ lấy từ tiêu đề
FASTA. Bản in lần đầu lưu ở `judge_console_lan1_loi_so_ten.txt`.

Không được nói: vắng trong 600.000 read R1 không chứng minh kiểu hình sai.

## 3. Streptomycin: một dự đoán đúng, hai dự đoán trượt

Cohort ngoài, chỉ nhãn broth dilution của lab: 381 bộ gen, 116 ca kháng.
Luật: TP 111, FN 5, FP 20, TN 245.

| quy tắc | kết quả |
|---|---|
| S1: VME ≥ 0,10 và báo nhầm ≥ 0,03 | VME **0,0431**, báo nhầm 0,0755: **trượt** |
| S2: ca sai nằm sát breakpoint | **không kiểm được**: panel cũ chỉ có hai mức, ≤ 32 và > 32 |
| S3: LR không hơn luật | hơn ở 0/5 serovar đánh giá được: đạt |
| S4: chỉ-`aadA` kháng thấp hơn cặp `aph(3'')-Ib + aph(6)-Id` ≥ 0,10 | 0,515 (n 33) so với 0,953 (n 64): đạt |

Bất đồng STR ngoài cohort là **báo nhầm do `aadA1`** (17/30 ca mang riêng `aadA1` kháng), không
phải bỏ sót. Nội bộ thì ngược lại (bỏ sót 29/153, và 14 ca chỉ kháng STR đều không có gene
trong read, mục 2). Hai cohort dùng hai breakpoint: bản ghi ngoài gọi MIC 32 là nhạy (131 ca),
NARMS từ 2014 gọi ≥ 32 là kháng. Giả thuyết "ca bỏ sót nội bộ là chủng hoang dã ở MIC 32" khớp
với mọi thứ đã thấy nhưng **chưa được chứng minh**, vì bảng nội bộ không có MIC của STR.

## 4. Đường cong 18/11 chạy lại trên nhãn đo thật

Chi tiết ở `gr1_scaling_lab_20261129/SUMMARY_VI.md`. Còn 24 ô, tối đa khoảng 557 bộ gen mỗi ô.

- "Thu thêm bộ gen là vô ích" **không còn chỗ dựa**: 175 lên ~557 bộ gen được +0,0251 AP
  [0,0064; 0,0547] và VME 0,30 xuống 0,17. Dự đoán "vẫn bão hoà" của em sai.
- Lợi ích đa dạng serovar còn +0,0280 [0,0027; 0,0614] ở ngân sách khớp 60 bộ gen (18/11: 0,0628).
- Mô hình học hơn luật 0,0906 AP (18/11: 0,1600), gần như toàn bộ từ FIS; sáu thuốc còn lại
  không phân định.
- Tái lập được: ra ngoài serovar không mất AP; VME không bão hoà theo số bộ gen.

## 5. Đính chính đã làm
Dòng đính chính đã gắn ở đầu chín tệp: ba tệp `results/NEWGAP_*.md`,
`results/EXPERIMENTS_OVERNIGHT_LOG.md`, `results/ASSESSMENT_AND_ROADMAP.md`,
`results/SEQUENCE_GRAPH_CROSS_SEROVAR_SUMMARY.md`, hai `SUMMARY_VI.md` của 18/11 và 20/11,
`KICH_BAN_THUYET_TRINH_tieng_viet.md`. Nội dung bên dưới các tệp đó giữ nguyên. Thêm
`gr1_scaling_20261118/CORRECTION_20261129.md`. Hai bộ kiểm tra con số của 18/11 và 20/11 vẫn đạt.

## 6. Việc còn lại
1. Lấy MIC streptomycin của 1.167 bộ gen nội bộ (CDC đã chuyển NARMS Now sang nền tảng BEAM; em
   chưa tìm được đường tải theo từng chủng) để đóng giả thuyết breakpoint.
2. Kiểm bảng nhãn ngoài của khoá luận (`AMR.tbl.v4`, notebook 17, 18, 25): bảng không còn
   trong máy nên chưa biết có lẫn nhãn máy không.
3. Slide và luận văn chưa sửa.
