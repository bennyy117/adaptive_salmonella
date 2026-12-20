# Cập nhật nghiên cứu: xác minh nhãn S/I/R và giới hạn của VME/ME

Ngày: **10/11/2026**, giờ Việt Nam. Tiếp nối [đợt nghiên cứu embedding và Table 2](../43_embedding_mic_20261110/NGHIEN_CUU_TIEP_VI.md).

**Cập nhật tiếp:** [đối chiếu toàn bộ trường hợp metric](../45_all_cases_sir_20261110/NGHIEN_CUU_TIEP_VI.md) đã tách S/I/R cho 406 dòng dùng nhãn thật. Các trạng thái còn cần tách R/I trong workbook của đợt này đã được xử lý ở bản cập nhật đó.

**Đã giải quyết điểm chưa rõ về nhãn trong báo cáo trước:** nhãn 0 khớp S, nhãn 1 khớp I hoặc R. Kết luận này được kiểm tra từng accession trên toàn bộ 5.835 nhãn, không chỉ suy từ tổng số mẫu. Đồng thời phát hiện 28 dự đoán MIC không dương của mô hình hồi quy AXO.

Đây là kiểm toán metadata và kết quả đã lưu. Không tạo embedding, xử lý trình tự hoặc huấn luyện mô hình mới.

## 1. Bằng chứng xác minh nguồn

Nguồn tác giả được cố định tại commit `e32c4d159772c954339731a35130d67629238d22` của [repository bài Salmonella](https://github.com/347251369/Antimicrobial-resistance-prediction-in-Salmonella/tree/e32c4d159772c954339731a35130d67629238d22).

Đã tải lại và đối chiếu byte với bảy file cục bộ: bảng mẫu AST, bảng BioSample–GenBank và năm file nhãn nhị phân. Cả bảy đều khớp. Có đúng 1.167 BioSample và 1.167 genome được nối một-một, không thiếu hoặc trùng khóa. Năm file nhãn và mười file dự đoán test cũng được kiểm tra tính duy nhất của accession và sự khớp giữa nhãn/MIC đã lưu với nguồn.

| Thuốc | S trong nguồn | I trong nguồn | R trong nguồn | Số nhãn 1 | Quy tắc khớp dữ liệu |
| --- | ---: | ---: | ---: | ---: | --- |
| AMP | 968 | 0 | 199 | 199 | 0 = S; 1 = R trong cohort này |
| AUG | 1.028 | 68 | 71 | 139 | 0 = S; 1 = I hoặc R |
| AXO | 1.096 | 0 | 71 | 71 | 0 = S; 1 = R trong cohort này |
| CHL | 1.041 | 11 | 115 | 126 | 0 = S; 1 = I hoặc R |
| FOX | 1.096 | 8 | 63 | 71 | 0 = S; 1 = I hoặc R |

**Sai khác giữa quy tắc 1 = không-S và file nhãn: 0/5.835.** Các trường cũ tên `n_R` nhưng được tính bằng tổng nhãn 1 thực chất là n(I+R) ở AUG, CHL và FOX. Không dùng các trường đó như mẫu số R thuần.

Bài tác giả mô tả ma trận AMR nhị phân từ AST của 1.167 mẫu nhưng không giải quyết chi tiết này bằng tên cột nhị phân. Phần đối chiếu ở đây dựa trên các cột `Concl` của dữ liệu nguồn. [You và cộng sự, mục 2.1](https://www.engineering.org.cn/engi/EN/1159999449047032553).

## 2. Kết quả test sau khi tách I khỏi R

Các số sau dùng dự đoán nhị phân đã lưu tại ngưỡng 0,5; mỗi thuốc có 234 mẫu test.

| Thuốc | S test | I test | R test | R bị dự đoán 0 | I bị dự đoán 0 | I được dự đoán 1 | FNR trên I/R | R → dự đoán 0 |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| AMP | 194 | 0 | 40 | 31 | 0 | 0 | 77,50% | 77,50% |
| AUG | 206 | 13 | 15 | 15 | 11 | 2 | 92,86% | 100,00% |
| AXO | 220 | 0 | 14 | 14 | 0 | 0 | 100,00% | 100,00% |
| CHL | 209 | 3 | 22 | 22 | 3 | 0 | 100,00% | 100,00% |
| FOX | 220 | 2 | 12 | 12 | 2 | 0 | 100,00% | 100,00% |

**AUG là trường hợp cho thấy sự khác biệt:** recall nhị phân 2/28 chỉ đến từ hai mẫu I; mô hình không phát hiện được mẫu nào trong 15 mẫu R. Do đó, FNR 26/28 không phải tỷ lệ bỏ sót riêng nhóm R.

Đây vẫn là kết quả trên split test đã tồn tại, không phải một đợt đánh giá độc lập mới. Các mẫu R ít; tỷ lệ 100% ở đây không phải ước lượng không có bất định cho mọi quần thể.

## 3. Điền VME/ME thế nào để không đổi nghĩa đầu ra

Theo định nghĩa AST, VME đếm R tham chiếu bị dự đoán S; ME đếm S tham chiếu bị dự đoán R. Các sai khác liên quan I cần được phân biệt. [FDA, AST Systems, Glossary](https://www.fda.gov/files/Guidance-for-Industry-and-FDA--Class-II-Special-Controls-Guidance-Document--Antimicrobial-Susceptibility-Test-%28AST%29-Systems.pdf).

Trong đầu ra nhị phân gốc, 1 gộp I/R. Vì vậy:

- R → dự đoán 0 có thể đếm trực tiếp nếu đọc 0 là S.
- S → dự đoán 1 là báo động không-S; chưa biết trường hợp đó sẽ là I hay R trong một đầu ra ba mức.
- Không thể khôi phục confusion matrix S/I/R đầy đủ từ một cột nhị phân.

Bảng Excel bổ sung một **quy ước đánh giá trên tập R/S**: loại mẫu I tham chiếu; đọc dự đoán 0 là S và 1 là R trong riêng phép đánh giá này. Hai cột được ghi rõ **VME R/S** và **ME R/S**, kèm mẫu số và số I bị loại. Đây là kết quả có điều kiện theo quy ước giải mã, không phải bằng chứng mô hình đã dự đoán S/I/R.

| Thuốc | n R/S được đánh giá | I bị loại | VME R/S | ME R/S |
| --- | ---: | ---: | ---: | ---: |
| AMP | 234 | 0 | 31/40 = 77,50% | 3/194 = 1,55% |
| AUG | 221 | 13 | 15/15 = 100,00% | 2/206 = 0,97% |
| AXO | 234 | 0 | 14/14 = 100,00% | 0/220 = 0,00% |
| CHL | 231 | 3 | 22/22 = 100,00% | 0/209 = 0,00% |
| FOX | 232 | 2 | 12/12 = 100,00% | 0/220 = 0,00% |

Nếu giữ nguyên nghĩa 1 = I/R và không chọn quy ước đọc 1 thành R, **ME S→R chưa được xác định**. Với AUG, dữ liệu chỉ cho biết cận 0 đến 2/206; với AMP là 0 đến 3/194. Không gọi cận trên đó là ME ba mức đã quan sát. Khi không có S→1, cận dưới và cận trên đều bằng 0.

Các lượt validation AMP gần đây không có I vì toàn cohort AMP không có I. Các tỷ lệ lỗi nhị phân ở các lượt này trùng các tỷ lệ theo quy ước R/S; chúng vẫn là validation đã dùng chọn checkpoint. Trong bảng chi tiết, các đối chứng xáo nhãn được đánh dấu riêng và không được trình bày như VME/ME theo AST thật.

## 4. Đối chiếu breakpoint: điều gì đã biết và chưa biết

Quy tắc phân loại số MIC theo bảng công khai [CDC/NARMS, trang ngày 27/02/2025](https://www.cdc.gov/narms/about/antibiotics-tested.html) khớp toàn bộ 5.835 kết luận S/I/R trong bảng nguồn. Đối với AUG, phép kiểm tra số sử dụng giả định giá trị scalar là thành phần amoxicillin của phối hợp 2:1.

Sự khớp này là bằng chứng nhất quán nội bộ. Nó **không chứng minh** tác giả đã sử dụng đúng phiên bản tài liệu năm 2025, không khôi phục dấu censoring đã mất và không xác minh riêng quy ước nồng độ AUG từ một cột số. Bộ mẫu chứa dữ liệu các năm 2015–2022; cần giữ kết luận AST lịch sử làm nguồn, thay vì ghi đè bằng một bảng mới.

Tại thời điểm kiểm tra 10/11/2026, trang EUCAST công bố bảng **v16.1**, có hiệu lực từ 24/06/2026. Đây là chuẩn riêng; không tự áp dụng để thay nhãn NARMS hoặc coi I nguồn là I theo EUCAST hiện tại. [EUCAST Clinical Breakpoint Tables](https://www.eucast.org/bacteria/clinical-breakpoints-and-interpretation/clinical-breakpoint-tables/).

## 5. Vấn đề mới ở hồi quy MIC

| Thuốc | n test | Dự đoán MIC không dương/không hữu hạn | Nhãn AST của các ca không hợp lệ | MIC dự đoán nhỏ nhất theo đơn vị đã lưu |
| --- | ---: | ---: | --- | ---: |
| AMP | 234 | 0 | — | 0,0859 |
| AUG | 234 | 0 | — | 0,1293 |
| AXO | 234 | 28 | 28 S | −1,1712 |
| CHL | 234 | 0 | — | 4,1880 |
| FOX | 234 | 0 | — | 2,3079 |

**AXO có 28/234 = 11,97% dự đoán MIC không hợp lệ về miền giá trị.** Chúng đều thuộc S theo nguồn, nhưng giá trị dự đoán âm không thể được coi là MIC đo được. Chỉ số MAE/RMSE/R² hữu hạn không đảm bảo dự đoán tuân thủ miền giá trị MIC.

Không tự ép các dự đoán này thành 0 hoặc S rồi báo cáo VME/ME. Cũng không âm thầm loại 28 mẫu khỏi mẫu số. Trước khi tạo bảng S/I/R cho nhánh hồi quy, báo cáo cần quy định cách xử lý đầu ra không hợp lệ, MIC liên tục giữa các bậc pha loãng, dấu ≤/> và chuẩn phân loại. Đợt này chỉ ghi nhận số ca, giữ nguyên dự đoán và kết quả cũ.

## 6. Hệ quả đối với đề xuất embedding và so sánh bài tham chiếu

**Đích dự đoán phải có tên đúng.** Nếu giữ nhãn hiện tại, mô hình đang phân biệt S với I/R ở ba thuốc. Khi bổ sung một biểu diễn mới, thay đổi của recall/FNR có thể chủ yếu nằm ở I. Báo cáo cần phân tách số ca theo S, I, R để biết kết quả thực sự thay đổi ở nhóm nào.

**Nhận diện thuốc phải đi trước việc mã hóa.** AUG trong nguồn là amoxicillin/clavulanate. Không thay bằng ampicillin/sulbactam vì cùng là thuốc phối hợp. Bảng tham chiếu Klebsiella có ampicillin/sulbactam; đây là thuốc khác. Một biểu diễn chỉ chứa một thành phần của thuốc phối hợp cần được mô tả đúng phạm vi.

| Thuốc Salmonella | Tên thuốc | Có dòng cùng thuốc trong Table 2 Klebsiella? |
| --- | --- | --- |
| AMP | Ampicillin | Có |
| AUG | Amoxicillin/clavulanate | Không |
| AXO | Ceftriaxone | Có |
| CHL | Chloramphenicol | Không |
| FOX | Cefoxitin | Có |

Chỉ **3/5 thuốc** có dòng cùng tên hóa học trong bảng tham chiếu. Ngay cả ba dòng đó vẫn khác loài, cohort và cách đánh giá; không phải so sánh trực tiếp trên cùng benchmark. Các tên và số tham chiếu được đối chiếu từ [Ryu và cộng sự, Table 2](https://www.nature.com/articles/s41598-024-75973-2).

Các kết luận trước về loại đầu vào của DNABERT, ESM-2, SapBERT, ChemBERTa và AlphaFold vẫn giữ nguyên. Đợt này bổ sung bằng chứng cho việc chuẩn hóa đích dự đoán và định danh thuốc trước khi diễn giải lợi ích của embedding; chưa có bằng chứng thực nghiệm mới về embedding.

## 7. Bàn giao và việc còn lại

Workbook mới: [Table2_VME_ME_label_audit_20261110.xlsx](../../outputs/01a1c392-2156-7a30-b07d-b8cb6be15d59/Table2_VME_ME_label_audit_20261110.xlsx). Bảng tham chiếu Klebsiella được giữ nguyên. Các cột R/S có nhãn về quy ước; sheet `Label_audit` chứa số đếm S/I/R, mẫu số, số I bị loại và kiểm tra MIC. Bản workbook trước được giữ làm lịch sử.

Các việc đã xác minh:

- Bảy file nguồn khớp byte với commit cố định; 1.167 khóa nối một-một.
- 5.835 nhãn khớp quy tắc S so với I/R, không sai khác.
- Nhãn và MIC trong mười file dự đoán test khớp nguồn, không trùng accession trong từng lượt.
- Không huấn luyện lại, thay threshold hoặc thay dự đoán đã lưu.
- Các kết quả R/S được ghi theo quy ước; các bản ghi chỉ có số đếm gộp I/R vẫn được đánh dấu cần đối chiếu từng mẫu.

Nguồn, SHA256 và số đếm được lưu trong [LABEL_AUDIT.json](LABEL_AUDIT.json). Script [audit_labels.py](audit_labels.py) chỉ kiểm tra metadata và dự đoán đã lưu.

[Kiểm tra bản xuất Excel](WORKBOOK_CHECKS.json) xác nhận không có lỗi công thức, giữ nguyên số tham chiếu Klebsiella và cấu hình hiển thị của bốn sheet cũ. Bản workbook trước không thay đổi.

Việc còn lại có ý nghĩa cho báo cáo kế tiếp là xác minh phiên bản AST lịch sử và metadata thuốc phối hợp/censoring; ghi rõ đích S so với I/R hoặc một nhiệm vụ S/I/R khác; rồi mới diễn giải kết quả của các nhánh biểu diễn mới. Không thay nhãn huấn luyện hiện tại chỉ bằng cách đổi tên lớp 1 thành R.
