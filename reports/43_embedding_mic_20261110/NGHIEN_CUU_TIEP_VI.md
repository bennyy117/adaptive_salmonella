# Nghiên cứu tiếp: biểu diễn dữ liệu và báo cáo VME/ME

Ngày cập nhật: **10/11/2026**, giờ Việt Nam.

**Cập nhật sau đợt này:** [đối chiếu từng accession](../44_label_audit_20261110/NGHIEN_CUU_TIEP_VI.md) đã xác minh 0=S, 1=I/R; báo cáo mới bổ sung số đếm R/I và phát hiện 28 dự đoán MIC không dương ở AXO. Các trạng thái “chờ xác minh nhãn” bên dưới phản ánh thời điểm của báo cáo này.

Đợt này hoàn thành đối chiếu tài liệu, kiểm toán số lỗi từ kết quả đã lưu và tạo bảng Excel để dùng trong báo cáo định kỳ. **Chưa tạo embedding, huấn luyện hoặc đánh giá mô hình mới.** Các cột chưa có kết quả được ghi rõ trạng thái.

## 1. Điều chỉnh đề xuất embedding

Nên mô tả đề xuất là **hai loại biểu diễn trình tự sinh học: DNA và protein**, kèm một nhánh văn bản tùy chọn. Danh sách DNABERT, SapBERT, ESM-2 không tương ứng với ba bộ mã hóa DNA.

| Thành phần | Đầu vào đúng | Cách gọi trong báo cáo | Điểm cần kiểm tra trước khi dùng |
| --- | --- | --- | --- |
| DNABERT / DNABERT-2 | Chuỗi nucleotide | Biểu diễn trình tự DNA | Có trình tự DNA thật và quan hệ giữa sequence, gene và isolate. DNABERT-2 là một mô hình riêng, cần ghi đúng phiên bản. |
| ESM-2 | Chuỗi amino acid | Biểu diễn trình tự protein | Phân biệt protein đại diện của cluster với protein thực tế của từng isolate. |
| SapBERT | Tên, thuật ngữ và thực thể y sinh dạng văn bản | Biểu diễn ngữ nghĩa văn bản | Không gọi là nucleotide embedding. Chú giải lấy từ phenotype có thể làm rò rỉ nhãn. |

[DNABERT-2](https://arxiv.org/abs/2306.15006) học biểu diễn DNA và thay token k-mer bằng BPE. [ESM-2](https://github.com/facebookresearch/esm) là mô hình ngôn ngữ protein; ESMFold là mô hình dự đoán cấu trúc có liên quan nhưng khác nhiệm vụ. [SapBERT](https://aclanthology.org/2021.naacl-main.334/) học sự tương ứng giữa các tên gọi của thực thể y sinh.

Nếu tên được đề xuất ban đầu thực ra là **DNABERT-S**, cần ghi lại chính xác: đây là mô hình embedding DNA phục vụ phân biệt loài, khác SapBERT. Mục tiêu phân biệt loài cũng không tự chứng minh ích lợi cho dự đoán phenotype trong một loài. [Bài DNABERT-S](https://arxiv.org/abs/2402.08777).

## 2. Phân biệt biểu diễn thuốc 1D, 2D và 3D

| Nhánh biểu diễn | Dữ liệu được mô tả | Ví dụ phù hợp | Sửa cách gọi ban đầu |
| --- | --- | --- | --- |
| Chuỗi / 1D | SMILES hoặc một chuỗi ký hiệu phân tử | ChemBERTa | ChemBERTa nhận SMILES, không trực tiếp nhận ảnh 2D hoặc tọa độ 3D. |
| Graph / 2D | Nguyên tử và liên kết | Molecular graph, fingerprint cấu trúc | Cần nói rõ graph hóa học hay ảnh cấu trúc 2D; đây là hai đầu vào khác nhau. |
| Hình học / 3D | Tọa độ nguyên tử và conformer | Biểu diễn phân tử 3D, ví dụ Uni-Mol | Cần ghi nguồn hình học và trạng thái phân tử; không gọi chung là AlphaFold. |
| Cấu trúc phức hợp | Protein cùng ligand hoặc các thành phần sinh học | AlphaFold 3 | Đây là bài toán cấu trúc phức hợp, khác nhánh mã hóa một phân tử thuốc độc lập. |

[ChemBERTa](https://arxiv.org/abs/2010.09885) học từ SMILES. Mặc dù SMILES biểu diễn tính liên kết của phân tử, đầu vào của bộ mã hóa vẫn là chuỗi. [Uni-Mol](https://github.com/deepmodeling/Uni-Mol) là ví dụ về học biểu diễn hình học phân tử. [AlphaFold 3](https://www.nature.com/articles/s41586-024-07487-w) dự đoán cấu trúc chung của phức hợp gồm protein, acid nucleic, phân tử nhỏ và các thành phần khác. Kết quả cấu trúc không tự tương đương với ái lực liên kết hoặc MIC.

Vì vậy, trong báo cáo có thể giữ ý tưởng so sánh ba dạng biểu diễn nhưng đổi nhãn thành **SMILES/ChemBERTa, graph hóa học 2D, hình học phân tử 3D**. Nhánh cấu trúc phức hợp cần một câu hỏi nghiên cứu và dữ liệu riêng.

## 3. Đọc đúng Table 2 của bài tham chiếu

Table 2 đã có cặp **VME, ME** cho XGBoost, 8-mer CNN và 10-mer CNN. Dòng All của 10-mer CNN là **0,034 / 0,131**; XGBoost là **0,031 / 0,037**. Chúng là tỷ lệ 0–1. Bài sử dụng CLSI 2023 cho đánh giá hiện tại và lưu ý chuẩn của các nghiên cứu trước khác nhau. [Ryu và cộng sự, Table 2](https://www.nature.com/articles/s41598-024-75973-2).

Bảng Excel giữ nguyên số liệu công bố và thêm hai cột cho mỗi phương pháp mới. Các số ở bảng Klebsiella không được thay bằng số Salmonella. Giá trị N/A và NaN của nguồn được giữ nguyên. Không suy ngược số ca lỗi bằng cách nhân tỷ lệ đã làm tròn với số mẫu.

Mẫu số Resistant/Susceptible ở bảng hiện tại không phải mẫu số mặc định của mọi nghiên cứu cũ. Ví dụ, một thuốc có n S bằng 0 trong đánh giá hiện tại vẫn có thể có ME được công bố ở nghiên cứu dùng chuẩn khác.

## 4. Định nghĩa VME và ME để báo cáo nhất quán

Với nhãn tham chiếu và nhãn dự đoán theo S/I/R:

\[
\mathrm{VME}=\frac{n(\text{tham chiếu R, dự đoán S})}{n(\text{tham chiếu R})},
\qquad
\mathrm{ME}=\frac{n(\text{tham chiếu S, dự đoán R})}{n(\text{tham chiếu S})}.
\]

Nhân 100 nếu hiển thị phần trăm. Mẫu số bằng 0 thì ghi **không tính được**, không ghi 0%. Các sai khác liên quan đến nhóm I được báo cáo theo định nghĩa đã chọn, không tự chuyển thành VME hoặc ME. [FDA, AST Systems, phần Glossary](https://www.fda.gov/files/Guidance-for-Industry-and-FDA--Class-II-Special-Controls-Guidance-Document--Antimicrobial-Susceptibility-Test-%28AST%29-Systems.pdf).

Chỉ trong bài toán nhị phân đã xác nhận **1 = R, 0 = S**, không gộp I hay nhóm khác vào một trong hai lớp, mới có thể đồng nhất:

- VME = FN / (TP + FN) = 1 − recall của lớp R.
- ME = FP / (TN + FP) = 1 − specificity của lớp S.

Nếu dữ liệu là **R so với không-R**, FNR không mặc nhiên là tỷ lệ R bị gọi thành S, vì không-R có thể chứa I. Tương tự, FPR dùng mẫu số không-R không mặc nhiên là ME. Với EUCAST, I hiện mang nghĩa “susceptible, increased exposure”; phải ghi chuẩn và phiên bản thay vì coi I của mọi nguồn là cùng một khái niệm. [EUCAST: clinical breakpoints](https://www.eucast.org/bacteria/development-of-clinical-breakpoints-and-ecoffs/about-clinical-breakpoints/).

Đối với hồi quy MIC, cần xác định đơn vị, breakpoint đúng loài/thuốc, phiên bản và cách xử lý các giá trị dạng ≤ hoặc > trước khi chuyển sang S/I/R. Ngưỡng xác suất 0,5 của bộ phân loại không phải breakpoint MIC. Accuracy, EA trong một bậc pha loãng và VME/ME trả lời những câu hỏi khác nhau.

## 5. Số lỗi kiểm tra lại từ dự đoán test hiện có

Nguồn là năm file `results/gr1_gcn/classification_*_test_predictions.csv`. Mỗi thuốc có 234 mẫu test. Số đếm được tính lại từ nhãn và dự đoán đã lưu, rồi đối chiếu `classification_audit.csv`; không chạy lại mô hình.

**FNR/FPR trong bảng dưới đây là lỗi theo nhãn nhị phân nguồn. VME/ME lâm sàng còn chờ xác minh ý nghĩa nhãn và cách xử lý I.**

| Thuốc | n nhãn 1 | n nhãn 0 | FN | FP | FNR nhị phân | FPR nhị phân |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| AMP | 40 | 194 | 31 | 3 | 77,50% | 1,55% |
| AUG | 28 | 206 | 26 | 2 | 92,86% | 0,97% |
| AXO | 14 | 220 | 14 | 0 | 100,00% | 0,00% |
| CHL | 25 | 209 | 25 | 0 | 100,00% | 0,00% |
| FOX | 14 | 220 | 14 | 0 | 100,00% | 0,00% |

AXO, CHL và FOX có accuracy cao nhờ lớp 0 chiếm đa số, nhưng dự đoán toàn lớp 0. Đây là phát hiện về giới hạn của kết quả đã có, chưa phải đánh giá lâm sàng theo S/I/R.

Ví dụ về bất định do mẫu nhỏ: FNR của AMP là 31/40, Wilson 95% khoảng **62,50–87,68%**. FPR của AXO bằng 0/220 nhưng cận trên Wilson 95% vẫn khoảng **1,72%**. Đây là khoảng nhị thức mô tả một tập đánh giá, chưa tính phụ thuộc giữa các isolate hoặc bất định do chọn mô hình/split.

## 6. Validation phải trình bày riêng

Các lượt AMP gần đây dùng 117 mẫu validation, gồm 20 nhãn 1 và 97 nhãn 0. Tại ngưỡng 0,5:

| Phương pháp | Seed | FN | FP | FNR nhị phân | FPR nhị phân |
| --- | ---: | ---: | ---: | ---: | ---: |
| GCN gốc | 42 | 12 | 1 | 60,00% | 1,03% |
| GCN weighted | 42 | 5 | 3 | 25,00% | 3,09% |
| GCN weighted | 7 | 9 | 3 | 45,00% | 3,09% |
| GCN protein ID | 42 | 2 | 1 | 10,00% | 1,03% |
| LR protein presence | 42 | 3 | 1 | 15,00% | 1,03% |

Các lượt này chưa cung cấp kiểm chứng test mới. Validation đã được dùng chọn checkpoint và xem qua nhiều đợt nghiên cứu. Mức chênh một mẫu giữa GCN ID và LR không đủ để khẳng định ưu thế tổng quát của embedding hoặc graph. Protein ID đang có cũng **khác sequence embedding ESM-2**.

Nguồn: `identity_pilot_20261108/threshold_metrics.csv`, `identity_presence_control_20261108/metrics.csv`, `loss_seed_recheck_20261107/metrics_by_seed.csv` trong thư mục kết quả GR1. Các quy tắc ngưỡng khác và các tập train/OOF/nhóm con được giữ trong bảng chi tiết.

## 7. Những điểm dữ liệu quyết định hướng nghiên cứu tiếp

**Trình tự đại diện và trình tự theo isolate.** Báo cáo dự án đang ghi nhận 3.183 protein đại diện cho 2.352/18.125 cluster gene, còn graph chính dùng 810 protein. Một vector từ trình tự đại diện dùng chung giữa các isolate có thể bổ sung thông tin về protein hiện diện, nhưng không tạo ra thông tin allele riêng cho isolate. Cần công bố độ phủ sequence và loại sequence thực sự có, tránh gọi biểu diễn của protein tham chiếu là biểu diễn trình tự riêng của từng chủng.

**DNA thật.** Có protein amino acid không đồng nghĩa đã có chuỗi nucleotide tương ứng. Không suy rằng có thể khôi phục chính xác DNA từ amino acid. Trước khi ghi DNABERT là phương pháp sẵn sàng, cần xác minh nguồn DNA và mapping ở mức dữ liệu.

**Thuốc trong các mô hình hiện tại.** Năm mô hình GR1 phân loại hiện được xây riêng theo từng thuốc. Nếu mọi mẫu trong một mô hình đều nhận cùng vector của một thuốc, vector đó không mang thông tin thay đổi giữa các isolate. Với kiến trúc có bias, phần vector hằng còn có thể được hấp thụ vào bias. Đây là suy luận về thiết kế mô hình, không phải kết quả thực nghiệm. Cần phân biệt câu hỏi dự đoán cho isolate mới ở thuốc đã thấy với câu hỏi chuyển sang thuốc chưa thấy.

**Số thuốc độc lập.** Nhiều cặp isolate–thuốc không làm tăng số phân tử thuốc khác nhau. Với năm thuốc, bằng chứng về tổng quát hóa hóa học còn hạn chế. Không diễn giải cải thiện trên các cặp dữ liệu quen thuộc thành khả năng dự đoán cho thuốc mới.

**Tính độc lập của đánh giá.** Khác accession hoặc khác membership graph chưa đảm bảo độc lập về dòng di truyền. Khi báo cáo mở rộng, cần ghi rõ quan hệ giữa train và tập đánh giá, các trùng lặp đã biết và việc tập validation đã được sử dụng trước đó. Không dùng bảng Klebsiella như một đối chứng thống kê trực tiếp cho Salmonella.

## 8. Việc cần hoàn tất cho báo cáo định kỳ tiếp theo

1. **Chốt ý nghĩa nhãn:** ghi nguồn nhãn, cách xử lý I, chuẩn breakpoint và phiên bản. Chỉ sau đó mới điền VME/ME lâm sàng thay cho trạng thái chờ xác minh.
2. **Chốt dữ liệu của từng nhánh:** DNA, protein, văn bản, SMILES, graph hay tọa độ; sequence theo isolate hay sequence đại diện; số mẫu có dữ liệu và số thiếu.
3. **Đăng ký phương pháp bằng tên đầy đủ:** mỗi cấu hình phải có đầu vào, trạng thái đã/chưa chạy và tập đánh giá. Các tên embedding trong bảng mẫu hiện chỉ là vị trí dành cho báo cáo.
4. **Báo cáo số đếm cùng tỷ lệ:** VME numerator/n R, ME numerator/n S, số I và số bị loại, cùng khoảng bất định phù hợp. Giữ accuracy/EA hoặc các chỉ số MIC bên cạnh để tránh đánh giá dựa trên một chỉ số.
5. **Tách kết quả theo mức bằng chứng:** train, OOF, validation và test; không thay kết quả test gốc bằng pilot validation tốt hơn. Giữ cả kết quả âm và các seed đã báo cáo.

Ở hàng All, tỷ lệ micro phải lấy tổng số lỗi chia tổng mẫu số hợp lệ của cùng tập cặp isolate–thuốc. Tỷ lệ macro là trung bình các tỷ lệ theo thuốc và cần nhãn riêng. Không cộng dòng All với dòng chi tiết, không cộng các bản ghi lặp giữa các báo cáo.

## 9. Tệp bàn giao và kiểm chứng

Workbook: [Table2_VME_ME_20261110.xlsx](../../outputs/01a1c392-2156-7a30-b07d-b8cb6be15d59/Table2_VME_ME_20261110.xlsx).

- **Salmonella:** số lỗi test hiện có, một nhóm đối chiếu validation và trạng thái đánh giá hồi quy MIC.
- **Table2_Kp:** 21 dòng dữ liệu Table 2 gốc, gồm All và 20 thuốc; thêm cặp VME/ME cho bảy vị trí phương pháp mới.
- **Table2_Salmonella:** mẫu báo cáo test với cặp VME/ME cho tám vị trí phương pháp; chưa điền số lâm sàng khi nhãn chưa được xác minh.
- **Saved_metrics:** 486 bản ghi metric từ 23 CSV có đủ TP/FP/FN/TN; tính FNR/FPR bằng công thức. Danh mục nguồn nằm cạnh dữ liệu.

486 là **số bản ghi metric**, không phải 486 thí nghiệm độc lập. Có các dòng lặp giữa bảng tổng hợp và bảng thành phần, train/validation/test, fold OOF, nhóm con và đối chứng nhãn. Các trace giữa epoch được loại khỏi tập kết quả cuối. Năm kết quả hồi quy MIC được ghi riêng là chưa có phân loại S/I/R hợp lệ để tính VME/ME.

Đã kiểm tra tính nguyên và không âm của số đếm, tổng confusion matrix so với n, recall so với TP/(TP+FN) ở các hàng có dữ liệu; tính lại năm confusion matrix test từ dự đoán; đối chiếu tổng n R/n S của bảng nguồn; kiểm tra công thức và render workbook. Manifest nguồn, SHA256 và kết quả kiểm tra lưu trong [METRIC_PROVENANCE.json](METRIC_PROVENANCE.json).
