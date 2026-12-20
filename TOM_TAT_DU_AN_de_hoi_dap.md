# Tóm tắt dự án dự đoán kháng kháng sinh ở Salmonella

Tài liệu nền, dùng để trả lời câu hỏi của giảng viên hướng dẫn.
Cập nhật ngày 16 tháng 11 năm 2026 (bổ sung mục 10b, kết quả giai đoạn 2, gồm cả phần tự bác bỏ chuyện cắt bớt cột). Đi kèm deck `slides/49_dataset_and_new_architecture.pptx` (11 trang) và kịch bản `KICH_BAN_THUYET_TRINH_slide_49.md`.

---

## 0. Hướng dẫn cho trợ lý AI đọc tài liệu này

Nếu bạn là một mô hình ngôn ngữ đang được nhờ trả lời câu hỏi dựa trên tài liệu này, hãy tuân thủ đúng các quy tắc sau. Chúng không phải là tùy chọn phong cách, mà là kỷ luật nghiên cứu của dự án.

1. Trả lời bằng tiếng Việt, xưng "em", gọi người hỏi là "thầy", giọng sinh viên báo cáo.
2. **Chỉ dùng số có trong tài liệu này.** Không được suy ra, làm tròn khác đi, hay bịa thêm con số nào. Nếu tài liệu không có, hãy nói thẳng "chỗ này em chưa đo" hoặc "số này không có trong tài liệu".
3. **Không được tuyên bố vượt bài báo gốc.** Xem mục 3 để biết vì sao phép so sánh đó không thực hiện được.
4. **Không được tuyên bố vượt hồi quy logistic.** Kết quả là ngang bằng, và kiểm định thống kê không có ý nghĩa. Xem mục 7.
5. **Mỗi khi nhắc accuracy, phải nhắc mức sàn đi kèm.** Dữ liệu lệch lớp nặng nên accuracy là thang dễ. Xem mục 2.4.
6. Khi nói về kết quả âm, hãy nói thẳng, không vòng vo, không xin lỗi. Một kết quả âm có kiểm chứng tử tế vẫn là một kết quả.
7. Phân biệt rõ ba mức: **đã đo** (có số trong tài liệu), **suy luận** (đánh dấu rõ là suy luận), và **chưa làm**.

---

## 1. Dự án là gì, tóm tắt một đoạn

Dự đoán kiểu hình kháng kháng sinh của vi khuẩn *Salmonella* trực tiếp từ bộ gen, tức từ genotype suy ra phenotype, trên bộ dữ liệu 1.167 bộ gen của bài báo You và cộng sự năm 2025. Hướng hiện tại là áp dụng và cải tiến một kiến trúc mạng nơ ron đồ thị (GCN) đã dùng trong báo cáo GR1 trước đó. Qua nhiều đợt, nhánh đồ thị được chẩn đoán là hỏng vì lý do số học, được sửa, rồi được chứng minh là đồ thị không mang thông tin dự đoán; kết luận cuối là nút thắt nằm ở **độ phủ đầu vào**, không phải ở kiến trúc. Đợt mới nhất thay cách biểu diễn genome và đạt kết quả **ngang bằng** một mô hình hồi quy logistic mạnh, không vượt.

---

## 2. Bộ dữ liệu

### 2.1. Nguồn

- Kiểu hình kháng thuốc lấy từ **NARMS Now**, hệ thống giám sát kháng kháng sinh quốc gia của **CDC Hoa Kỳ**.
- Toàn bộ mẫu là ***Salmonella enterica* serovar Typhimurium**, phân lập từ bệnh nhân ở Mỹ. Đây là dữ liệu thật, không mô phỏng, nhưng **chỉ một serovar**.
- Giữ lại các mẫu vừa có kết quả kháng sinh đồ vừa có bộ gen giải trình tự đạt chuẩn, còn đúng **1.167 mẫu**.
- Trình tự tải từ NCBI, chú giải bằng pipeline chú giải bộ gen nhân sơ của NCBI.
- Dữ liệu lấy từ repository của bài báo tại commit cố định `e32c4d159772c954339731a35130d67629238d22`, có SHA256 lưu trong `results/gr1_gcn/manifest.json`.

### 2.2. Ba ma trận đặc trưng

| Ma trận | Kích thước | Cách tạo |
|---|---|---|
| Pangenome đầy đủ | 20.515 × 1.167 | Roary |
| **Gene phụ trợ (accessory)** | **18.125 × 1.167** | Bỏ gene lõi mà bộ gen nào cũng có |
| SNP lõi | 126.087 vị trí × 1.167 | MAFFT + SNP sites |
| Marker chuyên gia | 50 | Nhóm tác giả tự chọn |

Các đợt trước đã đo cả ba, **ma trận gene phụ trợ cho tín hiệu mạnh nhất**, nên nhánh hiện tại chỉ dùng nó. Mỗi ô chỉ là **0 hoặc 1**: có mang cụm gene đó hay không. Không có số bản sao, không có vị trí trên nhiễm sắc thể. Thông tin rất thô.

### 2.3. Nhãn

Năm kháng sinh, chọn vì đủ số ca kháng để học: **AMP** (ampicillin), **AUG** (amoxicillin clavulanic), **AXO** (ceftriaxone), **CHL** (chloramphenicol), **FOX** (cefoxitin).

| Thuốc | S (nhạy) | I (trung gian) | R (kháng) | **Nhãn dương thật sự = I + R** | Tỉ lệ dương |
|---|---|---|---|---|---|
| AMP | 968 | 0 | 199 | **199** | 17,1% |
| AUG | 1.028 | 68 | 71 | **139** | 11,9% |
| AXO | 1.096 | 0 | 71 | **71** | 6,1% |
| CHL | 1.041 | 11 | 115 | **126** | 10,8% |
| FOX | 1.096 | 8 | 63 | **71** | 6,1% |

Ba cột đầu lấy từ bảng S1 phụ lục bài báo. **Cột thứ tư là điểm cần nhớ:** nhãn nhị phân đưa vào mô hình bằng trung gian cộng kháng, chứ không phải chỉ cột kháng. Đã kiểm lại từng thuốc với ma trận nhãn trong kho. Nếu đối chiếu số với bảng trong bài báo mà thấy lệch ở AUG, CHL, FOX thì đây là nguyên nhân. Về mặt lâm sàng, gộp trung gian vào nhóm dương là chọn thiên về an toàn, thà cảnh báo nhầm hơn bỏ sót.

Dự án giữ nguyên file nhãn 0/1 của tác giả, không tự mã hóa lại S/I/R.

### 2.4. Chia tập và mức sàn

Chia **816 train / 117 validation / 234 test**, phân tầng riêng theo từng thuốc, nên phép chia của AMP khác phép chia của FOX. Giữ y nguyên cách chia của mọi nhánh trước để kết quả còn so sánh được.

Quy trình: train để học, validation để chọn checkpoint và cấu hình, **test chạy đúng một lần** sau khi chốt xong mọi thứ.

| Thuốc | Dương trong train 816 | Trong validation 117 | Trong test 234 | **Mức sàn: accuracy khi luôn trả lời nhạy** |
|---|---|---|---|---|
| AMP | 139 | 20 | 40 | **0,8291** |
| AUG | 97 | 14 | 28 | **0,8803** |
| AXO | 50 | 7 | 14 | **0,9402** |
| CHL | 88 | 13 | 25 | **0,8932** |
| FOX | 50 | 7 | 14 | **0,9402** |
| **Trung bình** | | | | **0,8966** |

**Cách đọc accuracy cho đúng.** Mức sàn là điểm mà một mô hình không học gì cũng đạt, chỉ cần luôn trả lời "nhạy". Ví dụ FOX: trong 234 mẫu test chỉ có 14 ca kháng, nên trả lời "nhạy" cho tất cả đã đúng 220 trên 234, tức 0,9402. Từ mức sàn lên 1,0 chỉ còn đúng 14 mẫu để lấy, và 14 mẫu đó chính là 14 ca kháng. Vì vậy phải luôn hỏi: mô hình lấy được bao nhiêu trong khoảng trống đó.

Validation chỉ có **7 đến 20 ca dương** mỗi thuốc. Mọi chênh lệch nhỏ đo trên validation phải coi là nhiễu.

### 2.5. Nhìn kỹ ma trận gene phụ trợ

| Số đo trên 1.167 bộ gen | Giá trị |
|---|---|
| Số cột gene phụ trợ | 18.125 |
| Gene có mặt mỗi bộ gen, trung vị | 2.238 |
| Mật độ ma trận | 12,4% |
| Cột chỉ xuất hiện ở đúng một bộ gen | **7.504** |
| Cột còn lại sau khi giữ tần suất 1% đến 99% | **4.073** |
| Gene có mặt trong dải đó, trung vị | 884 |

7.504 cột chỉ xuất hiện ở một bộ gen gần như chắc chắn là nhiễu lắp ráp chứ không phải tín hiệu học được, nên loại. Từ vựng tính riêng trên tập train từng thuốc nên không rò rỉ, dao động 3.956 đến 4.018 cột.

**Hệ số co ρ, con số quan trọng nhất của toàn bộ chẩn đoán.** Cohort này gần như một dòng, các bộ gen giống nhau rất nhiều.

| Cách biểu diễn | Hai bộ gen khác nhau trung bình | ρ |
|---|---|---|
| Graph trên 810 protein STRING | 27,9 trên 744 phần tử | **0,0376** |
| Dải gene phụ trợ 1% đến 99% | 563,6 trên 884 phần tử | **0,6375** |

ρ lớn gấp khoảng **17 lần** khi đổi đối tượng biểu diễn. Khi lấy trung bình để đọc ra một vectơ cho cả bộ gen, phần khác biệt chỉ còn chưa tới 4% độ lớn ở cách cũ, gần như bị xóa sạch. Đây là nguyên nhân gốc của mọi hỏng hóc ở nhánh đồ thị.

### 2.6. Một mẫu cụ thể, và nguồn gốc đặc trưng chiều dài protein

Mẫu ví dụ chọn bằng quy tắc, không chọn tay: kháng cả năm thuốc, nằm trong tập train của cả năm thuốc, số gene ở mức trung vị trong nhóm đó. Kết quả là `GCA_006484205.1_PDT000526050.1`.

| Thông tin của mẫu này | Giá trị |
|---|---|
| Serovar và nguồn | S. Typhimurium, NARMS Now |
| Kiểu hình 5 thuốc | kháng cả năm |
| Cột gene phụ trợ có mặt | 2.339 trên 18.125 |
| Có mặt trong dải 1% đến 99% | 989 trên 4.073 |
| Protein ánh xạ được sang STRING | 730 trên 810 |
| Cạnh trong đồ thị riêng của nó | 16.991 |

Ba đặc trưng node của mô hình đồ thị cũ, lấy ba protein làm ví dụ:

| Đặc trưng | marA | acrD | barA |
|---|---|---|---|
| Bậc trong bộ gen này | 43 | 32 | 247 |
| Điểm STRING trung bình | 455,6 | 533,6 | 361,8 |
| Chiều dài protein (axit amin) | 144 | 1.037 | 918 |

**Chiều dài protein lấy từ đâu:** từ file thông tin protein của STRING, taxon `99287`, tức bộ protein tham chiếu của chủng *Salmonella* Typhimurium LT2, cột `protein_size`. Đây là chú giải có sẵn, không phải số đo trên từng mẫu.

**Hệ quả quan trọng, đã kiểm bằng số:** chiều dài protein là thuộc tính của protein tham chiếu, **không thay đổi giữa các mẫu**. marA dài 144 axit amin ở cả 1.167 bộ gen. Cả 810 protein cộng lại chỉ có 484 giá trị chiều dài khác nhau. Nghĩa là trong ba đặc trưng node, **không đặc trưng nào thật sự đo mẫu đang xét**; thứ duy nhất biến thiên là protein nào có mặt, còn bậc và điểm trung bình chỉ đổi theo vì hàng xóm biến mất.

---

## 3. Bài báo gốc, và một đính chính quan trọng

**Trích dẫn:** You, Yujie; Tan, Kan; Jiang, Zekun; Zhang, Le. *"Developing a Predictive Platform for Salmonella Antimicrobial Resistance Based on a Large Language Model and Quantum Computing."* Engineering, 2025, 48(5): 174–184. DOI `10.1016/j.eng.2025.01.013`. Đây là reference [1] của khóa luận và là nguồn của bộ dữ liệu.

**Phương pháp của họ, bốn phần:**
1. Chọn đặc trưng hai bước: chi bình phương lọc thô, rồi CMIM (conditional mutual information maximization) chọn tinh, lấy ra 50 đặc trưng.
2. Tinh chỉnh mô hình ngôn ngữ lớn **Qwen2 bằng LoRA**, đặt tên **SARPLLM**.
3. **QSMOTEN**: biến thể SMOTE "lượng tử hóa" để sinh thêm mẫu lớp thiểu số.
4. Nền tảng dự đoán trực tuyến kèm đồ thị tri thức.

### Đính chính: bài báo KHÔNG công bố accuracy

Phần Results của bài viết rõ: *"Considering the imbalanced resistant and sensitive antimicrobial labels... we use the F1-score to evaluate the predictive performance."* **Chỉ F1.** Không accuracy, không AUC, không precision hay recall riêng. Con số phần trăm duy nhất trong phần kết quả là "greater than 85%", mà cũng không gắn với metric nào.

**Con số "95% accuracy" là của báo chí, không có trong bài báo.** Nó xuất hiện trên các trang tin viết lại (LabMedica, Quantum Zeitgeist đặt tít "95% Accuracy"). Thông cáo báo chí của chính nhà xuất bản chỉ nói mô hình đạt F1 cao. Ghi chú cũ của dự án từng chép lại thành "headline ~95% accuracy" và con số đó đã lan vào nhiều tài liệu nội bộ; **đã gỡ khỏi deck 49 và kịch bản ngày 15/11/2026.**

**Bảng phụ lục (Table S4).** Tiêu đề: *"The T-test results of AMP and FOX antimicrobials on prediction models with 50 features"*. Chỉ hai thuốc AMP và FOX, dạng mean cộng variance của nhiều lần chạy. Caption **không ghi metric**, nhưng câu duy nhất trong bài trích Table S4 cũng là câu nói F1, nên đây **gần như chắc chắn là F1** (đây là suy luận, bảng không tự ghi).

**Đã kiểm lại từ nguồn sơ cấp ngày 17/11/2026.** Rà toàn văn tệp phụ lục `1-s2.0-S209580992500030X-mmc1.docx` có trong repo: nó **không chứa một lần nào** các từ `accuracy`, `F1`, `AUC`, `precision`, `recall`. Nên phần đính chính trên được xác nhận, và câu "gần như chắc chắn là F1" vẫn phải tiếp tục ghi là **suy luận**. Bốn tệp khác trong repo còn trình bày 0,911 và 0,951 như accuracy của bài báo, đã sửa; xem `results/gr1_gcn/CORRECTION_20261117.md`.

| Mô hình trong Table S4 | AMP | FOX |
|---|---|---|
| SARPLLM (mô hình của họ) | 0,911 | 0,951 |
| Hồi quy logistic | **0,915** | 0,923 |
| Rừng ngẫu nhiên | 0,894 | 0,943 |
| SVM | 0,912 | 0,920 |
| XGBoost | 0,894 | **0,952** |
| MLP | **0,926** | 0,930 |
| RPNN | 0,919 | 0,931 |

**Điểm đáng chú ý:** trên AMP, hồi quy logistic (0,915) và MLP (0,926) **của chính bài báo** đều cao hơn mô hình ngôn ngữ lớn mà họ đề xuất (0,911). Trên FOX, XGBoost 0,952 ngang SARPLLM 0,951. Nghĩa là hiện tượng "mô hình phức tạp chỉ ngang mô hình tuyến tính" **đã có sẵn trong bài gốc**. Đây không phải để chê bài báo, mà là bằng chứng cho thấy kết quả parity của dự án không phải do làm hỏng, mà là đặc điểm của bài toán trên bộ dữ liệu này.

### Vì sao không đối chiếu số với bài báo

Ba lý do, theo thứ tự quan trọng tăng dần:
1. **Khác metric.** Họ công bố F1, không có accuracy. Đặt accuracy của mình cạnh con số "95%" kia là so hai thứ khác nhau.
2. **Khác tập test.** Cùng bộ dữ liệu nhưng không cùng phép chia, nên không cùng phép thử.
3. **Khác quy trình đánh giá, và đây là chỗ nặng nhất.** Họ đo bằng kiểm định chéo 3 fold lặp 4 lần, trên 50 đặc trưng đã chọn theo nhãn, lại có bước QSMOTEN sinh thêm mẫu lớp thiểu số. Dự án đo một lần trên tập test giữ riêng 234 mẫu, không chọn đặc trưng theo nhãn, không sinh thêm mẫu. **Sinh thêm mẫu lớp thiểu số trước khi đánh giá thì đẩy F1 lên rất mạnh.** Nên dù có đặt F1 cạnh F1 thì hai con số vẫn không cùng thang.

Để tham khảo nội bộ (không dùng để tuyên bố): F1 test của dự án là AMP 0,8718 và FOX 0,8800, tức **thấp hơn** con số công bố của họ. Nhưng vì ba lý do trên, không được dùng phép so này theo cả hai chiều.

### Về dòng "retracted" trên trang tạp chí

Trang của tạp chí có dòng "This article has been retracted". Tuy nhiên ô ngày để trống, các đường dẫn tới thông báo rút đều trỏ về chỗ rỗng, và tra Crossref thì trường `updated-by` là null, không có thông báo rút nào được đăng ký. Kết luận: đây là ô template chưa điền, **bài báo không bị rút**.

---

## 4. Lịch sử các nhánh, và kết luận từng nhánh

Đây là phần quan trọng để trả lời câu hỏi "tại sao lại đi đường này".

### 4.1. GCN gốc trên graph protein: hỏng

Mỗi bộ gen là một đồ thị protein độc lập. Từ 18.125 cột gene phụ trợ, chỉ **812 cột ánh xạ được vào 810 protein STRING Salmonella LT2 v12.0**, tức khoảng 4,5% số cột. Ba đặc trưng node: bậc trong đồ thị, điểm STRING trung bình các cạnh kề, chiều dài protein tham chiếu.

Kiến trúc: `GCN 3→128 → ReLU → GCN 128→128 → ReLU → Mean Pooling → Linear 128→64 → ReLU → Dropout 0,3 → Linear 64→1`. Adam lr 0,001, batch 32, 200 epoch, seed 42. 25.345 tham số.

**Kết quả: F1 test trung bình 0,0942, recall 0,0593.** Gần như dự đoán toàn nhãn nhạy.

### 4.2. Chẩn đoán: mean pooling làm sập điều kiện số

Đo trực tiếp trên checkpoint:

| Số đo | Giá trị |
|---|---|
| Node mỗi graph: min / trung vị / max | 663 / 744 / 757 |
| Protein có mặt ở trên 95% bộ gen | 660 |
| Protein biến thiên trong khoảng 5% đến 95% | 100 |
| Hệ số co của trung bình đều, ρ | **0,0376** |

Vì hai bộ gen dùng chung khoảng 96% node, phép trung bình đều co thành phần phân biệt lại còn khoảng ρ. Hậu quả đo được: **36 đến 41 trên 64 đơn vị ẩn chết** trên toàn bộ 1.167 graph, **0 đơn vị dương còn hoạt động**, và ba thuốc có **trần xác suất dưới 0,5** (AXO 0,0732, FOX 0,1522, CHL 0,4344). Ba mô hình đó **không thể** gán nhãn kháng cho bất kỳ bộ gen nào, kể cả mẫu trong tập train. Đơn vị chết nhận gradient đúng bằng 0 nên Adam không cứu được.

### 4.3. Sửa readout (14-15/11/2026)

Chỉ chuẩn hóa vector readout, thêm **256 tham số** trên 25.345, không thêm bất kỳ thông tin đầu vào nào. Lúc suy luận đây là một phép affine cố định ước lượng từ batch huấn luyện.

**Kết quả: F1 test trung bình 0,0942 → 0,6767; recall 0,0593 → 0,6619; AP 0,3586 → 0,6559.** Ổn định trên hai seed.

### 4.4. Thêm danh tính protein (08/11/2026, nội dung báo cáo tuần trước)

Ba đặc trưng node cũ là thuộc tính của protein, không nói được protein nào là protein nào. Thêm một **vectơ danh tính 16 chiều** cho mỗi protein, học trong lúc huấn luyện. Từ vựng 806 protein cộng một ký hiệu cho protein lạ. Đầu vào node đi từ 3 lên 19 chiều. Tham số 25.345 → 40.305. Phép chiếu phần danh tính khởi tạo bằng 0 nên bước đầu logit trùng khít mô hình cũ.

Kết quả trên validation AMP (117 mẫu, 20 ca kháng, ngưỡng 0,5):

| Mô hình | Precision | Recall | F1 | AP | BCE |
|---|---|---|---|---|---|
| GCN 3 đặc trưng | 0,8889 | 0,4000 | 0,5517 | 0,7633 | 0,2834 |
| GCN + danh tính protein | 0,9474 | 0,9000 | **0,9231** | 0,8903 | 0,1491 |
| Hồi quy logistic trên vectơ hiện diện 810 protein | 0,9444 | 0,8500 | 0,8947 | **0,8982** | 0,1648 |

**Đọc đúng:** cải thiện đến từ việc cho mô hình biết **gene nào đang có mặt**, chứ chưa chứng minh được là nhờ cấu trúc đồ thị. Hồi quy logistic thường vẫn là mốc rất mạnh và còn có AP cao hơn.

### 4.5. Graph protein là null, ba đường độc lập cùng kết luận (15/11/2026)

Câu hỏi: đồ thị STRING có mang thông tin dự đoán ngoài việc gene nào có mặt không?

1. **Bỏ toàn bộ 19.461 cạnh** (A = I) chỉ làm AP validation trung bình giảm **0,013**, và chạy nhanh gấp đôi.
2. **Lọc tuyến tính Ŝ^k** trên vectơ hiện diện: tốt nhất trong 32 toán tử cho ΔAP +0,0196, nhưng **kiểm định chéo lồng nhau** (chọn lại cấu hình trong từng fold) cho **−0,0020** và **0 trên 5 thuốc** có ý nghĩa. Toàn bộ là winner's curse.
3. **50 lần hoán vị cạnh bảo toàn bậc: không lần nào kém hơn graph thật** (hoán vị trung bình +0,0494 so với graph thật +0,0196), p thực nghiệm **1,0**.

Phụ: lọc cạnh theo ngưỡng tin cậy STRING làm **tệ đi** ở mọi mức; trọng số theo combined_score cũng tệ đi.

**Kết luận: đồ thị protein STRING không mang thông tin dự đoán đo được.** Không nên đề xuất lại mô hình graph protein, graph tin cậy cao, hay embedding trên graph đó.

### 4.6. Giới hạn thật là độ phủ đầu vào

Dùng **toàn bộ 18.125 cột** gene thay vì 810 protein đã map nâng AP **0,0786 đến 0,2626**, có ý nghĩa sau hiệu chỉnh Holm ở **cả 5 thuốc**. Phần chưa map một mình đã ngang toàn bộ.

Trên cùng tập validation, tách được ba phần của khoảng thiếu:

| Nguồn thiếu hụt | Lượng AP |
|---|---|
| Do readout sai (đã sửa, thu lại được) | 0,2659 |
| Còn thiếu do kiến trúc | 0,0567 |
| **Còn thiếu do độ phủ đầu vào** | **0,1850** |

Phần do độ phủ **gấp khoảng 3 lần** phần do kiến trúc. Đây là cơ sở định lượng cho quyết định đổi cách biểu diễn thay vì chỉnh thêm lớp mạng.

### 4.7. Kiến trúc tập gene (đợt hiện tại, 15/11/2026)

Xem mục 5 và 6.

### 4.8. Các nhánh cũ, ngoài phạm vi hiện tại

*Phần này tóm tắt từ ghi chú dự án các đợt trước, dùng cohort và số thuốc khác với nhánh GR1 hiện tại. Nếu thầy hỏi sâu thì nói rõ là nhánh cũ, phạm vi khác.*

- **Chuyển serovar bằng đặc trưng trình tự — đây là kết quả tốt thật.** Huấn luyện trên Typhimurium, kiểm trên **2.675 bộ gen thuộc 8 serovar khác** (nguồn BV-BRC), đạt accuracy 0,925 và AUC 0,961 bằng đặc trưng allele/cơ chế. Đây là cách vượt bài báo một cách trung thực, vì dữ liệu gốc chỉ có một serovar.
- **Adaptive fusion:** chỉ ngang bằng mốc paper-ready 50, không có ý nghĩa thống kê. Viết theo hướng parity, không overclaim.
- **Graph attention (GAT) và label spreading:** chỉ parity hoặc kém hơn baseline. Oversmoothing trên graph bị dòng clonal chi phối. Không được nói GAT thắng.
- **Invariant Causal Prediction:** chọn gene bất biến bằng Cochran's Q. F1 cross-lineage không tăng có ý nghĩa, nhưng cho xếp hạng gene nhân quả tốt (tetR(A)).
- **Kiểm định thống kê C4:** đã thêm khoảng tin cậy bootstrap và kiểm định ghép cặp cho mọi bảng. Đặc trưng family thắng graph embedding có ý nghĩa ở cả 7 thuốc; Fisher cho QRDR p < 1e-74. **Nhưng giảm VME tổng thể KHÔNG có ý nghĩa (p = 0,47)** — đây là ranh giới của claim.
- **Dark matter AMR:** determinant đã biết giải thích 96 đến 100% ca kháng cho 6 trên 7 thuốc. FIS là dark matter duy nhất nhưng khôi phục được (residual AUC 0,88).
- **Co-resistance:** cấu trúc kháng chéo mô tả được, nhưng classifier chain **không** cải thiện dự đoán dưới nhãn sạch (null, p = 0,82).
- **Hồi quy MIC:** essential agreement 0,969.
- **Structural DHPS/SMX docking và MD:** kết quả âm nhất quán giữa WT và V256A.
- **Tính hợp lệ của kết quả chính:** dữ liệu khoảng 97% thuộc một dòng. AXO và FOX bền vững theo dòng; AMP, AUG, CHL bị nhiễu bởi cấu trúc quần thể.

---

## 5. Kiến trúc mới, chi tiết

**Ý tưởng một câu:** coi một bộ gen là một **tập hợp các gene đang có mặt**, không phải một đồ thị, và cũng không phải một vectơ 18.125 chiều.

Luồng xử lý, sáu bước:

1. **Tập gene.** Mỗi bộ gen là một tập khoảng 884 gene, trên từ vựng 4.073 cột đã lọc tần suất 1% đến 99%. Từ vựng tính riêng trên tập train từng thuốc nên không rò rỉ.
2. **Vectơ gene 64 chiều.** Học từ ma trận đồng xuất hiện của các gene, bằng **thông tin tương hỗ theo điểm dương (PPMI)** rồi **phân rã trị riêng**. Bước này **không dùng nhãn**, chỉ dùng dữ liệu train. Ý tưởng: gene hay đi cùng nhau (ví dụ cùng nằm trên một plasmid) sẽ có vectơ gần nhau.
3. **Pooling theo attention có học.** Thay vì lấy trung bình, mô hình học một trọng số cho mỗi gene, các trọng số cộng lại bằng 1 trong phạm vi từng bộ gen. **Đây chính là chỗ sửa cái hỏng ở mục 2.5:** phép trung bình bắt buộc chia đều nên phần khác biệt 4% bị chìm; attention được phép dồn trọng số vào đúng những gene khác nhau.
4. **Tổng có trọng số** thành vectơ 64 chiều, rồi chuẩn hóa.
5. **Lớp ẩn** 64 → 32.
6. **Cộng với một đường tuyến tính rộng** chạy thẳng trên vectơ hiện diện của toàn bộ từ vựng.

**Vì sao có đường rộng.** Nhờ nó mà mô hình **chứa hồi quy logistic như một trường hợp riêng**, nên nhánh attention chỉ phải học phần dôi ra. Và nhờ nó mà tách riêng được phần đóng góp của attention.

**Quy mô:** 10.154 đến 10.278 tham số, bằng khoảng **40%** mô hình đồ thị cũ (25.345).

**Cấu hình huấn luyện:** cùng split 816/117/234, Adam lr 1e-3, batch 32, 200 epoch, seed 42, checkpoint theo BCE validation thấp nhất, test đánh giá **đúng một lần**.

---

## 6. Kết quả

### 6.1. Thang cấu hình, chọn trên validation

| Rung | BCE val | AP val | F1 val | Recall val | Ca kháng nhận đúng |
|---|---|---|---|---|---|
| **G3_wide_attn** (được chọn) | **0,0662** | 0,9566 | 0,8979 | 0,8856 | **54 / 61** |
| A1_shuffle (đối chứng) | 0,0673 | 0,9544 | 0,9060 | 0,8899 | 53 / 61 |
| G2_wide (chỉ đường rộng) | 0,0754 | 0,9406 | 0,8641 | 0,8602 | 52 / 61 |
| G1_attn (chỉ attention) | 0,0821 | 0,9425 | 0,8820 | 0,8502 | 51 / 61 |
| G0_mean (pooling đều) | 0,0958 | 0,9114 | 0,8434 | 0,8074 | 49 / 61 |

Quy tắc chốt trước chọn **G3_wide_attn**. Thứ tự xác nhận hai điều: pooling đều kém nhất, và thêm attention vào đường rộng có cải thiện.

### 6.2. Test, đánh giá đúng một lần

| Thuốc | F1 mới | F1 mốc LR 18.125 cột | F1 GCN đã sửa | AP mới | AP mốc LR |
|---|---|---|---|---|---|
| AMP | 0,8718 | 0,8919 | 0,7143 | 0,9422 | 0,9258 |
| AUG | 0,8727 | 0,8727 | 0,6538 | 0,9086 | 0,8858 |
| AXO | 0,8387 | 0,8571 | 0,7879 | 0,9393 | 0,9564 |
| CHL | 0,8085 | 0,8333 | 0,7660 | 0,8223 | 0,8545 |
| FOX | 0,8800 | 0,7826 | 0,4615 | 0,9153 | 0,8828 |
| **Trung bình** | **0,8543** | 0,8475 | 0,6767 | **0,9055** | 0,9010 |

Các chỉ số khác trên test của cấu hình mới: **recall 0,8363** (so với 0,7964 của LR và 0,6619 của GCN đã sửa), **AUROC 0,9607**, **tỉ lệ bỏ sót ca kháng 0,1637** (so với 0,3381 của GCN đã sửa).

**Cột quan trọng nhất về mặt lâm sàng là tỉ lệ bỏ sót ca kháng: từ 0,3381 xuống 0,1637**, tức giảm đi một nửa. Bỏ sót một ca kháng nghĩa là kê một kháng sinh không có tác dụng.

Rung `G2_wide` cho F1 test 0,8358 và AP 0,8914, nên **riêng nhánh attention đóng góp thêm 0,0185 F1** trên test.

### 6.3. Ca kháng thật nhận đúng trên validation

| Thuốc | Số ca kháng | GCN đã sửa | LR 18.125 | **Kiến trúc mới** |
|---|---|---|---|---|
| AMP | 20 | 18 | 18 | 19 |
| AUG | 14 | 9 | 13 | 13 |
| AXO | 7 | 2 | 4 | 6 |
| CHL | 13 | 9 | 9 | 9 |
| FOX | 7 | 6 | 7 | 7 |
| **Tổng** | **61** | 44 | 51 | **54** |

**Không thuốc nào giảm**, nên lần này được phép nói là nhận diện ca kháng tốt hơn so với nhánh GCN. So với mốc LR thì hơn 3 ca, **chưa đủ để là một tuyên bố thống kê**.

### 6.4. Accuracy, luôn đọc kèm mức sàn

| | Accuracy trung bình 5 thuốc |
|---|---|
| Đoán tất cả là nhạy (mức sàn) | **0,8966** |
| GCN đã sửa readout | 0,9402 |
| Hồi quy logistic 18.125 cột | 0,9726 |
| **Kiến trúc mới** | **0,9709** |

**Balanced accuracy của kiến trúc mới là 0,9114**, tức con số accuracy không đến từ việc đoán tất cả là nhạy. Theo từng thuốc: AMP 0,9573, AUG 0,9701, AXO 0,9786, CHL 0,9615, FOX 0,9872.

Không đặt các con số này cạnh bài báo gốc, vì lý do ở mục 3.

---

## 7. Kết quả âm, bắt buộc phải nói

**Một. Chỉ ngang bằng hồi quy logistic, không vượt.** Mô hình mới cho AP test 0,9055 và F1 0,8543; hồi quy logistic trên đủ 18.125 cột cho 0,9010 và 0,8475. Chênh lệch trung bình AP là **+0,0045**, F1 là **+0,0068**. **McNemar p từ 0,5 đến 1,0 ở cả 5 thuốc.** Khoảng tin cậy duy nhất không chứa 0 là CHL, và nó **ngược chiều** (−0,0322). **Không được nói là vượt hồi quy logistic.**

**Hai. Embedding PPMI là null.** Cấu hình đối chứng `A1_shuffle` xáo ngẫu nhiên việc gán vectơ cho gene, cho BCE validation 0,0673 so với 0,0662 của bản thật, F1 0,9060 so với 0,8979, tức **tương đương**. Cấu trúc đồng xuất hiện gene không mang thêm thông tin nào đo được. Phần "học biểu diễn gene" của đề xuất đã bị dữ liệu bác bỏ. Cái giúp mô hình chạy được là **attention và đường rộng**, không phải vectơ gene.

**Ba. Attention chỉ tập trung nhẹ.** Hệ số tập trung chỉ **1,10 đến 2,13 lần** so với mức chia đều. Hai mươi gene trọng số cao nhất không chiếm ưu thế rõ rệt. Attention học được một phép tái trọng số nhẹ, chứ không chọn ra một nhóm determinant thưa. Chưa diễn giải thành sinh học; muốn diễn giải thì cần đối chiếu với danh sách gene kháng thuốc đã biết, việc đó chưa làm.

**Bốn. Đồ thị protein hoàn toàn null**, xem mục 4.5.

---

## 8. Kiểm chứng và kỷ luật quy trình

- **Kế hoạch chốt bằng văn bản trước khi chạy** (`PLAN.md`), gồm quy tắc chọn cấu hình. Chỉ chọn trên train và validation. **Test đánh giá đúng một lần.** Không thay ngưỡng hay chọn cấu hình theo điểm test. Không thay thế kết quả chính đã công bố trước đó.
- **Mười một kiểm tra đơn vị đều đạt**, trong đó: từ vựng không đổi khi đảo toàn bộ nhãn và giá trị của validation với test; công thức PPMI khớp tính tay; attention là một phân phối và bỏ qua phần đệm; trọng số đều bằng đúng trung bình; hàm đo trùng khớp từng chữ số với nhánh readout.
- **Replay độc lập bằng NumPy, 25 trên 25 lượt khớp:** sai khác AP, AUROC, F1 và BCE đều **bằng 0**; sai khác logit lớn nhất 5,3e-5, do float32 với float64.
- **Mốc LR 18.125 cột tái lập đúng số đã công bố trước đây:** AP validation AMP 0,9674, AUG 0,9812, AXO 0,9240, CHL 0,8462, FOX 1,0000.
- **Chống rò rỉ:** từ vựng và vectơ gene chỉ là hàm của dữ liệu train; mean/std của đặc trưng node chỉ tính trên train.

---

## 9. Giới hạn

1. **Ngang bằng chứ không vượt** hồi quy logistic, nên chưa có cơ sở nói kiến trúc này đáng dùng thay mô hình tuyến tính.
2. **Embedding PPMI là null**, phần đề xuất về học biểu diễn gene đã bị bác.
3. **Rò rỉ cấu trúc quần thể.** Kết quả chính vẫn đo trên một phép chia ngẫu nhiên của một cohort **gần như một dòng**. Rò rỉ này có thật và rất lớn: một mô hình chỉ biết dòng đạt AP 0,5690. **Nhưng giai đoạn 2 đã đo và cho thấy mô hình gene không sống nhờ phần rò rỉ đó** (hồi quy logistic chỉ mất 0,0183 AP khi dòng kiểm thử chưa từng thấy). Xem mục 10b.
4. **Chỉ một serovar trong dữ liệu huấn luyện.** Toàn bộ 1.167 mẫu là Typhimurium. Giả thuyết cơ chế thì đã kiểm trên 8 serovar khác, nhưng **mô hình** thì chưa.
5. **Một hạt giống ngẫu nhiên** cho mỗi cấu hình. Ở nhánh trước có chạy hai hạt giống, chênh nhau 0,0013, nên phương sai do hạt giống nhỏ so với các chênh lệch đang bàn. Dù vậy kết luận chính là parity, nên không phụ thuộc việc chọn hạt giống.
6. **816 bộ gen huấn luyện là ít.** Train loss xuống tới 0,0009 ở các rung có đường rộng, nên chỉ có checkpoint theo validation mới giữ cho kết quả dùng được.
7. **Validation chỉ 7 đến 20 ca dương**, nên mọi chênh lệch nhỏ đo trên validation là nhiễu.

---

## 10. Việc chưa làm và hướng tiếp theo

1. **Gộp các cột Roary của cùng một gene thành một đặc trưng** (xem mục 10b). Đây là giới hạn thật: `floR` bị xé thành 106 cột. BLAST vẫn cần nếu muốn nói "là gene blaCMY-2" chứ không chỉ "đi cùng blaCMY-2", nhưng catalog hiện không có trình tự cho chúng.
2. **Mở rộng độ phủ đầu vào.** Catalog trình tự đã phủ 2.352 trên 18.125 cột nhưng chỉ 812 cột qua được bộ lọc homology STRING. Nay đã biết bộ lọc đó loại đúng phần tín hiệu, nên đây là việc đáng làm nhất về mặt mô hình.
3. **Chạy lại quy trình của bài báo trên đúng phép chia của dự án**, nếu muốn so sánh cho công bằng.
4. Mục "leave-lineage-out" và "đo trên 8 serovar khác" **đã chạy xong đêm 16/11**, xem mục 10b.

---

> **Lưu ý đọc mục 10:** hướng tiếp theo trong mục 10 đã bị mục **10c** cập nhật.
> Việc đáng làm nhất còn lại không còn là gộp cột Roary (đã đo, mức trần nhỏ) mà
> là **mở rộng panel determinant trên nhiều bộ gen và nhiều serovar hơn**.

## 10b. Kết quả đêm 16/11/2026, giai đoạn 2

*Phần này chạy tự động qua đêm, chủ dự án **chưa duyệt lại**. Số liệu đã có kiểm chứng và kế hoạch chốt trước, nhưng khi báo cáo nên nói rõ đây là kết quả mới. Chi tiết đầy đủ ở `results/gr1_gcn/lineage_20261116/SUMMARY_VI.md`.*

### Phép chia ngẫu nhiên rò rỉ nặng, nhưng mô hình gene không sống nhờ phần rò rỉ

Một mô hình **chỉ biết bộ gen thuộc dòng nào, không có một cột gene nào**, đạt AP trung bình **0,5690** dưới phép chia ngẫu nhiên và nhận đúng **306 trên 606** ca kháng. Dưới phép chia theo dòng nó về **0,0664** và **0 ca**. Đó là phần một phép chia ngẫu nhiên cho không.

Nhưng các mô hình dựa trên gene thì gần như không mất gì khi dòng kiểm thử chưa từng thấy:

| Mô hình | AP chia ngẫu nhiên | AP chia theo dòng | Chênh |
|---|---|---|---|
| Hồi quy logistic 18.125 cột | 0,9242 | **0,9059** | **0,0183** |
| Kiến trúc tập gene | 0,8968 | 0,8676 | 0,0292 |
| Chỉ biết dòng | 0,5690 | 0,0664 | 0,5026 |

**Nghĩa là các con số đã công bố về cơ bản vẫn đứng vững.** Đây là câu trả lời cho giới hạn nặng nhất của dự án, và câu trả lời là tin tốt. Cohort cũng không có bộ gen nào trùng khít; trung vị khoảng cách tới bộ gen gần nhất là 93 gene.

Lưu ý: mức phân cụm `cluster_K20` ghi trong kế hoạch cũ **không dùng được** vì cụm lớn nhất chứa 96,9% cohort. Phải dùng `cluster_K150`.

### Kiến trúc mới vẫn không vượt, kể cả dưới phép chia theo dòng

AP 0,8676 so với 0,8975 của hồi quy logistic cùng dữ liệu. Kém có ý nghĩa ở AMP sau Holm (p 0,0468), không thuốc nào hơn có ý nghĩa. **Vẫn là parity.**

### Tìm ra lý do cơ chế khiến nhánh đồ thị protein là null

Đọc trọng số mô hình tuyến tính ra một **nguyên tố di động** gồm bốn cột (`FKE51_24750`, `EEK86_04735`, `group_8256`, `group_2239`), có mặt ở 65 trên 1.167 bộ gen. Không bộ gen nào mang lẻ một cột, Jaccard từng cặp 0,75 đến 0,95, nên đó là **một nguyên tố chứ không phải bốn gene**. **Mang nó thì kháng cả bốn beta lactam, precision 1,00.** `floR` thì mang là kháng chloramphenicol, precision 1,00.

**Không một gene quyết định nào nằm trong 812 cột mà nhánh đồ thị nhìn thấy.** Lý do: STRING dựng trên bộ protein tham chiếu nhiễm sắc thể của chủng LT2, còn gene kháng thuốc ở đây là gene thu nhận trên plasmid. Bộ lọc homology đã loại đúng những gene mang toàn bộ tín hiệu. Đây là lời giải cho hai kết quả âm trước đó: đồ thị protein null, và thiếu hụt do độ phủ gấp ba lần thiếu hụt do kiến trúc. **Không phải đồ thị dở, mà đồ thị được dựng trên tập gene không chứa câu trả lời.**

### Xác nhận trên 8 serovar khác, có chốt trước

Giả thuyết cơ chế và ngưỡng số được ghi vào văn bản **trước khi đọc một nhãn nào** của cohort ngoài, rồi mới chạy. Cohort ngoài: **2.662 bộ gen, 8 serovar không phải Typhimurium**, nguồn BV-BRC.

**10 trên 11 kiểm tra chốt trước đã đạt.**

| Determinant | Thuốc | Precision | Recall | F1 |
|---|---|---|---|---|
| **`CMY`** | **FOX (cefoxitin)** | **0,9890** | **0,9890** | **0,9890** |
| `CMY` | AUG | 0,9890 | 0,9524 | 0,9704 |
| `CMY` | AXO | 0,9780 | 0,6544 | 0,7841 |
| `FloR` | CHL | 1,0000 | 0,2434 | 0,3915 |
| `CTX-M` | FOX | **0,0000** | 0,0000 | 0,0000 |

Trong 182 bộ gen kháng cefoxitin, luật bắt đúng 180, sai 2 dương giả và 2 âm giả. Và phép tách cơ chế đúng dược lý: ESBL kiểu CTX-M không thủy phân cephamycin, nên trong 62 bộ gen mang CTX-M mà không mang CMY, số kháng cefoxitin là **0**.

Kiểm tra duy nhất **không đạt**: precision của CTX-M với AXO là 0,758 so với ngưỡng cam kết 0,85.

### Cắt bớt cột gene: đã thử, đã tự bác bỏ

Quét số cột giữ lại rồi lấy giá trị tốt nhất (`k = 500`) thì được +0,0263 AP dưới phép chia theo dòng. **Nhưng `k` đó đọc ra từ chính bảng kết quả.** Khi bắt buộc chọn `k` bằng một phép chia thứ hai nằm hẳn bên trong dữ liệu huấn luyện, fold giữ lại không tham gia bước nào, thì phần cải thiện **mất hẳn**:

| Thuốc | AP chọn lồng nhau | AP đủ 18.125 cột | Chênh |
|---|---|---|---|
| AMP | 0,8579 | 0,8901 | −0,0320 |
| AUG | 0,8751 | 0,9086 | −0,0341 |
| AXO | 0,9513 | 0,9470 | +0,0060 |
| CHL | 0,8355 | 0,8123 | +0,0231 |
| FOX | 0,9209 | 0,9295 | −0,0088 |
| **Trung bình** | **0,8882** | **0,8975** | **−0,0092** |

**0 trên 5 thuốc** có khoảng tin cậy loại trừ 0 theo chiều có lợi. Lý do: tập dùng để chọn `k` chỉ khoảng 128 bộ gen nên `k` chọn ra nhảy từ 5 tới đủ cột giữa các lượt của cùng một thuốc. **Con số phải dùng khi trình bày là −0,0092, không phải +0,0263.**

Phần **còn đứng vững** là chuyện khác: riêng AXO với FOX thì **5 cột gene cố định** đã cho AP 0,9236 và 0,9243, gần bằng mức dùng đủ 18.125 cột. Hai thuốc đó gần như là bài toán một cơ chế. AMP và CHL thì không.

### Định danh được nguyên tố mà không cần BLAST, và nó là blaCMY-2

Dự án có một bảng khác chưa dùng: `results/seqgraph_data/determ_allele.csv`, gồm **71 allele kháng thuốc có tên** cho đúng 1.167 bộ gen. ⚠️ **Nguồn gốc đã kiểm lại chính xác 17/11:** đây là bản giải mã cột `Resistance Determinants` của **chính bảng mẫu NARMS** (`data/gr1_gcn/source_samples.csv`), tức chú giải kiểu gen do NCBI sinh ra và đi kèm sẵn bộ dữ liệu, **không** phải một pipeline trình tự do dự án tự chạy như câu cũ ở đây viết. Nó vẫn **không suy ra được** từ ma trận Roary. Nên hỏi được: năm cột vô danh kia đánh dấu đúng tập bộ gen nào.

Kết quả: **cả năm cột nằm 100% bên trong tập bộ gen mang `blaCMY-2`**, và chỉ trong allele đó, chỉ một lớp thuốc duy nhất.

| Cột | Bộ gen mang | Đều mang blaCMY-2 | Phủ bao nhiêu phần blaCMY-2 |
|---|---|---|---|
| `FKE51_24750` | 65 | 65 | **65/66 = 0,9848** |
| `group_8256` | 62 | 62 | 0,9394 |
| `EEK86_04735` | 59 | 59 | 0,8939 |
| `group_2239` | 49 | 49 | 0,7424 |
| `group_2238` | 25 | 25 | 0,3788 |

Phép kiểm này **có thể bị bác**: quy tắc chốt trước ghi rằng nếu allele chứa cassette không phải một beta lactamase thì phải báo cáo là thất bại của giả thuyết. Nó là `blaCMY-2`. **Và điều đó đóng kín vòng với phép kiểm 8 serovar ở trên, vốn dùng đúng determinant CMY.** Cùng một cơ chế, xác nhận độc lập ở hai phía.

Câu chữ phải giữ đúng mức: "năm cột này đánh dấu đúng những bộ gen mang `blaCMY-2`", **không** phải "năm cột này là gene `blaCMY-2`". Chỉ trình tự mới nói được câu sau.

### Giới hạn thật: Roary xé một gene thành hàng chục cột

Phép đo trên để lộ một chuyện quan trọng hơn. Đối chứng của nó là cột Roary tên `floR` so với allele tên `floR`: cả 44 bộ gen mang cột đều mang allele, nhưng allele có 107 bộ gen mang. Đếm ra thì **106 cột Roary khác nhau** nằm bên trong tập mang `floR`, mỗi cột phủ 33% đến 50%, hợp của chúng phủ 107 trên 107.

Nghĩa là **Roary xé một gene thu nhận thành hàng chục cột**, vì gene trên nguyên tố di động được chú giải bằng locus tag riêng của từng chủng. Và chính điều đó giải thích vì sao thuốc này cần 5 cột mà thuốc kia cần 500:

| Thuốc | Số allele cần | Cột tốt nhất gói được bao nhiêu allele | AP với 5 cột |
|---|---|---|---|
| AXO, FOX | 1 (`blaCMY-2`) | **0,9848** | **0,924** |
| CHL | 1 (`floR`) | **0,4953** | 0,311 |
| AUG | 2 | 0,9848 | 0,532 |
| AMP | 4 | 0,4953 | 0,239 |

`blaCMY-2` may mắn có một cột gói gần trọn nó, nên AXO và FOX chỉ cần 5 cột. `floR` thì cột tốt nhất chỉ gói được một nửa, nên CHL cần hàng trăm cột để ghép lại. **Việc đáng làm nhất còn lại không phải mô hình mới, mà là gộp các cột của cùng một gene thành một đặc trưng.**

### Hai đính chính cho báo cáo giai đoạn 1

1. Hai cột đếm McNemar trong `comparison_*.csv` bị hoán vị. Giá trị p không đổi vì kiểm định đối xứng, và kết luận parity không đổi. Đã sửa, xem `results/gr1_gcn/geneset_20261115/CORRECTION_20261116.md`.
2. Giai đoạn 1 viết "attention chỉ tập trung nhẹ, chưa dám diễn giải thành sinh học". **Phát biểu đó sai vì dùng sai dụng cụ đo.** Đo bằng độ lệch chuẩn thì attention chọn đúng gene quyết định ở **6 đến 8,5 độ lệch chuẩn**, và chọn đúng theo từng thuốc: CHL bám `floR`, AXO và FOX bám nhóm beta lactam và bỏ qua `floR`.

## 10c. Kết quả đêm 17/11/2026, và nó đổi khung kết luận của cả dự án

### Panel 71 allele đánh bại cả 18.125 cột pangenome

Đây là kết quả quan trọng nhất của đêm 17/11. Kế hoạch chốt trước là bổ sung A7
trong `PLAN.md`, viết trước khi có một dòng code.

Câu hỏi: nếu một panel allele kháng thuốc **đã biết tên** làm bằng hoặc hơn cả ma
trận pangenome 18.125 cột, thì phần học máy trên pangenome đóng góp bao nhiêu.

Bốn mô hình, cùng fold leave lineage out, cùng một hồi quy logistic, khác nhau duy
nhất ở đặc trưng. AP gộp trên `L150v`:

| | AMP | AUG | AXO | CHL | FOX |
|---|---|---|---|---|---|
| **Panel 71 allele** | **0,9466** | **0,9545** | **0,9700** | **0,9188** | **0,9494** |
| Pangenome 18.125 cột | 0,8901 | 0,9086 | 0,9470 | 0,8123 | 0,9295 |
| Cả hai cùng nhau | 0,9025 | 0,9149 | 0,9538 | 0,8310 | 0,9351 |

Ba điều đọc ra:

1. **Panel hơn pangenome +0,0500 AP trung bình**, khoảng tin cậy loại trừ 0 ở AMP,
   AUG và CHL. Ở AXO và FOX thì hai đầu vào ngang nhau, đúng vì đó là hai thuốc
   một cơ chế.
2. **Nhồi pangenome vào panel thì xấu đi 0,0400 AP**, không phải tốt lên. Ba thuốc
   có khoảng tin cậy loại trừ 0, cả ba đều theo chiều có hại. 18.125 cột làm loãng
   tín hiệu của panel.
3. Một **quy tắc không có tham số nào** (mang allele `bla` thì đoán kháng beta
   lactam, mang allele phenicol thì đoán kháng CHL) ngang panel ở AMP (+0,0156,
   khoảng tin cậy chứa 0) và ở CHL (−0,0059, p = 0,25), nhưng sụp ở AXO (−0,4962)
   và FOX (−0,5146). Nghĩa là **toàn bộ giá trị của việc khớp mô hình nằm ở chỗ nó
   học được allele nào gây kháng cephalosporin**, không nằm ở việc học một hàm
   phức tạp. Điều này đã được viết ra trong kế hoạch **trước khi chạy**.

**Cảnh báo bắt buộc đi kèm, và phải nói ra mỗi lần trình bày con số này.** Bảng 71
allele là bản giải mã cột `Resistance Determinants` của **chính bảng mẫu NARMS** đi
kèm bộ dữ liệu, không phải một pipeline trình tự do dự án tự chạy, và **không suy
ra được** từ ma trận
Roary. Nên đây **không** phải "mô hình đơn giản thắng mô hình phức tạp trên cùng
dữ liệu". Đây là **một đầu vào khác và tốt hơn** thắng đầu vào mà cả bài báo gốc
lẫn dự án này đã dùng. Đó là kết luận về biểu diễn dữ liệu, không phải về kiến
trúc mô hình.

### Kết luận đó bền ở cả sáu điều kiện, và một dự đoán của em sai

Mọi con số trên đứng trên **một mức phân cụm** và **một hạt giống**. Bổ sung A16
kiểm lại ở hai chiều đó, chạy lại đúng cùng code:

| điều kiện | panel trừ pangenome | thêm pangenome vào panel |
|---|---|---|
| `L150v`, hạt giống 42 | **+0,0500** | −0,0400 |
| `R150`, hạt giống 42 | +0,0257 | −0,0187 |
| **`L300`, phân cụm mịn hơn** | **+0,0866** | −0,0748 |
| `R300` | +0,0457 | −0,0388 |
| `L150v`, hạt giống 7 | +0,0478 | −0,0387 |
| `R150`, hạt giống 7 | +0,0262 | −0,0201 |

**Panel thắng ở cả sáu ô, và thêm pangenome không giúp ở ô nào.** Đổi hạt giống
gần như không đổi gì.

**Nhưng dự đoán em viết trước khi chạy thì sai.** Em đoán ở `L300` khoảng cách sẽ
**co lại** vì phép chia mịn hơn thì dễ hơn. Thực tế nó **nở ra** gần gấp đôi, tới
+0,0866. Nguyên nhân đo được, và nó làm kết luận **mạnh hơn**:

| | thiệt hại do chia theo dòng, ở K150 | ở K300 |
|---|---|---|
| **panel 71 allele** | **−0,0036** | **+0,0006** |
| pangenome 18.125 cột | +0,0211 | **+0,0426** |

**Panel gần như miễn nhiễm với phép chia theo dòng ở cả hai mức phân cụm** (thiệt
hại bằng 0 trong sai số), còn pangenome trả giá thật và giá đó **gần gấp đôi khi
phân cụm mịn hơn**. Vì sao lại gấp đôi thì phép đo này **không xác định được**, và
em ghi rõ là chưa biết, không bịa lời giải.

### Và em đã tự tấn công chính kết luận đó, nó vẫn đứng

Phép so trên nối 71 cột panel với 18.125 cột rồi dùng **một** hệ số phạt L2 duy
nhất. Trong cách đó 71 cột tốt bị 18.125 cột còn lại làm loãng, nên con số −0,0400
có thể chỉ là một hiện tượng chuẩn hoá. Bổ sung A9 (chốt trước) cho pangenome ba
cơ hội công bằng hơn, trên `L150v`:

| cách cho pangenome cơ hội | chênh AP so với panel |
|---|---|
| Xếp tầng: hai mô hình khớp riêng, mỗi khối giữ hệ số phạt riêng | **−0,0155** |
| Nối cột nhưng `C` chọn tử tế, so với panel cũng được chọn `C` | **−0,0576** |
| Panel cộng `k` cột thô tốt nhất, `k` chọn tử tế | **−0,0037** |

**Cả ba đều trượt.** Không một thuốc nào có khoảng tin cậy loại trừ 0 theo chiều
có lợi. Nên kết luận "pangenome không thêm gì vào panel" **không phải** hiện tượng
chuẩn hoá.

Và A9 còn khép một vòng: trên lược đồ **ngẫu nhiên** `R150` thì pangenome **có**
thêm được một chút (xếp tầng +0,0046, AMP và AXO loại trừ 0), còn dưới phép chia
theo dòng thì không. Nghĩa là 18.125 cột Roary **có** mang thêm thông tin so với
panel, nhưng thông tin đó là **dòng phát sinh loài**, không phải cơ chế kháng
thuốc. Trùng khít với kết luận đầu tiên của giai đoạn 2, rằng phép chia ngẫu nhiên
cho không 0,5026 AP.

### Gộp cột Roary: đã đo, mức trần nhỏ, và cách làm được thì không ăn gì

Đêm 16/11 tài liệu này gọi việc gộp cột là việc đáng làm nhất còn lại. Bổ sung A6
đo nó. Hai con số, **phải báo cùng nhau**:

- **Mức trần +0,0053 AP**, gộp bằng chú giải allele. Cả 5 trên 5 thuốc có khoảng
  tin cậy loại trừ 0, nên phân mảnh thật sự gây thiệt hại. Nhưng 0,0053 là nhỏ so
  với 0,0183 (thiệt hại do chia theo dòng) và 0,0500 (khoảng cách panel so với
  pangenome).
- **Cách gộp không cần chú giải được đúng 0,0000.** Phân cụm PPMI không lấy lại
  được một phần nào của mức trần. Đối chứng ngẫu nhiên nằm ở −0,0016, nên mức trần
  là hiệu ứng thật, không phải hiệu ứng giảm số chiều.

Lý do thất bại, đo được chứ không suy diễn: đồng xuất hiện **không phân biệt
được** "cùng một gene bị xé" với "cùng một nguyên tố di động". Ở số cụm lớn thì
`blaCMY-2` tan vào 18 cụm, cụm lớn nhất chỉ giữ 22% số cột của nó.

Vì vậy câu "giới hạn thật là Roary xé gene" của đêm 16/11 đã bị chính phép đo này
hạ cấp: nó là một giới hạn **thật nhưng nhỏ**.

### Panel sai ở đâu, em đã mổ ra

Nếu thầy hỏi "mô hình của em sai ở đâu", đây là câu trả lời, bổ sung A10 chốt
trước. Trên phép chia theo dòng, panel có **77 ca bỏ sót** và **10 ca báo nhầm**.
Lỗi gần như toàn bộ là bỏ sót, đúng chiều nguy hiểm trong lâm sàng. Ba điều giải
thích gần hết:

1. **26 trong 87 bộ gen sai không mang một allele nào** trong cả 71 cột, tức panel
   không có gì để nhìn.
2. **Phép kiểm dược lý đạt, ngưỡng 0,90 chốt trước.** Trong 118 bộ gen nhạy
   ceftriaxone mà vẫn mang một allele `bla`, **không một bộ nào** mang
   cephalosporinase (`blaCMY-2`, `blaCTX-M-9`, `blaSHV-12`), và 117 trong 118 mang
   một penicillinase. Nên quy tắc thô sụp ở AXO và FOX **vì nó cố ý thô**, không
   vì thiếu dữ liệu; mô hình khớp tham số sửa đúng chỗ đó.
3. **Pangenome không giải thích được phần còn lại.** Một phép sàng lọc Fisher trên
   hơn 6.000 cột Roary, so nhóm kháng không có determinant với nhóm nhạy không có
   determinant, hiệu chỉnh FDR Benjamini và Hochberg: **0 hit** ở cả bốn thuốc
   chạy được. Đối chứng âm (nhóm ngẫu nhiên cùng cỡ, 20 lượt) cũng cho 0 hit, nên
   nếu có hit thì nó đã có nghĩa. ⚠️ **Nhưng cỡ nhóm chỉ 12 ca ở AMP và 14 ca ở
   CHL**, nên lực kiểm định gần như bằng không, và em đã viết điều đó vào kế hoạch
   trước khi chạy. Kết quả null này **không** chứng minh không có cơ chế bị bỏ sót.

Và một chuyện về kỷ luật: trong mục này em đã hình thành một cách đọc rồi **tự bác
bỏ nó trong cùng một lượt**. Ca bỏ sót AMP tập trung vào bộ gen mang `blaCARB-2`,
và fold giữ 66 trong 73 bộ gen mang allele đó. Em định kết luận "panel không học
được allele khi dòng mang nó bị giữ ra, nên con số đã báo thấp hơn khả năng thật".
Nhưng chia theo fold thì fold đó có **AP 0,9945**: mô hình **xếp hạng đúng**, nó
chỉ đặt xác suất dưới 0,50. Đó là chuyện **ngưỡng**. Và bỏ fold đó ra thì AP của
AMP **xuống** 0,9193 chứ không lên, nên không có cơ sở nói con số đã báo là thấp.

### Và 77 ca bỏ sót đó em đã thử chữa bằng ngưỡng, không được

Bổ sung A11, chốt trước. Vì mục trên cho thấy lỗi còn lại là lỗi **điểm làm việc**
chứ không phải lỗi xếp hạng, em thử bốn dụng cụ tiêu chuẩn trên **đúng một mô
hình**: ngưỡng bằng tỉ lệ dương của tập huấn luyện, ngưỡng dò trên tập chọn, hiệu
chuẩn Platt, hiệu chuẩn đẳng hướng.

Chỉ số chính **không phải AP**, mà là **số ca kháng thật bắt được**, vì trong lâm
sàng cái đắt là bỏ sót ca kháng.

| cách | ca kháng bắt được | ca báo nhầm | F1 giảm ở mấy thuốc | đạt? |
|---|---|---|---|---|
| Ngưỡng 0,50 (mốc) | 529 | 10 | mốc | mốc |
| Ngưỡng = tỉ lệ dương train | **571** | **147** | 3 | không |
| Ngưỡng dò trên tập chọn | 542 | 13 | 1 | không |
| Hiệu chuẩn Platt | 542 | 13 | 2 | không |
| Hiệu chuẩn đẳng hướng | 539 | 13 | 2 | không |

**Không cách nào đạt.** Hạ ngưỡng bắt thêm 42 ca kháng thật, nghe rất hấp dẫn,
nhưng nó kéo ca báo nhầm từ 10 lên **147** và làm F1 giảm ở 3 thuốc (AXO từ 0,9635
xuống 0,7684). Quy tắc chốt trước của em đòi TP tăng ở từ 3 trong 5 thuốc **và**
F1 không giảm ở thuốc nào, chính là để chặn cái bẫy đó. Nên câu em phải nói là:
**77 ca bỏ sót vẫn đứng**, và em không chọn cách tốt nhất trong bốn cách rồi gọi
nó là cải thiện.

Lý do thì cũng đo được: tập chọn chỉ khoảng 110 bộ gen với 1 đến 12 ca dương. Một
ngưỡng khớp trên vài ca dương không chuyển được sang một dòng chưa từng thấy. Đây
đúng là bài học đã gặp ba lần trước ở các bổ sung A4, A6 và A9.

### Câu khó nhất em tự hỏi: kiến trúc của em so với panel thì sao

Đây là câu em nghĩ thầy sẽ hỏi, nên em hỏi trước. Bổ sung A12, chốt trước, và em
đã **viết dự đoán vào kế hoạch trước khi chạy** rằng panel sẽ thắng.

Không khớp lại mô hình nào: dự đoán từng bộ gen của cả hai phía đã có trên đĩa,
trên đúng cùng phép phân fold. Có kiểm tra đơn vị khẳng định AP của kiến trúc
trong phép so này **trùng khít** với bảng đã báo ở mục 6.

| thuốc | kiến trúc tập gene | panel 71 allele | chênh |
|---|---|---|---|
| AMP | 0,8584 | **0,9466** | −0,0868 |
| AUG | 0,8459 | **0,9545** | −0,1101 |
| AXO | 0,9357 | **0,9700** | −0,0336 |
| CHL | 0,7925 | **0,9188** | −0,1257 |
| FOX | 0,9054 | **0,9494** | −0,0433 |

Chênh trung bình **−0,0799**, bốn trong năm thuốc có khoảng tin cậy loại trừ 0
theo chiều kiến trúc kém hơn, **không thuốc nào** kiến trúc hơn. Số ca kháng thật
bắt được: kiến trúc **454**, panel **529**, tức panel bắt thêm **75 ca**.

**Câu em phải nói, và em nói thẳng:** kiến trúc tập gene **không vượt được** một
panel 71 cột chú giải có sẵn trong bộ dữ liệu, dưới phép chia theo dòng.

**Nhưng phải đọc đúng, và đây là chỗ quan trọng.** Đây là phép so về **đầu vào**,
không phải về kiến trúc. Panel được cấp một nguồn thông tin mà kiến trúc **chưa bao
giờ được cấp**: chú giải determinant từ trình tự. Kiến trúc chỉ nhìn ma trận hiện
diện gene của Roary. Nên câu đúng là **"trên cohort này, chọn đầu vào quan trọng
hơn chọn kiến trúc"**, không phải "kiến trúc được thiết kế tồi". Và câu hỏi
**"nếu cấp panel làm đầu vào cho kiến trúc thì sao"** vẫn **chưa ai trả lời** —
đó mới là phép so đúng về kiến trúc, và em đã ghi nó vào việc nên làm tiếp.

### Và panel cũng không có tương tác nào để một mô hình phi tuyến khai thác

Nếu kiến trúc attention có thể thắng trên panel thì phải có **tương tác** giữa các
allele để nó học. Em kiểm chuyện đó, bổ sung A14 chốt trước, trên đúng 71 cột
panel và đúng cùng fold:

| cách tìm tương tác | chênh AP | ca kháng bắt được |
|---|---|---|
| Hồi quy logistic (mốc) | mốc | **529** |
| Thêm **mọi tích đôi** giữa các allele phổ biến | −0,0011 | 508 |
| Rừng ngẫu nhiên 500 cây | −0,0003 | 528 |
| Boosting | −0,0083 | 525 |

**Không cách nào thắng.** Cách thêm tích đôi còn bắt **ít ca kháng hơn ở cả 5 trên
5 thuốc**. Em đã viết dự đoán này vào kế hoạch trước khi chạy, kèm lý do cơ chế:
kháng thuốc do determinant thu nhận gần như **cộng tính trong log odds** — mang
determinant thì kháng, mang hai cái thì vẫn kháng, không có hiệu ứng cộng hưởng để
một mô hình phi tuyến bắt.

**Hai điều em phải nói kèm.** Một, siêu tham số là **mặc định của thư viện, cố ý
không dò**, nên mô hình cây có thể đang dưới sức; đó là giới hạn. Hai, đây **không
phải** phép đo về kiến trúc của em, và câu hỏi "nếu cấp panel làm đầu vào cho kiến
trúc thì sao" vẫn **chưa ai trả lời**. Nó chỉ làm **mỏng đi lý do để kỳ vọng** một
mô hình phi tuyến thắng trên panel.

### Và em đã trả lời luôn câu khó nhất còn lại: cấp panel cho kiến trúc của em

Phép so ở trên có một chỗ yếu mà em tự chỉ ra: panel được cấp chú giải determinant
mà kiến trúc không được cấp. Nên em cấp luôn. Bổ sung A15, chốt trước, chạy **đúng
lớp mô hình của em, không sửa một dòng nào**, mọi siêu tham số giữ nguyên, chỉ đổi
ma trận đầu vào.

Phải thêm **một cột mốc** `no_determinant` vì phép pooling của mô hình **không
định nghĩa được trên tập rỗng** và 919 trong 1.167 bộ gen không mang allele nào.
Cột đó khiến kiến trúc được cấp **một đặc trưng nhiều hơn** hồi quy logistic, tức
sai lệch có lợi cho kiến trúc.

| | AP trung bình 5 thuốc | ca kháng bắt được | ca báo nhầm |
|---|---|---|---|
| **Hồi quy logistic trên panel** | **0,9445** | 529 | **10** |
| `A1_shuffle` (ablation hoán vị nhúng) | 0,9417 | **557** | 26 |
| `G2_wide` (chỉ đường rộng) | 0,9375 | 531 | 12 |
| **`G3_wide_attn` (kiến trúc của em)** | 0,9269 | 546 | 31 |
| `G1_attn` | 0,9239 | 546 | 38 |
| `G0_mean` | 0,9210 | 539 | 32 |

**Hồi quy logistic đứng đầu cả sáu dòng.** Kiến trúc kém **0,0176 AP**, không thuốc
nào hơn có ý nghĩa. Em báo cả năm bậc, không chọn bậc, vì chọn bậc tốt nhất rồi báo
là winner's curse lần thứ năm.

Ba điều đọc ra, và em nói thẳng cả ba:

1. Trong 0,0176 thiếu hụt đó, khoảng **0,0069 chỉ là chuyện bộ tối ưu**: `G2_wide`
   chỉ có đường rộng nên nó gần như **chính là** hồi quy logistic, chỉ khác Adam
   với 200 epoch. Phần còn lại khoảng 0,011 là nhánh tập hợp **làm xấu đi**.
2. **Attention so với pooling đều: không có hiệu ứng rõ.** Hai thuốc có lợi, nhưng
   AMP thì ngược lại và cũng loại trừ 0.
3. **Điều đáng nói nhất:** `A1_shuffle` giữ nguyên đám mây nhúng nhưng **hoán vị
   xem allele nào sở hữu vector nào**, và nó **nhúc nhích lên trên** bản thật
   (+0,0148). Không thuốc nào loại trừ 0 nên đây là chỉ dấu về chiều, không phải
   kết quả có ý nghĩa. Nhưng câu đúng mức là: **danh tính allele không chứng minh
   được là có giá trị cho nhánh tập hợp.**

**Và một chỗ dễ đọc sai mà em tự chặn sẵn:** kiến trúc bắt **nhiều** ca kháng hơn
(546 so với 529). Nếu chỉ đọc cột đó thì tưởng nó tốt hơn. Nhưng ca báo nhầm đi từ
**10 lên 31**. Đó là **điểm làm việc lỏng hơn**, không phải phát hiện tốt hơn, và
đó đúng là cái bẫy mà quy tắc em viết ở bổ sung A11 được dựng ra để chặn.

**Vậy câu kết luận về đóng góp kiến trúc của dự án, em viết thẳng:** parity hoặc
kém, **trên cả hai đầu vào**. Giá trị của dự án không nằm ở kiến trúc; nó nằm ở
phần xác định determinant, ở phép kiểm chéo 8 serovar, và ở bộ giao thức kiểm định
mà em dựng lên để bác bỏ chính mình năm lần.

### Một lỗi đo lường em tìm ra từ một kiểm tra bị trượt

Khi viết kiểm tra chéo cho phép so trên, kiểm tra đó **trượt** vì lệch 0,0013. Em
không nới biên cho nó qua, em đi tìm nguyên nhân, và nó là một lỗi có từ giai đoạn
1: `metrics.py` có **hai** hàm tính average precision, một dùng sort **không ổn
định**, một dùng sort ổn định. Vì AP phụ thuộc thứ tự những điểm **bằng nhau**, cả
hai đều phụ thuộc **thứ tự dòng của tệp dữ liệu**. Cùng một bộ dự đoán, 200 thứ tự
dòng khác nhau cho AP từ 0,7418 tới 0,7605.

Em đo phạm vi trên **442 ô** của toàn bộ giai đoạn 2:

| | số ô | khoảng lệch lớn nhất theo thứ tự dòng |
|---|---|---|
| dưới một nửa số dòng bị trùng điểm | 309 | **0,0052** |
| từ chín phần mười số dòng bị trùng điểm | 86 | 0,1923 |

**Mọi mô hình có điểm gần liên tục an toàn tới khoảng 0,005**, nên **không kết
luận chính nào của em đổi**. Chỉ ba họ bị, đều là họ mà điểm gần như toàn bằng
nhau: mô hình chỉ biết dòng (5 giá trị điểm), quy tắc không tham số (**2** giá trị
điểm, lệch tới 0,1923), và hiệu chuẩn đẳng hướng.

Em **cố ý không sửa** hai hàm cũ, để mọi con số đã công bố còn so được với nhau,
và em thêm một hàm xử lý đúng điểm bằng nhau cho việc mới. Chi tiết ở
`results/gr1_gcn/AUDIT_AP_20261117.md`.

### Bài báo gốc đã chú giải sẵn hai trong năm cột cassette

Phụ lục bài báo gốc (`1-s2.0-S209580992500030X-mmc1.docx`), bảng S3, liệt kê 5 đặc
trưng tương quan nhất với mỗi thuốc **kèm chú giải chức năng**. Dự án này suốt
nhiều tháng ghi là năm cột cassette "cần sequence để chú giải".

| cột | chú giải trong bảng S3 của họ | allele mà dự án đo được | `P(allele \| cột)` |
|---|---|---|---|
| `FKE51_24750` | C class beta lactamase CMY-2 | `blaCMY-2` | 1,0000 |
| `EEK86_04735` | IS1380 like element ISEc9 family transposase | `blaCMY-2` | 1,0000 |
| `CKP39_24515` | A class broad spectrum beta lactamase TEM-1 | `blaTEM-1B` | 0,9697 |
| `floR` | Chloramphenicol/Flufenicol efflux MFS transporter FloR | `floR` | 1,0000 |

Bốn trên bốn khớp, qua hai con đường độc lập hoàn toàn. `EEK86_04735` là một
transposase họ **ISEc9**, đúng loại nguyên tố di động vận chuyển `blaCMY-2`, nên
cassette là gene kháng cộng bộ máy di chuyển nó. Đó là lời giải cho chuyện **không
bộ gen nào mang lẻ một cột**: 1.102 bộ gen mang 0 cột, **0 bộ gen mang đúng 1
cột**, rồi 3 mang 2, 6 mang 3, 44 mang 4, 12 mang cả 5.

Câu được nới đúng một bậc: ngoài "cột `FKE51_24750` đánh dấu đúng những bộ gen
mang `blaCMY-2`", nay nói thêm được "và pipeline chú giải của NCBI, theo bảng S3
của bài báo gốc, chú giải chính locus tag đó là beta lactamase lớp C CMY-2". Vẫn
**không** phải một phép xác nhận trình tự do dự án tự làm.

Bảng S3 còn cho một điều về bài báo gốc, đo được: nó trộn determinant thật
(`FKE51_24750`, `CKP39_24515`, `floR`), **hành khách** đi cùng nguyên tố (`merT`
và `merA` là gene kháng **thuỷ ngân** nhưng đứng hạng 3 và 4 cho AXO, với
`P(sul2 | merA) = 0,9512`), và **gene tần suất cao không có tín hiệu biên**:
`GXG79_15935`, đặc trưng hạng 1 của họ cho cả AMP và AUG, có mặt ở 946 trong
1.167 bộ gen và precision khi dùng một mình chỉ 0,047 ở AMP. Điều này không chứng
minh bài báo sai, vì thuật toán của họ cực đại hoá thông tin tương hỗ **có điều
kiện**. Nhưng nó có nghĩa bảng S3 **không đọc được như một danh sách gene kháng
thuốc**, và đúng hai thuốc mà hạng 1 của họ là determinant thật là **AXO và FOX**,
tức đúng hai thuốc mà dự án đo được là bền với dòng phát sinh loài.

### Nếu thầy hỏi về phần này

**"Vậy kết quả cũ có còn giá trị không?"** Dạ còn. Em kiểm bằng cách giữ nguyên cả một dòng phát sinh loài ra ngoài tập huấn luyện, và hồi quy logistic chỉ mất 0,018 AP. Phần rò rỉ có thật và rất lớn, nhưng mô hình không sống nhờ nó.

**"Phát hiện về AmpC có chắc không?"** Dạ phần tìm ra năm cột là hậu nghiệm, em tìm sau khi đã xem kết quả. Nhưng em đã chốt giả thuyết cơ chế kèm ngưỡng số vào văn bản trước khi nhìn nhãn cohort ngoài, rồi kiểm trên 8 serovar khác, và 10 trên 11 kiểm tra đạt. Sau đó em đối chiếu với bảng 71 allele có tên, tức cột `Resistance Determinants` của chính bảng mẫu NARMS: cả năm cột nằm 100% trong tập bộ gen mang `blaCMY-2`, và chỉ trong allele đó. Việc còn lại là BLAST, nếu muốn nói "là gene blaCMY-2" chứ không chỉ "đi cùng blaCMY-2".

**"Thế cái chuyện cắt bớt cột thì sao?"** Dạ em đã tự bác bỏ. Lúc đầu quét số cột rồi lấy giá trị tốt nhất thì thấy +0,0263 AP, nhưng giá trị đó đọc ra từ chính bảng kết quả nên không dùng được. Em làm lại, buộc chọn số cột bằng một phép chia thứ hai bên trong dữ liệu huấn luyện, thì chênh về −0,0092, tức không có cải thiện. Con số đúng là −0,0092.

**"Vậy có nên tiếp tục hướng kiến trúc không?"** Dạ em nghĩ giá trị nằm ở chỗ khác. Kiến trúc không vượt mốc tuyến tính ở cả hai giao thức đánh giá. Còn việc xác định determinant và mở rộng độ phủ đầu vào thì cho kết quả rất rõ.

---

## 11. Câu hỏi có thể gặp, và câu trả lời đã soạn

**Mô hình phức tạp vậy mà chỉ ngang hồi quy logistic, làm để làm gì?**
Dạ về điểm số thì đúng là chỉ ngang. Giá trị của đợt này ở ba chỗ khác. Thứ nhất, nó cho một phép đo giải thích được **vì sao** nhánh đồ thị hỏng, chứ không phải đoán. Thứ hai, mô hình mới nhận đúng nhiều ca kháng hơn trên validation, 54 so với 51 của hồi quy logistic, dù chênh lệch đó chưa có ý nghĩa thống kê. Thứ ba, nó chỉ khoảng 10.000 tham số, và nó mở ra chỗ để thử chuyển sang serovar khác, là chỗ mô hình tuyến tính trên 18.125 cột sẽ gặp khó vì từ vựng gene đổi. Nhưng ở thời điểm này em không dám nói nó tốt hơn.

**Dữ liệu gần như một dòng thì kết quả còn ý nghĩa gì?**
Dạ đây là giới hạn nặng nhất và em không chống chế được bằng dữ liệu hiện có. Nó ảnh hưởng y hệt tới bài báo gốc. Cách kiểm đúng là chia theo dòng phát sinh loài, huấn luyện trên các dòng này và kiểm trên dòng chưa từng thấy. Em đã có kết quả phân cụm dòng trong kho và đã viết kế hoạch, nhưng chưa chạy vì muốn chốt kế hoạch trước rồi mới chạy một lần.

**Vì sao không dùng luôn cả 18.125 cột cho mô hình mới?**
Dạ 7.504 cột trong đó chỉ xuất hiện ở đúng một bộ gen. Giữ lại thì mô hình học thuộc mẫu đó chứ không học quy luật. Em lọc theo tần suất 1% đến 99%, và tần suất được tính chỉ trên tập train nên không rò rỉ. Đường tuyến tính rộng trong mô hình vẫn chạy trên toàn bộ từ vựng 4.073 cột đó.

**Làm sao chắc là không rò rỉ dữ liệu?**
Dạ em có hai kiểm tra đơn vị riêng. Một là đảo toàn bộ nhãn và giá trị của validation với test rồi kiểm tra từ vựng không đổi. Hai là kiểm tra vectơ gene chỉ là hàm của dữ liệu train. Ngoài ra em dựng lại toàn bộ phép tính bằng NumPy để đối chiếu với PyTorch, 25 trên 25 lượt khớp, sai khác mọi chỉ số bằng 0.

**Vì sao tin con số, chạy mấy lần?**
Dạ mỗi cấu hình chạy một hạt giống, đây là giới hạn. Nhánh trước có chạy hai hạt giống và chênh nhau 0,0013, nên phương sai do hạt giống nhỏ so với chênh lệch đang bàn. Dù vậy kết luận chính của em là parity, tức không có cải thiện có ý nghĩa, nên nó không phụ thuộc việc chọn hạt giống.

**So với bài báo gốc thì hơn hay kém?**
Dạ em không so được, và xin nói rõ vì sao. Bài báo gốc không công bố accuracy; phần kết quả ghi là vì nhãn lệch lớp nên họ đánh giá bằng F1. Con số 95 phần trăm mà thầy có thể đã đọc ở đâu đó là của báo chí viết lại, không có trong bài. Nên đặt accuracy của em cạnh con số đó là so hai thứ khác nhau, em đã bỏ phép so đó khỏi slide. Còn so F1 với F1 thì vẫn không công bằng, vì họ đo bằng kiểm định chéo lặp nhiều lần trên 50 đặc trưng chọn lọc, lại có sinh thêm mẫu lớp thiểu số, còn em đo một lần trên tập test giữ riêng và không sinh thêm mẫu.

**Có điểm nào trong bài báo gốc đáng chú ý không?**
Dạ có. Trong phụ lục của chính họ có bảng so sánh các mô hình, và trên ampicillin thì hồi quy logistic cùng MLP của chính họ đều đạt điểm cao hơn mô hình ngôn ngữ lớn mà bài báo đề xuất. Nghĩa là chuyện mô hình phức tạp chỉ ngang mô hình tuyến tính đã có sẵn trong bài gốc. Em nói chỗ này không phải để chê bài báo, mà vì nó cho thấy kết quả parity của em không phải do làm hỏng, mà là đặc điểm của bài toán trên bộ dữ liệu này.

**Chiều dài protein lấy ở đâu ra, nó có ý nghĩa gì?**
Dạ lấy từ file thông tin protein của STRING, taxon 99287, tức bộ protein tham chiếu của chủng Typhimurium LT2, cột protein_size. Điểm quan trọng là nó **không thay đổi giữa các mẫu**: marA dài 144 axit amin ở cả 1.167 bộ gen. Nên trong ba đặc trưng node của mô hình đồ thị cũ, không đặc trưng nào thật sự đo mẫu đang xét; thứ duy nhất biến thiên là protein nào có mặt.

**Attention học được gì, có diễn giải được không?**
Dạ em có đo độ tập trung của attention. Hai mươi gene trọng số cao nhất chỉ chiếm khoảng 1,1 đến 2,1 lần so với mức chia đều. Tức attention có tập trung nhưng tập trung nhẹ. Em chưa dám diễn giải thành sinh học; muốn diễn giải thì cần đối chiếu với danh sách gene kháng thuốc đã biết, đó là việc em chưa làm.

**Tại sao bỏ hẳn hướng đồ thị?**
Dạ không phải bỏ theo cảm tính mà vì ba phép kiểm chứng độc lập đều cho kết quả âm: bỏ toàn bộ cạnh chỉ làm AP giảm 0,013; kiểm định chéo lồng nhau cho ΔAP âm 0,0020 và 0 trên 5 thuốc có ý nghĩa; 50 lần hoán vị cạnh bảo toàn bậc thì không lần nào kém hơn graph thật, p thực nghiệm bằng 1,0. Ngoài ra em tách được khoảng thiếu thành phần do kiến trúc 0,0567 và phần do độ phủ 0,1850, tức độ phủ nặng gấp ba lần.

**Vì sao accuracy cao thế mà vẫn nói chưa tốt?**
Dạ vì mức sàn đã cao sẵn. Một mô hình luôn trả lời "nhạy" đã đạt accuracy trung bình 0,8966, riêng AXO và FOX là 0,9402. Nên accuracy 0,9709 của em nghe cao nhưng phần thật sự kiếm được không lớn như con số gợi ý. Đó là lý do em báo cáo F1, recall và tỉ lệ bỏ sót ca kháng làm thang chính, và tính thêm balanced accuracy 0,9114 để chứng minh không ăn may nhờ đoán nhạy.

---

## 12. Những phát biểu KHÔNG được nói

- ❌ "Mô hình mới vượt bài báo gốc." → Không so sánh được, xem mục 3.
- ❌ "Accuracy của em 0,9709, cao hơn 0,95 của bài báo." → Bài báo không công bố accuracy; 0,95 là của báo chí.
- ❌ "Mô hình mới tốt hơn hồi quy logistic." → McNemar không có ý nghĩa ở cả 5 thuốc; CHL còn ngược chiều.
- ❌ "Embedding gene PPMI giúp mô hình học tốt hơn." → Đối chứng xáo ngẫu nhiên cho kết quả tương đương, đây là null.
- ❌ "Đồ thị protein giúp mô hình hiểu quan hệ sinh học." → Ba phép kiểm chứng độc lập đều bác.
- ❌ "Kết quả này chứng minh mô hình dùng được trên lâm sàng." → Chưa thử nghiệm tiền cứu, chưa kiểm trên quy trình xét nghiệm thật.
- ❌ "Năm cột determinant chính là gene blaCMY-2." → Chưa BLAST. Câu được phép nói: chúng **đánh dấu đúng những bộ gen mang** blaCMY-2, 100%, và chỉ allele đó.
- ❌ "Cắt bớt cột gene làm mô hình tốt hơn, +0,0263 AP." → **Đã bị bác bỏ.** Khi chọn số cột mà không được nhìn tập kiểm thử thì chênh là −0,0092.
- ❌ "Kiến trúc mới bền với dòng hơn mô hình tuyến tính." → Ngược lại, hồi quy logistic chênh 0,0183 còn kiến trúc chênh 0,0292.
- ❌ "Gộp cột Roary lại thì mô hình tốt lên nhiều." → Mức trần chỉ **+0,0053 AP**, và cách gộp không cần chú giải được **0,0000**. Phải báo hai con số cùng nhau.
- ❌ "Giới hạn thật của dự án là Roary xé gene." → Câu này của đêm 16/11 **đã bị hạ cấp** bởi chính phép đo A6. Nó là giới hạn thật nhưng nhỏ.
- ❌ "Panel 71 allele chứng minh mô hình đơn giản thắng mô hình phức tạp." → **Sai**. Panel là một **đầu vào khác và tốt hơn**, không suy ra được từ ma trận Roary. Đây là kết luận về biểu diễn dữ liệu.
- ❌ "Kết luận pangenome không thêm gì chỉ là do chuẩn hoá L2." → Đã kiểm, bổ sung A9: xếp tầng, chọn `C` tử tế, và chỉ thêm top-`k` cột, **cả ba đều trượt** trên phép chia theo dòng.
- ❌ "Panel là dữ liệu thêm mà dự án tự tạo." → **Sai.** Nó là cột `Resistance Determinants` của chính bảng mẫu NARMS đi kèm bộ dữ liệu, tệp mà phụ lục S1 của bài báo gốc trỏ tới.
- ❌ "Cột determinant chỉ là nhãn kháng thuốc viết lại." → Đã kiểm: bất đồng kiểu gen so với kiểu hình ở cả hai chiều, AXO có **118** bộ gen mang beta lactamase mà vẫn nhạy cefoxitin.
- ❌ "Phép sàng lọc chứng minh không có cơ chế kháng thuốc nào bị bỏ sót." → **Không.** Cỡ nhóm chỉ 12 và 14 ca, lực kiểm định gần như bằng không, và phép sàng lọc chỉ xét một cột một lần nên cơ chế cần hai gene sẽ lọt.
- ❌ "Panel không học được allele khi dòng mang nó bị giữ ra." → **Em đã tự bác bỏ câu này.** Fold đó có AP 0,9945, mô hình xếp hạng đúng, chỉ là xác suất dưới 0,50. Đó là chuyện ngưỡng.
- ❌ So AP của hai fold với nhau, hoặc gộp bỏ một fold rồi báo số. → AP bị tỉ lệ dương của fold chi phối; bỏ fold 3 ra thì AP của AMP **xuống** 0,9193.
- ❌ "Hạ ngưỡng xuống tỉ lệ dương của train giúp bắt thêm ca kháng." → Bắt thêm 42 ca **nhưng** ca báo nhầm từ 10 lên **147** và F1 giảm ở 3 thuốc. Không được báo con số TP mà không báo kèm số báo nhầm.
- ❌ "Kiến trúc của em kém panel nên kiến trúc được thiết kế tồi." → **Đọc sai.** Đó là phép so về **đầu vào**: panel được cấp chú giải determinant mà kiến trúc không được cấp. Câu đúng: chọn đầu vào quan trọng hơn chọn kiến trúc trên cohort này.
- ❌ "Kiến trúc bắt nhiều ca kháng hơn nên nó tốt hơn." → Nó bắt 546 so với 529 **nhưng** ca báo nhầm đi từ 10 lên 31. Điểm làm việc lỏng hơn, không phải phát hiện tốt hơn.
- ❌ "Phá nhúng đi thì mô hình tốt hơn." → Không thuốc nào loại trừ 0. Câu đúng mức: **danh tính allele không chứng minh được là có giá trị** cho nhánh tập hợp.
- ❌ "A14 chứng minh kiến trúc vô dụng trên panel." → Quy tắc 55 cấm đọc như vậy. A14 không chạy kiến trúc nào.
- ❌ Báo AP cho một mô hình chỉ trả 0 hoặc 1. → AP của nó lệch tới **0,1923** chỉ vì thứ tự dòng. Báo precision, recall, F1.
- ❌ "Pangenome vô dụng." → Câu đúng mức: trên **cohort này**, dưới leave lineage out, pangenome không thêm được gì đo được so với panel. Pangenome vẫn là nơi duy nhất một cơ chế **chưa có tên** có thể xuất hiện.
- ❌ "Dự án đã BLAST và xác nhận cột đó là gene blaCMY-2." → Chưa. Chú giải CMY-2 là **của bài báo gốc trong bảng S3**, trích dẫn được, nhưng không phải phép xác nhận do dự án tự làm.
- ❌ Bất kỳ con số nào không có trong tài liệu này.

---

## 13. Đường dẫn tệp trong kho

| Nội dung | Đường dẫn |
|---|---|
| Deck báo cáo (11 trang) | `slides/49_dataset_and_new_architecture.pptx` |
| Kịch bản thuyết trình | `KICH_BAN_THUYET_TRINH_slide_49.md` và `.docx` |
| Kết quả kiến trúc tập gene | `results/gr1_gcn/geneset_20261115/SUMMARY_VI.md` |
| Kế hoạch chốt trước | `results/gr1_gcn/geneset_20261115/PLAN.md` |
| Sửa readout | `results/gr1_gcn/readout_20261114/SUMMARY_VI.md` |
| Đồ thị protein là null | `results/gr1_gcn/graphfilter_20261115/SUMMARY_VI.md` |
| Mã nguồn kiến trúc mới | `code/gr1_geneset/` |
| Dữ liệu và nhãn | `data/gr1_gcn/` |
| Phụ lục bài báo gốc | `1-s2.0-S209580992500030X-mmc1.docx` |

**Lưu ý:** mục 6 của `results/gr1_gcn/geneset_20261115/SUMMARY_VI.md` và file `BAO_CAO_DATASET_va_BAI_BAO_GOC.md` vẫn còn con số "~0,95 accuracy của bài báo" chưa sửa. Tài liệu này là bản đúng, ưu tiên theo tài liệu này.
