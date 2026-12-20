# Tiền đăng ký đợt HC: dự đoán MIC khi phần lớn số đo bị kiểm duyệt

Giờ máy khi viết tệp này: **01:45 ngày 14/12/2026** (giờ thật, đã chạy `date`). Dữ liệu đã mở trước khi
viết: toàn bộ phần **điều tra số đơn vị** ở mục 1, gồm cả bảng sàn hằng số. Phần **chưa mở**: mọi con số
của năm nhánh mô hình, mọi phép chia theo serovar, mọi so sánh với mô hình của BV BRC.

## 0. Vì sao đợt này, và vì sao KHÔNG phải đợt em định làm lúc đầu

Em định làm "mô hình hoá kiểm duyệt là đóng góp mới". **Tra y văn trước khi chốt thì thấy đã có người
làm**: một bộ dữ liệu Klebsiella pneumoniae 77.382 số đo MIC, 41 kháng sinh, 5.584 bộ gen, 76,6 phần
trăm bị kiểm duyệt, so đúng bốn cách xử lý (thay bằng cận, bỏ dòng bị kiểm duyệt, nhị phân hoá, và khớp
hàm hợp lý có kiểm duyệt), chấm bằng log hợp lý Gauss có kiểm duyệt trên tập giữ lại. Nên **phép khớp có
kiểm duyệt là mốc, không phải đóng góp của đợt này**, và mọi câu viết ra phải nói thế.

Em cũng đã đặt một giả thuyết và **nó sai ngay khi đo**: em đoán tỉ lệ kiểm duyệt càng cao thì sàn hằng
số của essential agreement càng cao. Tương quan thật trên 14 thuốc là **âm 0,412**. Ghi lại ở đây vì nó
là một dự đoán đã hỏng trước khi chốt, không tính vào sổ.

Phần còn lại chưa ai làm trên dữ liệu này: chấm **có tính dòng**, và đặt cạnh **một mô hình đã triển
khai thật**.

## 1. Số đơn vị, đếm trước khi đặt dự đoán

Nguồn: `results/gr1_evidence_20261129/external_amr_raw.csv`, chỉ dòng `evidence = Laboratory Method`,
đơn vị mg/L, một dòng mỗi cặp bộ gen với thuốc.

| thuốc | bộ gen | giá trị khác nhau | kiểm duyệt | EA của sàn hằng số |
|---|---:|---:|---:|---:|
| trimethoprim/sulfamethoxazole | 1.655 | 6 | 0,958 | 0,941 |
| tetracycline | 1.717 | 5 | 0,946 | **0,539** |
| ceftriaxone | 1.716 | 9 | 0,902 | 0,903 |
| ampicillin | 1.717 | 6 | 0,873 | **0,715** |
| ciprofloxacin | 1.717 | 9 | 0,803 | 0,979 |
| amoxicillin/clavulanic acid | 1.656 | 6 | 0,742 | 0,723 |
| streptomycin | 1.009 | 6 | 0,442 | 0,691 |
| gentamicin | 1.718 | 7 | 0,375 | 0,816 |
| sulfisoxazole | 1.604 | 5 | 0,300 | 0,698 |
| ceftiofur | 1.716 | 6 | 0,090 | 0,905 |
| cefoxitin | 1.717 | 6 | 0,056 | 0,872 |
| chloramphenicol | 1.717 | 5 | 0,047 | 0,952 |
| nalidixic acid | 1.718 | 7 | 0,012 | 0,981 |
| azithromycin | 965 | 5 | 0,003 | 0,990 |

Serovar để chia theo dòng, trên thuốc có nhiều đất nhất (tetracycline): Saintpaul 350, Heidelberg 349,
Enteritidis 254, Kentucky 250, Anatum 178, Infantis 128, Montevideo 126, Newport 82.

Đặc trưng: ma trận 30 họ gene AMRFinderPlus, phủ 1.677 trên 1.717 bộ gen có MIC tetracycline.

Dự đoán của mô hình **đã triển khai** của BV BRC (`evidence = Computational Method`,
`computational_method = MIC XGBoost Model`) có mặt ở **1.700 tới 1.707** bộ gen trùng với nhóm có MIC đo
thật, ở cả 14 thuốc.

**Quy tắc rỗng, chốt ở đây.** Một thuốc chỉ được chấm nếu có từ **300** bộ gen và từ **4** giá trị MIC
khác nhau; dưới mức đó thì chỉ trình bày mô tả. Theo bảng trên, cả 14 thuốc đều đạt. Một phép chia bỏ
một serovar chỉ được tính nếu tập huấn luyện còn từ **200** bộ gen và tập giữ lại có từ **20**.

## 2. Năm nhánh

| mã | nhánh | ghi chú |
|---|---|---|
| B0 | hằng số, ước lượng bằng hợp lý có kiểm duyệt trên tập huấn luyện | sàn |
| B1 | bảng tra theo hồ sơ 30 họ gene: trung vị MIC của bộ gen cùng hồ sơ trong tập huấn luyện | **thực hành chuẩn, chạy trước** |
| B2 | hồi quy điểm ngây thơ: coi `nhỏ hơn hoặc bằng 1` là số 1, rồi bình phương sai số | **cách của y văn hiện nay** |
| B3 | mô hình XGBoost đã triển khai của BV BRC | dự đoán có sẵn, **gần như chắc chắn trong mẫu** |
| M1 | hồi quy Gauss có kiểm duyệt khoảng, cùng đặc trưng với B2 | phép khớp đúng, **đã có trong y văn** |

Đặc trưng của B2 và M1: 30 họ gene, nhị phân. Chia: **bỏ một serovar**. Siêu tham số chọn **bên trong**
tập huấn luyện, không bao giờ nhìn tập giữ lại.

**B3 phải đọc kèm một câu bắt buộc:** các bộ gen NARMS này công khai và gần như chắc chắn nằm trong tập
huấn luyện của mô hình ấy, nên con số của B3 là **chặn trên trong mẫu**, không so trực tiếp được với các
nhánh chấm ngoài mẫu. Nếu một nhánh ngoài mẫu **bằng hoặc hơn** B3 thì câu ấy mới có nghĩa.

## 3. Thước đo

1. **Essential agreement**, trong vòng một bậc pha loãng, tính theo đúng cách y văn tính, tức mù với
   kiểm duyệt.
2. **Trúng khoảng**: giá trị dự đoán có nằm trong khoảng thật `[lo, hi]` suy từ dấu kiểm duyệt không.
3. **Log hợp lý có kiểm duyệt khoảng** trên tập giữ lại, tức thước đo đúng về mặt xác suất.
4. **VME và ME** theo ngưỡng CLSI đã dùng trong dự án.

## 4. Dự đoán

| mã | dự đoán | tin |
|---|---|---|
| HC1 | M1 hơn B2 ở log hợp lý có kiểm duyệt, trên **từ 10 trên 14** thuốc | 85 |
| HC2 | Trên essential agreement, M1 **không** hơn B2 quá **0,02** tính trung bình 14 thuốc | 70 |
| HC3 | B1 bảng tra hơn cả B2 lẫn M1 trên essential agreement, ở **từ 10 trên 14** thuốc | 75 |
| HC4 | B3 mô hình đã triển khai hơn sàn B0 trên essential agreement ở **từ 12 trên 14** thuốc | 70 |
| HC5 | Ở hai thuốc sàn thấp nhất (tetracycline, ampicillin), ít nhất một nhánh mô hình hơn B1 trên EA | 40 |
| HC6 | Khi bỏ một serovar, **mọi** nhánh có đặc trưng mất EA nhiều hơn sàn B0 mất | 65 |
| HC7 | Có ít nhất một thuốc mà B3 **thua** sàn hằng số B0 trên essential agreement | 55 |

## 5. Quy tắc đọc, chốt trước

- HC1 đạt **không phải phát hiện**: y văn đã có. Nó chỉ xác nhận phép cài của em đúng. Nếu HC1 **trượt**
  thì phải nghi phép cài trước khi nghi y văn.
- **HC2 là câu đáng giá nhất của đợt.** Nếu HC2 đạt, tức khớp đúng về mặt xác suất mà thước đo lâm sàng
  không nhúc nhích, thì câu phải viết là: trên các panel này, essential agreement **không phân biệt được**
  một mô hình khớp đúng với một mô hình khớp sai, nên nó không đủ để chứng nhận một mô hình MIC.
- Nếu HC3 đạt thì **không** được viết rằng mô hình học thua vì kiến trúc; phải viết rằng thông tin nằm
  trong danh mục gene, đúng như các đêm trước của dự án đã kết luận nhiều lần.
- Mọi câu về B3 phải kèm câu "trong mẫu" ở mục 2.
- Dù kết quả thế nào cũng phải báo bảng sàn hằng số ở mục 1, vì nó là chỗ người đọc cần để biết một con
  số EA đã công bố có nghĩa gì.
- Không được viết rằng phép khớp có kiểm duyệt là đóng góp của đợt này.

## 6. Phải báo dù kết quả thế nào

Số bộ gen mỗi thuốc và mỗi phép chia; sàn hằng số của từng thuốc; cả bốn thước đo cho cả năm nhánh; biên
độ qua tám lần bỏ serovar; và danh sách thuốc mà quy tắc rỗng loại ra (hiện là không có).
