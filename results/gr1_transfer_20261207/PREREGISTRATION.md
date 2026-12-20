# Chốt trước đợt E tới H, đêm 07/12/2026

Viết trước khi chạy bất kỳ phép đo nào dưới đây. Chỉ dùng dữ liệu đã có trong máy.
Mã sẽ ở `code/gr1_transfer/`. Tiếp nối `results/gr1_residual_20261206/`.

## Đã biết trước khi viết (không tính là dự đoán)

1. Bảng nhãn đo mở rộng của 06/12 (`gr1_residual_20261206/external_labels_lab_plus_mic_clsi.csv`):
   AMP 2.275 bộ gen, AXO 1.954, CHL 2.253, FIS 1.761, FOX 1.933, TET 2.264, AUG 430 (không mở rộng),
   và Saintpaul lần đầu có nhãn (350 bộ gen).
2. Luật tra catalog trên nhãn đó (06/12, mục D2): bỏ sót gộp 0,021 tới 0,045 tuỳ thuốc, báo nhầm dưới
   0,017. Theo serovar, bỏ sót lớn nhất là Enteritidis AXO 0,667 (3 ca) và CHL Anatum 0,5 (4 ca).
3. Đường cong D4 ngày 06/12 đã chạy leave-one-serovar-out trên chính nhãn này với 34 ô đủ lực, và cho
   mô hình học trừ luật +0,0255 AP (mốc luật chưa phá hoà), bỏ sót 0,060 so với 0,030 của luật.
4. Kết luận 8f ngày 21/11 (chú giải thống nhất, nhãn sạch cũ, 45 ô): không thuốc nào mô hình học bỏ
   sót ít hơn luật; luật 0,0320, LR đủ họ 0,0634, AP luật 0,9561 so với LR 0,9668.
5. Kết luận 8q ngày 21/11: so AP với luật trần là thiệt 0,005 tới 0,011; phải dùng luật phá hoà ngẫu nhiên.
6. Phần A ngày 06/12: 20 bộ gen nội bộ có ô kháng mà trống gene, 18 trong số đó phân lập 2015 hoặc 2016.
7. **Kiểm thêm, chạy trước khi viết tệp này:** mốc "giải trình tự muộn" của 06/12 dựng từ số BioSample.
   Số PDT cho **đúng cùng một phân loại** (tương quan hạng 1,000), nên hai dãy đó không độc lập. Số GCA
   thì độc lập một phần (tương quan hạng 0,716) và cũng gọi toàn bộ 2015 và 2016 là muộn, nhưng gọi
   thêm cả 118 bộ gen năm 2017 và 18 bộ gen năm 2018 là muộn. 416 bộ gen muộn theo BioSample đều nằm
   trong 590 bộ gen muộn theo GCA. Năm 2017 có **0** bộ gen kháng trống. Vậy phát biểu đúng mức là
   *bất đồng dồn vào đợt 2015 và 2016*, không phải *dồn vào mọi bộ gen giải trình tự muộn*. Ghi vào
   đính chính của 06/12.

CHƯA xem: bất kỳ kết quả nào của E, F, G, H dưới đây.

## Đợt E: chuyển serovar trên nhãn đo mở rộng

Giao thức giữ nguyên của `code/gr1_scaling/`: giữ lại một serovar, hồi quy logistic C bằng 1, ô đủ
lực là từ 10 ca kháng và 10 ca nhạy. Đặc trưng: ma trận họ thống nhất (`unified_family_amr.csv`,
2.518 bộ gen, chú giải NCBI AMRFinderPlus). Nhãn: bảng đo mở rộng CLSI. Bốn nhánh so sánh:
`luat` (FAM_DRUG), `luat_nn` (luật phá hoà ngẫu nhiên, trung bình 20 lần), `LR` (đủ họ),
`LR_nhan_cu` (cùng mô hình nhưng nhãn 29/11, chỉ trên các ô cũ, để tách phần do đổi nhãn).

- **E1.** Saintpaul đủ lực ở ít nhất 4 thuốc. (Gần như chắc; ghi để đối chiếu số ô.)
- **E2.** Lặp lại 8f: không thuốc nào mô hình học bỏ sót ít hơn luật quá 0,01. **Dự đoán: đạt.**
- **E3.** AP của LR trừ `luat_nn`, gộp mọi ô: khoảng tin cậy bootstrap **chứa 0**. Dự đoán: chứa 0.
  Nếu không chứa 0 và dương thì đây là lần đầu mô hình học hơn luật về xếp hạng trên nhãn đo sạch.
- **E4.** Saintpaul không phải ngoại lệ: tỉ lệ bỏ sót của luật ở Saintpaul nằm trong khoảng của bảy
  serovar kia. Độ tin thấp (Saintpaul chưa từng được đo).
- **E5.** Thêm Saintpaul vào tập huấn luyện làm đổi AP của bảy serovar kia **dưới 0,01**. Đây là phép
  đo giá trị của một serovar mới, làm được lần đầu vì trước đây Saintpaul không có nhãn.

## Đợt F: đợt 2015 và 2016 có làm lệch các con số nội bộ đã công bố không

Dùng lại **dự đoán test đã lưu**, không huấn luyện lại gì: GCN gốc, GCN sửa readout, tập gene G3,
LR 18.125 cột (đúng các tệp mà `newgap3_20261206.py` đã dùng), cộng luật allele.

- **F1.** Tách tập test 234 bộ gen theo năm phân lập, tính F1 và tỉ lệ bỏ sót cho từng thời kỳ.
  **Dự đoán:** mọi mô hình bỏ sót nhiều hơn ở 2015 và 2016, chênh trung bình ít nhất 0,05.
- **F2.** Bỏ hẳn các bộ gen có ô kháng trống khỏi tập test rồi tính lại. **Dự đoán:** F1 trung bình của
  tập gene G3 đổi dưới 0,01 (vì chỉ vài bộ gen rơi vào test).
- **F3.** Luật allele cũng phải tốt lên khi bỏ chúng, và tốt lên **nhiều hơn** mô hình, vì các ca đó
  là ca không có gene. Dự đoán: chênh của luật lớn hơn chênh của G3.
- **F4.** Mô hình học có nhận ra đợt đó không: hồi quy logistic trên 18.125 cột accessory dự đoán
  "phân lập 2015 hoặc 2016", CV 5 phần. **Dự đoán: AUC ít nhất 0,80** (thành phần dòng đổi theo năm).
  Nếu đúng thì mọi phép chia ngẫu nhiên theo bộ gen đều rò rỉ thông tin thời kỳ.

## Đợt G: streptomycin nội bộ, chỉ các năm có đo

Chạy lại trên 872 bộ gen của 2015 tới 2019, đúng giao thức của deck 53: luật tra gene, dự đoán chính
thức của NARMS (cột `Predictive Resistance Pattern`), và hồi quy logistic trên 71 allele chia theo dòng.
- **G1.** Hồi quy logistic trên 2015 tới 2019 bỏ sót ít hơn con số 61 đã báo. Dự đoán: đúng.
- **G2.** Luật vẫn bỏ sót nhiều hơn báo nhầm ở mọi cách chia. Dự đoán: đúng.
- **G3.** Dự đoán chính thức của NARMS, trên 2015 tới 2019: báo nhầm dưới 0,02. Chưa xem.

## Đợt H: hai lỗ hổng catalog tìm thấy ngày 06/12

- **H1.** Thêm `aac(6')-II` vào họ nhân quả của gentamicin: đo lại ô FP và FN của lớp Gen nội bộ.
  Dự đoán: sửa đúng 1 ô FP, không tạo ô FN mới.
- **H2.** Bỏ `blaHERA` khỏi họ nhân quả của AXO (nó kháng AMP 17 trên 17 nhưng AXO 0 trên 17): đo lại
  báo nhầm của AXO trên cohort ngoài, nhãn đo mở rộng. Dự đoán: báo nhầm AXO giảm ít nhất một nửa,
  bỏ sót không đổi.
- Cả hai chỉ đo trong thư mục này; **không sửa** `canon.py`.

## Không được nói
- Nhãn suy từ MIC không phải kiểu hình do phòng thí nghiệm ghi. Mọi bảng phải tách hai nguồn.
- AUG và CIP không có nhãn mở rộng; không được gộp chúng vào trung bình của E.
- F dùng lại dự đoán đã lưu, nên nó nói về **các mô hình đã công bố**, không nói mô hình huấn luyện
  lại sẽ ra sao.
- Không được nói kết quả G bác bỏ deck 53; nó sửa mẫu số.
