# Chốt trước: phần dư mà luật tra gene không giải thích được

Viết đêm 06/12/2026, trước khi chạy bất kỳ phép đo nào dưới đây. Chỉ dùng dữ liệu đã có
trong máy (1.167 bộ gen Typhimurium nội bộ). Không tải gì, không huấn luyện mạng nào.

Hai câu hỏi, đều do các bản tóm tắt cũ để ngỏ:

- **Phần A.** Các bộ gen kháng mà trống gene là gì. `gr1_reannot_20261120/SUMMARY_VI.md` mục 8i
  và `SUMMARY_20261129_VI.md` mục 2 đã loại "chú giải sót" và "lắp ráp thiếu", rồi dừng ở câu
  *không tách được mất plasmid trước khi giải trình tự khỏi lệch mẫu, khỏi sai số AST*.
  Phần A thử tách ba khả năng đó bằng các dấu vết mà mỗi khả năng để lại khác nhau.
- **Phần B.** Dưới breakpoint còn gì để học không. Bảng tra MIC theo allele đúng bậc
  khoảng 0,81 (deck 54, và Exp A ngày 28/09 với RF trên allele: 0,810). Phần sai còn lại là
  nhiễu phép đo theo đợt, hay là tín hiệu di truyền mà một mô hình trên bộ gen có thể học.

## Đã biết trước khi viết (không được tính là dự đoán)

1. Luật tra gene trên cả cohort, gộp I vào R: bỏ sót AMP 12, AUG 5, AXO 2, CHL 14 (11 là I),
   FOX 5 (3 là I), TET 14 (4 là I), FIS 8; báo nhầm AMP 0, AUG 5, AXO 0, CHL 0, FOX 0, TET 1,
   FIS 3. Tức là em **đã biết** báo nhầm rất ít so với bỏ sót.
2. Danh sách 36 bộ gen "kháng mà trống determinant" của nhánh read thô, kèm kiểu hình và năm:
   14 ca chỉ kháng STR, 4 ca chỉ Nal, 3 ca chỉ A, 1 ca Col, còn lại nhiều thuốc (AT, AST, SSu,
   SSuT, ASu, AS, ASGen, ASSuT, ACSSuT, SSuTGen, ACSSuTAuCxFox). 27 trong 36 thuộc 2015 và 2016.
3. Nhóm kháng AMP mà trống gene có bản lắp ráp ngắn như bộ gen nhạy (mục 8i ngày 21/11).
4. Tỉ lệ kháng theo sáu cụm K150 lớn (`DIAGNOSTICS_VI.md`): cụm 90 và 98 gần như toàn nhạy,
   cụm 75 và 105 kháng 0,84 tới 0,92 với AMP.
5. Đã xem (chỉ phía thiết kế, không kèm kết cục): số đăng ký BioSample theo năm phân lập. Chủng
   2015 và phần lớn chủng 2016 được đăng ký cùng đợt với chủng 2017 tới 2019, tức giải trình tự
   hồi cứu sau 2 tới 3 năm; chủng từ 2017 đăng ký ngay trong năm.
6. Phân bố biên của MIC trong nhóm nhạy: CHL 4 và 8 (437 và 595), FOX 1, 2, 4, 8, FIS 16 và 32,
   AMP 1 và 2. Chưa xem chúng theo năm, theo dòng, hay theo cặp thuốc.
7. Dấu vết một read của gene kháng có ở cả ca lẫn đối chứng âm của nhánh read thô (2 trên 12 đối
   chứng âm), nên em **không** dùng dấu vết read làm bằng chứng. Ghi lại để khỏi ai làm lại.

CHƯA xem: bộ gen bất đồng thuộc cụm nào; có bao nhiêu bộ gen mang đủ gene mà nhạy nhiều thuốc;
cột backbone của nguyên tố; hàng xóm gần nhất của bộ gen bất đồng; tỉ lệ bất đồng theo độ trễ
giải trình tự trong cùng một năm; MIC nhóm nhạy theo năm, theo dòng, tương quan giữa các thuốc.

## Định nghĩa dùng chung

Kiểu hình kháng (R) của bảy thuốc có MIC lấy từ cột `Concl` bằng `R` (đã kiểm: trùng khít với
token của `Resistance Pattern`; mức I **không** tính là kháng ở Phần A). STR, Gen, Cot lấy từ
token `S`, `Gen`, `Cot` của `Resistance Pattern`. Gene lấy từ `Resistance Determinants`.

| lớp | kiểu hình | gene (biểu thức trên từng token) |
|---|---|---|
| BL | AMP R, hoặc AXO R | AMP: `^bla`; AXO: `^blaCMY\|^blaCTX\|^blaSHV\|^blaFOX` |
| C | CHL R | `^floR\|^cmlA\|^catA` |
| Su | FIS R | `^sul` |
| T | TET R | `^tet\(` |
| Gen | token Gen | `^aac\(3\)\|^ant\(2''\)` |
| Cot | token Cot | `^dfrA` |
| STR (báo riêng) | token S | `^aadA\|^ant\(3''\)\|^aph\(3''\)-I\|^aph\(6\)-I\|^strA$\|^strB$` |

- Ô **kháng trống** (FN): kháng mà không có gene của lớp. Ô **mang nhạy** (FP): có gene của lớp mà
  không kháng. Lớp BL tính là FN nếu AMP hoặc AXO là FN, là FP nếu AMP hoặc AXO là FP.
- Bộ gen **FN2+**: có từ hai lớp FN trở lên trong sáu lớp (không tính STR). **FP2+** tương tự.
  **FN1**: đúng một lớp FN. Bộ gen **khớp**: không có ô FN hay FP nào trong sáu lớp.
- Dòng: `cluster_K150` trong `results/gr1_gcn/lineage_20261116/folds.csv` (cột `cluster_L150`).
- Độ trễ giải trình tự: với mỗi năm Y, lấy phân vị 5 của số BioSample các chủng năm Y làm mốc
  "đợt đăng ký đầu của năm Y". Độ trễ của một chủng = (năm lớn nhất có mốc không vượt số BioSample
  của nó) trừ năm phân lập. **Hồi cứu** = độ trễ từ 2 trở lên; **ngay** = từ 1 trở xuống.

## Phần A: mỗi khả năng để lại dấu vết gì

| khả năng | hướng lỗi | dòng của bộ gen | backbone của nguyên tố | kiểu hình |
|---|---|---|---|---|
| L, mất nguyên tố trước khi giải trình tự | chỉ kháng trống | dòng hay mang nguyên tố đó | còn một phần, hoặc mất hết | đúng tổ hợp của một nguyên tố |
| M, lệch mẫu hoặc nuôi cấy lẫn | cả hai hướng, ngang nhau nếu tráo trong cohort | dòng ngẫu nhiên của bộ gen trống gene | không | tổ hợp có thật của chủng khác |
| E, sai số AST độc lập | lệch về kháng trống theo tỉ lệ nhạy trên kháng | dòng ngẫu nhiên | không | một thuốc, sát breakpoint |

### A1. Kiểm kê (mô tả, không dự đoán)
Bảng mọi ô FN, FP theo lớp; số bộ gen FN1, FN2+, FP1, FP2+; STR báo riêng.

### A2. Đối xứng
Nếu lệch mẫu trong cohort là nguyên nhân chính của FN2+ thì kỳ vọng số FP2+ bằng số FN2+.
- Phép kiểm: nhị thức hai phía trên (FN2+, FP2+) với xác suất 0,5.
- Quy tắc: FN2+ ít nhất gấp 3 lần FP2+ **và** p dưới 0,05 thì bác "tráo mẫu đối xứng là nguyên
  nhân chính". Ngược lại không bác.
- Em **đã biết gần hết** kết quả (mục 1 ở trên), nên đây là suy luận từ số đã có, không phải phép
  thử tầm nhìn của em.
- Giới hạn viết trước: phép này không bác được sai số AST (E), vì E cũng lệch về kháng trống; và
  không bác được lệch mẫu một chiều với đối tác nằm ngoài cohort nếu quần thể đối tác khác tỉ lệ kháng.

### A3. Dòng của bộ gen bất đồng (phép thử chính, CHƯA biết kết quả)
- Tập tham chiếu, chỉ gồm bộ gen khớp: **Q** = kháng từ hai lớp trở lên (có gene); **P** = không
  kháng lớp nào và không mang gene lớp nào.
- Phân bố cụm làm trơn: (đếm trong tập + 1 × tần suất cụm toàn cohort) / (cỡ tập + 1).
- Với tập đích D: tìm π cực đại hoá Σ log(π·q(cụm) + (1−π)·p(cụm)), lưới 0 tới 1 bước 0,01.
  Khoảng 95%: bootstrap 2.000 lần trên D.
- **Đối chứng bắt buộc, quyết định phép thử có hiệu lực không:** 200 lần, rút ngẫu nhiên từ Q một
  nhóm bằng cỡ D (bỏ nhóm đó khỏi Q khi ước lượng q) rồi ước lượng π; làm tương tự với P. Phép
  thử **có hiệu lực** nếu trung vị π của nhóm rút từ Q từ 0,80 trở lên và của nhóm rút từ P từ
  0,20 trở xuống. Không đạt thì **không diễn giải** A3.
- Quy tắc đọc cho D = FN2+: π từ 0,70 trở lên và cận dưới trên 0,50 thì "giống mất nguyên tố";
  π từ 0,30 trở xuống và cận trên dưới 0,50 thì "giống dòng ngẫu nhiên" (lệch mẫu hoặc sai số AST);
  còn lại "hỗn hợp, chưa phân định".
- **Dự đoán của em: π của FN2+ không quá 0,50.** Độ tin thấp. Lý do: bản lắp ráp ngắn như bộ gen
  nhạy, và SGI1 nằm trên nhiễm sắc thể nên khó mất.
- Làm thêm cho FN1 theo từng lớp có từ 5 bộ gen trở lên (Q và P theo lớp), và cho FN của STR.
- Kiểm chéo mịn hơn (mô tả): với mỗi bộ gen FN2+, trong cùng cụm K150 có bao nhiêu bộ gen khớp
  mang đúng kiểu hình đó, và tỉ lệ bộ gen khớp của cụm có kháng.

### A4. Hàng xóm gần nhất
Khoảng cách Hamming trên các cột accessory tần suất 1 tới 99 phần trăm (như `DIAGNOSTICS_VI.md`).
- Nếu bộ gen bất đồng là bản giải trình tự lại của một chủng khác trong cohort thì hàng xóm gần
  nhất của nó phải gần bất thường. Tỉ lệ nền: 2,0 phần trăm bộ gen có hàng xóm trong vòng 10 gene.
- Quy tắc: từ 30 phần trăm FN2+ trở lên có hàng xóm trong vòng 10 gene thì ủng hộ "giải trình tự
  nhầm một chủng khác của cohort". **Dự đoán: dưới 30 phần trăm.**
- Báo kèm: hàng xóm gần nhất của từng bộ gen FN2+ mang gene gì, kháng gì.

### A5. Backbone của nguyên tố
- Mốc: `blaCMY-2`, `blaCARB-2`, `blaTEM-1B`, `floR`, `tet(A)`, `tet(B)`, `tet(G)`, `sul1`, `sul2`,
  `aadA2`, `aph(6)-Id`. Với mỗi mốc, cột đánh dấu = cột accessory có mặt ở từ 70 phần trăm bộ gen
  khớp mang mốc và không quá 2 phần trăm bộ gen khớp không mang mốc. Mốc nào dưới 3 cột thì bỏ.
- Điểm của một bộ gen với một mốc = tỉ lệ cột đánh dấu có mặt. Đối chứng: bộ gen khớp mang mốc
  (kỳ vọng từ 0,7) và tập P (kỳ vọng gần 0).
- Bộ gen "còn backbone" nếu điểm lớn nhất trên các mốc từ 0,50 trở lên.
- Quy tắc: từ 50 phần trăm FN2+ trở lên còn backbone thì nguyên tố có trong bản lắp ráp và phải mở
  lại câu hỏi chú giải; không quá 20 phần trăm thì cả nguyên tố vắng. **Dự đoán: không quá 20 phần
  trăm.** (Cột Roary đến từ một pipeline chú giải khác cột NARMS, nên đây cũng là một phép kiểm
  độc lập cho câu "No determinants detected".)

### A6. Thời điểm
- Biến kết cục: bộ gen có ít nhất một ô FN trong sáu lớp.
- (a) Hồi cứu so với ngay, cả cohort, Fisher hai phía. Em **đã biết** chiều (mục 2), không tính là dự đoán.
- (b) **Chỉ trong năm 2016**, hồi cứu so với ngay. CHƯA biết. **Dự đoán: tỉ lệ ở nhóm hồi cứu cao
  hơn**, nhưng nhóm ngay chỉ khoảng 36 bộ gen nên em không kỳ vọng p dưới 0,05. Quy tắc: chỉ báo
  chiều và khoảng tin cậy của tỉ số chênh, không tuyên bố gì nếu khoảng chứa 1.
- (c) Ô FP có dồn vào nhóm hồi cứu như ô FN không (mô tả). Lệch mẫu thì cả hai hướng cùng dồn; mất
  nguyên tố thì chỉ FN.

### A7. Mức MIC của ô FN (mô tả)
Chỉ hai thuốc có hơn một bậc kháng trên thang đo: AXO (4, 8 so với từ 16) và TET (16 so với 32).
Báo tỉ lệ ô FN nằm ở bậc kháng thấp nhất, cạnh tỉ lệ đó ở bộ gen khớp mang gene.

### A8. Luật không học so với panel có học (mô tả, nối với deck 54)
Trên cùng 1.167 bộ gen và 5 thuốc: ô mà luật đúng còn hồi quy logistic trên panel 71 allele sai
(`lineage_20261116/panel_error_cases.csv`, 77 bỏ sót và 10 báo nhầm dưới L150v), và ngược lại.

## Phần B: dưới breakpoint còn gì để học

Tập W = bộ gen `No determinants detected`. Với mỗi thuốc chỉ dùng ô không kháng (S hoặc I).

### B1. Đợt đo hay bộ gen
- Nhị phân hoá MIC nhóm nhạy: CHL từ 8 so với tới 4; FOX từ 4 so với tới 2; AMP từ 2 so với 1;
  FIS từ 32 so với tới 16. (AUG, AXO, TET gần như không biến thiên trong W, bỏ.)
- Bốn bộ đặc trưng, hồi quy logistic C bằng 1, CV 5 phần phân tầng lặp 5 lần, đo AUC:
  `nam` (một cột mỗi năm); `dong` (một cột mỗi cụm K300, cụm dưới 5 bộ gen gộp chung);
  `nam+dong`; `nam+accessory` (thêm các cột accessory tần suất 1 tới 99 phần trăm trong W).
- Phép kiểm cho dòng: hiệu AUC(`nam+dong`) trừ AUC(`nam`), so với phân bố khi hoán vị nhãn dòng
  **bên trong từng năm** 200 lần.
- Phép kiểm chuyển dòng: `nam+accessory` với CV giữ trọn cụm K150 (GroupKFold 5 phần).
- **Dự đoán:** (i) AUC của `nam` từ 0,60 trở lên ở ít nhất 2 trong 4 thuốc; (ii) dòng thêm dưới
  0,03 AUC ở cả 4 thuốc. Độ tin thấp ở (ii).
- Quy tắc đọc: thuốc nào dòng thêm từ 0,03 trở lên với p hoán vị dưới 0,05 thì "có tín hiệu di
  truyền dưới breakpoint"; nếu không thuốc nào thì "phần sai đúng bậc là nhiễu theo đợt, bảng tra
  đã ở trần".

### B2. Các thuốc có lệch cùng nhau trong một lần đo không
- Trong W: log2 MIC của CHL, FOX, AMP, FIS, trừ trung bình theo năm, rồi tương quan Spearman từng cặp.
- **Dự đoán:** dương ở ít nhất 4 trên 6 cặp, trung bình từ 0,05 tới 0,25 (hiệu ứng mật độ cấy).
- Điểm chung của một bộ gen = trung bình các phần dư đã chuẩn hoá. Điểm chung có theo dòng không:
  phương sai giải thích bởi cụm K300 so với hoán vị trong năm (200 lần).

### B3. Ca trung gian không gene có phải đuôi của cùng một lệch không
- Với CHL: so điểm chung **tính từ các thuốc khác** (không dùng CHL) của các bộ gen W có CHL bằng
  16 với các bộ gen W có CHL tới 8. Mann Whitney một phía.
- **Dự đoán: cao hơn, p dưới 0,05.** Nếu đúng thì ca CHL trung gian là đuôi của một lệch chung
  (kỹ thuật hoặc bơm tống), không phải lỗi rời rạc.
- Làm tương tự cho TET I và FOX I nếu có từ 3 bộ gen trong W, chỉ mô tả.

### B4. Trần của đúng bậc
- Trên cả 1.167 bộ gen, 7 thuốc có MIC, CV 5 phần lặp 5 lần: bảng tra theo tổ hợp gene của lớp;
  bảng tra theo tổ hợp gene × năm; theo tổ hợp gene × cụm K300 (ô chưa gặp thì lùi về tổ hợp gene,
  rồi về giá trị phổ biến chung).
- **Dự đoán:** thêm năm tăng đúng bậc trung bình từ 0,01 tới 0,05; thêm dòng tăng ít hơn thêm năm.

## Không được nói, dù kết quả thế nào
- Không được gọi bộ gen nào là "mất plasmid" hay "tráo mẫu" như một sự kiện đã chứng minh. Các
  phép này chỉ dịch xác suất giữa các khả năng; muốn chứng minh phải quay lại chủng lưu.
- Không được suy từ Typhimurium sang serovar khác.
- Phần B không nói gì về thuốc mà nhóm nhạy không biến thiên trên thang đo (AXO, TET).
- Không được đổi ngưỡng nào ở trên sau khi thấy số.
