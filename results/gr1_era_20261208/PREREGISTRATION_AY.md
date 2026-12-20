# Chốt trước, đợt AY: khuyến nghị L1 của đợt U có sống nổi khi chọn siêu tham số trung thực không (08/12/2026, đêm thứ tám)

## Chuyện gì đang treo

Bản bàn giao của dự án có một dòng rất rẻ và rất dễ nghe: *"đổi `penalty` của hồi quy logistic trên
đặc trưng accessory từ L2 sang L1 với C bằng 1, một chữ trong mã, và nó cải thiện mọi con số"*. Dòng
ấy ra từ đợt U, và đợt U chọn C bằng cách **nhìn thẳng vào chính tập kiểm mà nó dùng để báo cải
thiện**: năm điểm lưới, mỗi điểm được đo trên thời kỳ giữ lại, rồi lấy điểm tốt nhất. Đó là chọn mô
hình trên tập đo. Thêm nữa, L2 chỉ được dự một điểm (C bằng 1, mặc định của sklearn), còn L1 được
bốn, nên phép so không cân.

Các đợt P tới U và W tới AA chưa đêm nào được kiểm toán độc lập. Đợt này kiểm đúng chỗ load bearing
nhất của chuỗi ấy.

## Những gì em đã biết trước khi chạy

- Bảng chính của đợt P (chép từ `SUMMARY_VI.md`): accessory 4.073 cột, kiểm trên thời kỳ cũ, bỏ sót
  0,1356 chia ngẫu nhiên và 0,2639 khác thời kỳ; kiểm trên thời kỳ mới, 0,1614 và 0,1654. Luật tra
  gene 0,0702 và 0,0177.
- Bảng của đợt U: L2 C=1 ở thời kỳ cũ cho 0,1477 (ngẫu nhiên) và 0,2639 (khác thời kỳ); L1 C=1 cho
  0,1041 và 0,1259, với 60 cột khác 0. Khoảng cách tụt từ +0,1162 xuống +0,0218.
- `part_u.py` dùng **một** hoán vị CV, một hạt (`20261208`), `random_state=0`, và `max_iter=5000`.
- Em **chưa** chạy một lần chọn C nào bằng CV trong tập huấn luyện, và chưa chạy nhiều hạt.
- Hai con số 0,1477 (đợt U) và 0,1356 (đợt P) cho cùng một ô là do hai hoán vị CV khác nhau; dự án
  chưa bao giờ đo biên độ ấy.

## Định nghĩa, chốt trước khi chạy

**Dữ liệu.** Y hệt đợt U: 1.167 bộ gen nội bộ, ma trận accessory lọc tần suất `C.band` (4.073 cột),
bảy thuốc chính, nhãn `Concl` bỏ I. Thời kỳ cũ là năm 2015 và 2016 (454 bộ gen), mới là 2017 tới 2022.

**Lưới.** `C` thuộc {0,01; 0,03; 0,1; 0,3; 1; 3; 10}, cho **cả** L1 (`liblinear`) **và** L2
(`liblinear`), tức 14 cấu hình. L2 với C bằng 1 là mốc "hiện nay".

**Chọn trung thực.** Với mỗi thuốc và mỗi thời kỳ giữ lại: chọn C bằng CV 5 phần **chỉ trong thời kỳ
huấn luyện**, tiêu chí là F1 ở ngưỡng 0,5 gộp các phần (hòa thì lấy C nhỏ hơn); rồi khớp lại trên cả
thời kỳ huấn luyện và đo trên thời kỳ giữ lại. Nhánh chia ngẫu nhiên dùng CV lồng: 5 phần ngoài, và
trong mỗi phần huấn luyện lại CV 5 phần để chọn C.

**Chọn theo tập đo (mốc lạc quan).** Cùng lưới, nhưng lấy điểm tốt nhất đo trên chính thời kỳ giữ
lại. Hiệu số giữa mốc này và cách trung thực là **độ lạc quan của phép chọn**.

**Hạt.** Năm hạt cho mọi hoán vị CV: 20261208, 1, 2, 3, 4. Báo trung bình và biên độ. Phép đo khác
thời kỳ không có ngẫu nhiên nào ngoài `random_state` của bộ giải, nên nó tất định.

**Gộp.** Tỉ lệ bỏ sót gộp bảy thuốc = tổng FN chia tổng ca kháng, đúng như đợt P và U.

## Dự đoán, viết trước khi chạy

**AY1.** Với C chọn trung thực, L1 vẫn bỏ sót ít hơn L2 mặc định ở phép đo khác thời kỳ, thời kỳ cũ.
Tin chừng 65 phần trăm.

**AY2.** Tỉ lệ bỏ sót khác thời kỳ của L1 chọn trung thực **tệ hơn** con số 0,1259 mà đợt U đã báo.
Tin chừng 75 phần trăm.

**AY3.** Độ lạc quan của phép chọn cho L1 (chọn theo tập đo trừ chọn trung thực, bỏ sót khác thời kỳ,
thời kỳ cũ) từ 0,02 trở lên. Tin chừng 55 phần trăm.

**AY4.** L2 với C chọn trên cùng lưới bỏ sót ít hơn L2 mặc định từ 0,02 ở phép đo khác thời kỳ, thời
kỳ cũ. Nếu đạt thì một phần của "L1 hơn" thật ra là "C mặc định đặt sai chỗ". Tin chừng 60 phần trăm.

**AY5.** Số cột khác 0 trung bình của L1 chọn trung thực dưới 200. Tin chừng 60 phần trăm.

**AY6.** Các ô khác thời kỳ của bảng đợt P tái lập đúng từng ô bằng đường em viết lại. Tin chừng 70
phần trăm.

**AY7.** Qua năm hạt, tỉ lệ bỏ sót chia ngẫu nhiên của L2 ở thời kỳ cũ biến thiên không quá 0,02
(lớn nhất trừ nhỏ nhất). Tin chừng 50 phần trăm.

## Luật đọc kết quả, chốt trước

- AY1 đạt và AY3 nhỏ: dòng bàn giao giữ nguyên, chỉ thêm con số trung thực bên cạnh.
- AY1 trượt, hoặc AY4 đạt: dòng bàn giao phải viết lại thành "quét C cho cả hai phạt bằng CV trong
  tập huấn luyện", chứ không phải "đổi L2 sang L1".
- Dù thế nào cũng phải báo con số trung thực cạnh con số đã công bố.

## Phải báo dù kết quả thế nào

- Bảng 14 cấu hình, hai thời kỳ, bỏ sót ngẫu nhiên và khác thời kỳ, số cột khác 0.
- C được chọn cho từng thuốc và từng thời kỳ, ở cả hai cách chọn.
- Biên độ qua năm hạt cho mỗi ô có ngẫu nhiên.

## Không được nói

- Đây vẫn là một cohort Typhimurium và một cách chia thời kỳ; không nói gì về serovar khác.
- Luật tra gene không đổi theo đợt này; mọi so sánh với luật chỉ là chép lại số cũ.
