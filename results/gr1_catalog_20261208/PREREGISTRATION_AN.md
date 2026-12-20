# Chốt trước, đợt AN: nalidixic acid, thuốc mà tính kháng không mất theo plasmid (08/12/2026, đêm thứ năm)

## Chuyện gì đang treo

Đợt AH6 kết rằng dữ liệu **không tách được** hai lời giải thích cho các bộ gen "kháng mà trống
gene" của lô 2015 và 2016: (a) chủng kháng thật đã **mất plasmid** giữa lúc đo kháng sinh đồ và lúc
giải trình tự, (b) kháng sinh đồ đo một **quần thể khác** với tế bào được giải trình tự (cấy lẫn,
nhiễm chéo, gán nhầm theo lô). Mọi phép thử tới giờ đều dùng bảy thuốc chính, mà tính kháng của cả
bảy đều nằm trên nguyên tố di động.

Nalidixic acid (NAL) thì khác: kháng NAL là do **đột biến điểm trên nhiễm sắc thể** (`gyrA`,
`parC`). Đột biến điểm không rơi mất theo plasmid. Nên nếu một bộ gen thuộc nhóm bất thường mà
kiểu hình ghi kháng NAL, trong khi bộ gen không có đột biến nào, thì "mất plasmid" không giải thích
được ô ấy. NAL chưa từng được soi: đêm 06/12 dùng sáu lớp không có NAL, đợt AH dùng bảy thuốc chính.

## Những gì em đã biết trước khi chạy

- `l1_internal_by_drug.csv` (đợt L): nội bộ có **28** bộ gen kháng NAL; luật (`qnr`, `gyrA`, `parC`,
  `oqx`) bắt 21, **bỏ sót 7**, báo nhầm 20. Danh mục sửa không đổi gì ở NAL.
- Đếm token: kiểu hình `Nal` 28; cột dự đoán của NARMS có `Nal` 8 và `Cip(I/R)` 40.
- **Một dòng em đã lỡ nhìn thấy** khi in đầu bảng `source_samples.csv`: một bộ gen có kiểu hình
  đúng một chữ `Nal` và cột determinant ghi `No determinants detected`, nằm trong tám dòng đầu mà
  cả tám số mẫu đều bắt đầu bằng 2015. Vậy ít nhất một bộ gen kháng NAL mà trống gene gần như chắc
  thuộc năm 2015. Em ghi ra để ai chấm AN4 biết em không mù hoàn toàn.
- Cohort ngoài (`j0_rule_original.csv`): 1.839 ô NAL có nhãn, 54 kháng, luật bỏ sót 5, báo nhầm 6.
- Em **chưa** biết 7 bộ gen bị bỏ sót là những bộ nào, năm nào, có trùng nhóm bất thường không, và
  chưa biết bộ gen nào trong nhóm bất thường có chữ `Nal`.

## Định nghĩa, chốt trước khi chạy

- Nội bộ: `C.load()` cho bảng `s`; **kháng NAL** = có token `Nal` trong `s.pat`; còn lại coi là
  nhạy. Ma trận họ: 30 cột của `unified_family_amr.csv`, `cohort == internal`.
- **Cổng kiểm G0, NAL có được đo mọi năm không.** Đếm số bộ gen kháng NAL theo năm, cạnh số bộ gen
  mang `gyrA` hoặc `parC` của năm ấy. Nếu một khối năm liền nhau ở cuối có **0** bộ gen kháng NAL
  trong khi có từ 3 bộ gen mang `gyrA` hoặc `parC` (như streptomycin 2020 tới 2022), thì NAL coi
  như không đo ở khối ấy và **mọi** con số dưới đây chỉ tính trên các năm còn lại.
- **Kháng NAL trống gene** = kháng NAL và không mang họ nào trong `qnr`, `gyrA`, `parC`, `oqx`.
  Báo thêm `gyrB` và cả 30 họ cho từng bộ gen ấy.
- **S20** = 20 bộ gen có `nFN > 0` trong `C.genome_table(s)`, đúng tập mà đợt AH4 dùng.
  **Z16** = bộ gen kháng (`Concl == R`) ít nhất một trong bảy thuốc chính **và** mang 0 trên 30 họ.
  Nếu số đếm không ra 16 thì báo cả hai và dùng số đếm thật.
- **Nhóm cho** (cho giả thuyết quần thể khác) = bộ gen kháng ít nhất một trong bảy thuốc chính,
  không thuộc S20. `q` = tỉ lệ kháng NAL trong nhóm cho, tính riêng cho 2015 và 2016 (`q_cu`) và
  cho cả cohort (`q_tat`).
- **Mức nền `b`** = tỉ lệ kháng NAL trong các bộ gen mang 0 họ gene và không kháng thuốc chính nào.
- `k` = số bộ gen kháng NAL trong Z16.
- **Tỉ số hợp lý** `LR = P(k | quần thể khác) / P(k | mất plasmid)`, với
  `k ~ Nhị thức(|Z16|, q_cu)` dưới quần thể khác và `k ~ Nhị thức(|Z16|, b)` dưới mất plasmid (vì
  một bộ gen 0 họ không có đột biến QRDR nào, nên dưới mất plasmid nó chỉ kháng NAL ở mức nền).
  Nếu `b` bằng 0 thì thay bằng cận trên Wilson 95 phần trăm của nó, để LR không nổ.
- **Liền số mẫu** như đêm 06/12: cùng tiền tố năm của `Specimen ID`, số hiệu lệch không quá 2.
- **Tỉ lệ kháng NAL của dòng** = tỉ lệ kháng NAL trong cùng cụm `k300`, bỏ chính bộ gen đang xét.

## Luật đọc kết quả, chốt trước

Phép thử này **lệch một phía**, và em nói trước để không đọc quá tay:

- `k` từ 2 trở lên, và LR từ 10: em sẽ viết rằng mất plasmid **không** thể là lời giải thích duy
  nhất cho nhóm bất thường.
- `k` bằng 1: gợi ý, báo LR, không kết luận.
- `k` bằng 0: gần như **không có thông tin**. Với `q` cỡ 0,05 tới 0,10 thì xác suất thấy 0 dưới giả
  thuyết quần thể khác vẫn là 0,19 tới 0,44, nên LR không xuống dưới 0,2. Khi đó em sẽ viết "không
  tách được", kèm con số LR, chứ không viết "ủng hộ mất plasmid".

## Dự đoán, viết trước khi chạy

**AN1.** `q_tat` dưới 0,10. Tin chừng 70 phần trăm. *Nếu đúng thì phép thử yếu như em vừa nói.*

**AN2.** `k` bằng 0. Tin chừng 55 phần trăm. *Em nghiêng về "quần thể khác" từ đêm 06/12, nhưng với
`q` thấp thì ngay cả khi nó đúng, số kỳ vọng cũng chỉ chừng 1.*

**AN3.** Trong các bộ gen kháng NAL trống gene, không quá 1 bộ thuộc S20. Tin chừng 60 phần trăm.

**AN4.** Các bộ gen kháng NAL trống gene **không** dồn vào 2015 và 2016: từ 2 tới 4 trên 7 thuộc
hai năm ấy (kỳ vọng 2,7 nếu rải theo cỡ thời kỳ). Tin chừng 60 phần trăm. *Em đoán phần lớn là
phần dư sinh học, bơm đẩy hoặc đột biến ngoài danh mục, chứ không phải chuyện của lô.*

**AN5.** Dưới 3 trên 7 bộ gen ấy mang `gyrB`, tức không lộ ra dòng thiếu "`gyrB` cho NAL". Tin
chừng 70 phần trăm.

**AN6.** Không quá 1 bộ gen kháng NAL trống gene nằm liền số mẫu với một bộ gen của S20. Tin chừng
65 phần trăm.

**AN7.** Từ 4 trên 7 bộ gen ấy có kiểu hình chỉ một chữ `Nal`, không kháng gì khác. Tin chừng 55
phần trăm.

**AN8.** Từ 18 trên 20 ô báo nhầm của NAL là bộ gen mang `qnr` mà không mang `gyrA` hay `parC`. Tin
chừng 75 phần trăm. *Gần như biết trước: đợt AL đếm 29 bộ gen mang riêng `qnr`.*

**AN9.** Tỉ lệ kháng NAL của dòng: trung vị của các bộ gen kháng NAL trống gene dưới 0,10, tức
chúng lẻ tẻ chứ không thuộc một dòng kháng NAL mà phép gọi đột biến bỏ sót. Tin chừng 60 phần trăm.

**AN10, cohort ngoài.** Trong 5 ô NAL mà luật bỏ sót ở cohort ngoài (mọi nhãn lab, cả hai nguồn),
từ 3 ô thuộc bộ gen trống họ gene. Tin chừng 50 phần trăm.

## Phải báo dù kết quả thế nào

- Bảng từng bộ gen kháng NAL trống gene: số mẫu, năm, vùng, cụm dòng, kiểu hình đầy đủ, 30 họ, có
  thuộc S20 hay Z16 không, có liền số mẫu với S20 không.
- `q_cu`, `q_tat`, `b`, `k`, và LR với cả hai giá trị `q`.
- NAL chấm lại với ba luật: như danh mục (`qnr`, `gyrA`, `parC`, `oqx`); chỉ đột biến điểm (`gyrA`,
  `parC`); đột biến điểm cộng `gyrB`. Trên cả hai cohort. Đây là mô tả, không có dự đoán.
- **Một đính chính em đã thấy trước khi chạy:** deck 63 slide 7 gộp NAL với CIP và gọi danh mục ở
  đó là "danh mục gene thu nhận". Sai hai chỗ: danh mục của CIP và NAL **có** liệt `gyrA` và `parC`,
  và ở NAL luật không tệ (cohort ngoài F1 0,90, bỏ sót 5 trên 54, báo nhầm 6). Đợt này phải viết lại
  câu ấy cho đúng, dù các dự đoán trên ra sao.

## Không được nói

- 7 bộ gen là số nhỏ. Không phép kiểm nào ở đây đủ sức để nói "không có hiệu ứng".
- Nội bộ không có MIC của NAL, nên không biết ô nào sát ngưỡng. Không được đoán.
- `k` bằng 0 không ủng hộ mất plasmid. Xem luật đọc ở trên.
