> **Đính chính đêm thứ năm (08/12/2026):** lý do loại nhóm `kieu_hinh` ở mục dưới **sai**. Nhóm ấy
> là kiểu hình do phòng thí nghiệm ghi (`code/gr2_residual/part_d.py` dòng 152,
> `code/gr2_reads/evidence_followup.py` dòng 16 tới 23), không phải dự đoán XGBoost; 75,9 phần trăm
> là tỉ lệ ô chỉ có nhãn máy của **bảng nhãn cũ**. AUG cũng có MIC đo thật ở mọi bộ gen nhóm MIC.
> Đợt AK chạy đúng như chốt trên nửa MIC, nên số của nó vẫn đúng cho nửa ấy. Đợt AM
> (`PREREGISTRATION_AM.md`) lặp lại trên cả hai nửa. Phần suy luận về mức nền ở AK6 cũng phải đọc
> cùng đính chính số 2 ở đầu `SUMMARY_VI.md`.

# Chốt trước, đợt AK: kết quả AH có lặp lại ở cohort thứ hai không (08/12/2026)

## Chuyện gì đang treo

Đợt AH kết luận rằng 34 trên 38 ô mà luật tra gene bỏ sót trên cohort nội bộ thuộc 17 bộ gen mà
năm đường đọc độc lập đều nói nhạy thuốc, và rằng tỉ lệ bỏ sót thật của luật là 0,0046 chứ không
phải 0,0413. Em đã tự ghi ra chỗ yếu của nó: **tiêu chí để đặt 34 ô sang một bên là do chính em
dựng lên**, trên chính cohort đã phát hiện ra chúng. Một kết luận như thế cần cohort thứ hai.

Hôm nay mới soi ra là cohort ngoài có cột nguồn nhãn
(`external_labels_lab_plus_mic_clsi_source.csv`): mỗi ô ghi `MIC` nếu nhãn đến từ nồng độ đo thật
rồi áp ngưỡng CLSI, hoặc `kieu_hinh` nếu lấy nguyên kiểu hình của BV-BRC. Đính chính 29/11 đã nói
nhóm `kieu_hinh` có 75,9 phần trăm là dự đoán của một mô hình XGBoost, **không phải đo**. Vậy phép
lặp lại phải chạy **chỉ trên nhóm `MIC`**: 1.298 tới 1.409 ô mỗi thuốc cho sáu thuốc (AUG không có
ô `MIC` nào), tổng 1.510 ô kháng, trên tám serovar.

## Những gì em đã biết trước khi chạy

Đã in: số ô `MIC` và số ca kháng từng thuốc, và số bộ gen từng serovar (219 tới 349). Em **chưa**
đếm bộ gen ngoài nào mang 0 họ gene, chưa chấm luật trên nhóm `MIC`, chưa xem serovar hay năm của
các ô bỏ sót.

Nội bộ, con số để so: trong 248 bộ gen kháng ít nhất một lớp, **16** mang 0 họ gene AMR
(6,5 phần trăm), và cả 16 là nhóm bất thường; trong 228 bộ gen kháng còn lại, **0** mang 0 họ.
34 trên 38 ô luật bỏ sót, tức **89,5 phần trăm**, thuộc nhóm ấy.

## Định nghĩa, chốt trước khi chạy

- **Ô** = cặp (bộ gen ngoài, thuốc) mà nguồn nhãn là `MIC` và nhãn không rỗng. Sáu thuốc: AMP,
  AXO, CHL, FIS, FOX, TET.
- **Luật** = danh mục sửa 08/12, đúng cái đang dùng khắp dự án.
- **Bộ gen trống họ gene** = mang 0 trên 30 cột họ gene của ma trận đã chú giải lại, cùng ma trận
  mà cohort nội bộ dùng.
- **Bộ gen có kháng** = kháng ít nhất một trong sáu thuốc trên, theo nhãn `MIC`.
- **Tỉ lệ kháng của nhóm** = tỉ lệ kháng thuốc ấy trong cùng serovar, bỏ chính bộ gen đang xét.
  Cohort ngoài không có cụm dòng 300 như nội bộ, nên serovar là đơn vị gần nhất; `lineage_clusters.csv`
  chạy thêm làm nhánh phụ nếu khớp được chỉ số.
- **Gộp** = cộng ô trên sáu thuốc rồi chia, không lấy trung bình tỉ lệ.

## Dự đoán, viết trước khi chạy

**AK1.** Trong các bộ gen ngoài có kháng, tỉ lệ mang 0 họ gene AMR dưới 15 phần trăm. Tin chừng 65
phần trăm.

**AK2.** Từ một nửa số ô mà luật bỏ sót trên nhóm `MIC` thuộc các bộ gen trống họ gene. Tin chừng
70 phần trăm. *Đây là dự đoán chính: nội bộ là 89,5 phần trăm.*

**AK3.** Đặt các ô ấy sang một bên thì tỉ lệ bỏ sót của luật giảm ít nhất một nửa. Tin chừng 70
phần trăm.

**AK4.** Ô không gene nằm trong serovar có tỉ lệ kháng thuốc ấy thấp hơn ô có gene, Mann Whitney
p dưới 0,01. Tin chừng 70 phần trăm. *Đây là bản sao của AH9 ở đơn vị thô hơn.*

**AK5.** Không có tập trung theo năm rõ rệt như nội bộ: không năm nào chiếm quá một nửa số bộ gen
trống họ gene mà có kháng. Tin chừng 55 phần trăm. *Nội bộ là 18 trên 20 thuộc hai năm liền nhau,
và đó là dấu hiệu của một lô mẫu; ngoài cohort gom từ nhiều phòng nên em đoán không thấy.*

**AK6.** Tỉ lệ bộ gen kháng mà trống họ gene **cao hơn** mức nội bộ 6,5 phần trăm. Tin chừng 60
phần trăm. *Vì cohort ngoài có tám serovar, trong đó có những cơ chế nhiễm sắc thể mà ma trận 30
cột không bắt được, còn nội bộ chỉ một serovar.*

## Không được nói

- Nhóm `MIC` của cohort ngoài vẫn là nhãn của người khác; "đo thật" chỉ có nghĩa là không phải dự
  đoán của mô hình, không có nghĩa là không có lỗi phòng thí nghiệm.
- Cohort ngoài **không có** ma trận accessory 4.073 cột và **không có** read thô, nên ba trong năm
  đường đọc của đợt AH không lặp lại được ở đây. Đợt này chỉ lặp lại được hai đường: trống họ gene
  và nhóm nhạy thuốc. Em phải nói ra rằng đây là phép lặp **một phần**.
- Serovar thô hơn cụm dòng 300 rất nhiều, nên AK4 yếu hơn AH9 kể cả khi nó đạt.
