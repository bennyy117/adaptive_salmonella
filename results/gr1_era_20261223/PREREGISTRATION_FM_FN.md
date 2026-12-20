# Chốt trước đợt FM và FN (đêm thứ ba mươi lăm, 23/12/2026)

Viết sau khi đã lấy metadata (`fm_bvbrc_meta.csv`, `fm_ena_run.tsv`) và **trước** khi tách bất kỳ con số nào theo nhóm bộ gen bất thường,
nhóm báo nhầm, hay dòng. Mã chấm `code/gr1_era/part_fm_fn.py` viết sau tệp này và không được đổi định nghĩa.

## Vì sao hỏi

Ở cohort nội bộ có ba phát hiện về cơ chế mà bài Q1 cần, nhưng cả ba mới đứng ở **một** cohort:

1. Bộ gen kháng mà không mang gene nào **giống chủng nhạy về dòng**, không giống chủng kháng đã mất nguyên tố (đợt A3, 06/12, chốt trước:
   π bằng 0,07, khoảng 0,00 tới 0,28, đối chứng 1,00 và 0,00).
2. Chúng **dồn vào lô giải trình tự hồi cứu 2015 tới 2016** (18 trên 416 so với 2 trên 751, tỉ số chênh 16,9). Chiều này đã biết trước khi
   chốt nên chưa bao giờ là phép thử; đính chính 07/12 còn nói đúng mức là "dồn vào đợt 2015 và 2016", không phải "dồn vào mọi bộ gen giải
   trình tự muộn".
3. Chúng đi thành chuỗi số mẫu liền nhau (A9, hậu nghiệm).

Đợt FM hỏi phát hiện 2 và 3 ở cohort ngoài. Đợt FN hỏi phát hiện 1 ở cohort ngoài, với dòng là kiểu MLST.

## Điều em đã biết trước khi viết (phải khai)

- Từ đợt BD (đêm thứ chín): 28 bộ gen ngoài trống allele mà có nhãn kháng (mọi thuốc, không chỉ bảy thuốc chính) rải từ 1956 tới 2015, năm
  đông nhất là 2015 với 7 trên 28, và 15 trên 28 chỉ kháng một thuốc.
- Serovar của 13 bộ gen bỏ sót ngoài trong đợt FL: 5 Enteritidis, 2 Newport, 2 Saintpaul, 2 Anatum, 1 Infantis, 1 Heidelberg. Tức em biết
  phần lớn thành phần serovar của nhóm D ở đợt FN, nên phép thử gộp của FN **không mù** với serovar; phép thử trong serovar thì mù.
- Bảng độ trễ theo năm thu mẫu của **toàn cohort** (không tách nhóm): trước 2013 mọi bộ gen có độ trễ từ 2; 2013 tới 2015 có 300 bộ gen
  độ trễ 0 tới 1 và 297 bộ từ 2; 2016 tới 2018 có 96 và 188; từ 2019 mọi bộ gen có độ trễ 0 tới 1. Nghĩa là "hồi cứu" gần như trùng với
  "cũ", nên phép thử thô bị thời kỳ chi phối; phép thử chính phải so trong cùng năm thu mẫu.

## Đơn vị có tồn tại không

2.518 bộ gen ngoài có nhãn; 2.463 có năm thu mẫu; 2.312 có cả năm thu mẫu và năm giải trình tự (782 độ trễ 0 tới 1, 1.530 từ 2). Trong
các năm 2013 tới 2018 có cả hai loại. 2.595 trên 2.675 bộ gen của bảng metadata có kiểu MLST.

## Định nghĩa chung

- **Bộ gen**: mọi khóa trong `Ye` (2.518), khóa đọc dạng chuỗi.
- **Trống allele**: tập allele của `unified_raw_calls.csv` (bỏ mdsA, mdsB) rỗng, như mọi đêm trước.
- **Nhóm Z (bất thường)**: trống allele **và** có ít nhất một thuốc trong bảy thuốc chính mang nhãn kháng.
- **Nhóm F (báo nhầm, đối chứng)**: có ít nhất một thuốc chính mà luật (danh mục soát trên cohort nội bộ, `cat_noi`) gọi kháng và nhãn là
  nhạy.
- **Năm giải trình tự**: năm nhỏ nhất của `first_public` trên mọi lượt đọc ENA gắn với BioSample của bộ gen; nếu không có lượt đọc thì năm
  của `completion_date` của BV-BRC; không có cả hai thì bỏ khỏi đợt FM.
- **Độ trễ** = năm giải trình tự trừ năm thu mẫu (năm của bảng metadata dự án). Âm thì bỏ. **Hồi cứu**: độ trễ từ 2 (định nghĩa nội bộ).
  **Ngay**: độ trễ 0 hoặc 1.

## Đợt FM: lô hồi cứu và chuỗi số hiệu

- **Phép thử chính (FM1)**: Mantel Haenszel, mỗi năm thu mẫu từ 2013 tới 2018 là một tầng, chỉ dùng tầng có cả bộ gen hồi cứu và bộ gen
  ngay; kết cục Z; tỉ số chênh hồi cứu so với ngay; p một phía (chiều hồi cứu cao hơn) của phép thử Mantel Haenszel có hiệu chỉnh liên tục.
- **FM2**: Fisher một phía trên toàn bộ năm, kết cục Z. Em ghi rõ phép này bị thời kỳ chi phối.
- **FM3 (đối chứng)**: như FM1 nhưng kết cục F.
- **FM4 (chuỗi)**: trục là phần số của BioSample. T = số bộ gen Z có một bộ gen Z khác lệch số hiệu không quá 2. Phân bố rỗng: hoán vị
  nhãn Z giữa các bộ gen **cùng năm thu mẫu** (bộ gen có BioSample và năm), 20.000 lần, hạt 2026. p = tỉ lệ lần hoán vị có T không nhỏ hơn
  T quan sát.

| mã | dự đoán | độ tin |
|---|---|---|
| FM1 | tỉ số chênh Mantel Haenszel lớn hơn 1 **và** p một phía dưới 0,05 | 35 |
| FM2 | Fisher một phía p dưới 0,05, tỉ số chênh lớn hơn 1 | 70 |
| FM3 | báo nhầm **không** dồn: tỉ số chênh Mantel Haenszel không quá 1,5 **hoặc** p một phía từ 0,05 | 60 |
| FM4 | T vượt phân bố rỗng: p dưới 0,05 | 30 |

**Luật rỗng của FM:** FM1 và FM3 không phải phép thử nếu các tầng dùng được có ít hơn 100 bộ gen hồi cứu hoặc ít hơn 100 bộ gen ngay,
hoặc có ít hơn 5 bộ gen Z (với FM3: ít hơn 5 bộ gen F) trong các tầng ấy. FM2 không phải phép thử nếu có ít hơn 8 bộ gen Z có độ trễ. FM4
không phải phép thử nếu có ít hơn 8 bộ gen Z có BioSample.

**Cách đọc:** FM1 đạt và FM3 đạt thì phát hiện "lô hồi cứu" của nội bộ có bản sao ở cohort ngoài, đặc hiệu cho bỏ sót. FM1 trượt mà FM2 đạt
thì chỉ được nói Z dồn vào bộ gen **cũ**, không tách được hồi cứu với thời kỳ (cách đo, breakpoint, lưu chủng lâu đều đi cùng tuổi). FM4 đạt
thì có dấu vết theo lô ở trục số hiệu.

## Đợt FN: dòng của nhóm Z, dòng là kiểu MLST

- **Tập tham chiếu**: Q = bộ gen có ít nhất một thuốc chính mà nhãn kháng **và** luật `cat_noi` gọi kháng (kháng có gene). P = bộ gen không
  có thuốc chính nào mang nhãn kháng **và** trống allele. D = nhóm Z. Ba tập rời nhau. Bỏ bộ gen thiếu MLST khỏi cả ba.
- **Dòng gộp** l = serovar cộng kiểu MLST. Phân bố làm trơn như A3: q(l) = (đếm trong Q + 1 × tần suất của l trong cohort) / (cỡ Q + 1);
  p(l) tương tự.
- **Dòng trong serovar**: q(l | s) = (đếm trong Q của l + 1 × tần suất của l trong serovar s) / (cỡ Q trong s + 1); p(l | s) tương tự. Serovar
  nào không có bộ gen Q hoặc P thì q bằng p, tức không đóng góp thông tin.
- **π**: cực đại Σ log(π·q + (1 − π)·p) trên D, lưới 0 tới 1 bước 0,01; khoảng 95 phần trăm bootstrap 2.000 lần trên D, hạt 2026.
- **Đối chứng quyết định hiệu lực**: 200 lần rút một nhóm cỡ bằng D từ Q (bỏ nhóm ấy khỏi Q khi ước lượng q) rồi ước lượng π; tương tự với P.
  Bản gộp rút đều; bản trong serovar rút **khớp serovar** (với mỗi bộ gen của D rút một bộ cùng serovar; serovar không có thì bỏ lượt ấy). Có
  hiệu lực nếu trung vị π của nhóm rút từ Q từ 0,80 và của nhóm rút từ P không quá 0,20 (luật A3).
- **Cách đọc** (luật A3): π từ 0,70 và cận dưới trên 0,50 thì "giống chủng kháng mất nguyên tố"; π không quá 0,30 và cận trên dưới 0,50 thì
  "giống chủng nhạy bị gắn kết quả kháng"; còn lại "chưa phân định".

| mã | dự đoán | độ tin |
|---|---|---|
| FN1 | bản trong serovar (chính) có hiệu lực | 40 |
| FN2 | bản trong serovar: π không quá 0,50 (chỉ chấm nếu FN1 đạt) | 55 |
| FN3 | bản gộp có hiệu lực | 75 |
| FN4 | bản gộp: π không quá 0,50 (chỉ chấm nếu FN3 đạt; không mù với serovar, xem phần khai) | 70 |

**Luật rỗng của FN:** không phải phép thử nếu D có ít hơn 10 bộ gen có MLST. FN2 và FN4 là "không phải phép thử" nếu đối chứng của bản
tương ứng không đạt.

## Điều không được nói

- Không được nói FM chứng minh mất plasmid khi lưu chủng: Z dồn vào bộ gen hồi cứu hợp với mất plasmid, nhầm chủng khi hồi sinh, và cả cách đo
  cũ như nhau.
- Không được dùng FN gộp làm bằng chứng chính, vì em đã biết thành phần serovar.
- Không được đổi ngưỡng độ trễ, tầng năm, hay định nghĩa nhóm sau khi thấy kết quả. Mọi phân tích thêm sau khi thấy kết quả phải ghi là hậu
  nghiệm.
