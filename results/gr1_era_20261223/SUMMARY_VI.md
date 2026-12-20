# Đêm thứ ba mươi lăm (23/12/2026): bằng chứng cơ chế đã nằm sẵn trên đĩa, và hai phép lặp lại ở cohort ngoài

Chốt trước: `PREREGISTRATION_FM_FN.md`, viết sau khi lấy metadata và trước khi tách bất kỳ con số nào theo nhóm. Mã chấm chạy thử một lần trên
nhãn đã xáo trộn trước khi chấm thật. **8 dự đoán, 7 phép thử thật, 1 sai**; độ tin trung bình 57,1 phần trăm dự báo 3,0 lần trượt, tức đêm
nay em tự tin thấp hơn mức đáng có.

## Phát hiện lớn nhất của đêm không phải một phép tính mới

Khi tìm câu hỏi cho đêm nay, em thấy khung bản thảo Q1 viết hôm qua **bỏ sót** gần hết bằng chứng về cơ chế mà dự án đã có từ ngày 06/12 tới
đêm thứ chín. Em đưa chúng vào khung thành các khẳng định C15 tới C20, mỗi cái kèm tệp nguồn và trạng thái (chốt trước hay hậu nghiệm):

- **Dòng (A3, chốt trước):** bộ gen kháng mà không mang gene thuộc dòng của chủng nhạy, π bằng 0,07 (0,00 tới 0,28), đối chứng 1,00 và 0,00.
- **Lô (A6):** 18 trên 416 bộ gen hồi cứu so với 2 trên 751 bộ gen giải trình tự ngay; chiều này đã biết trước khi chốt, và đính chính 07/12 nói
  đúng mức là "đợt 2015 và 2016", không phải "mọi bộ gen giải trình tự muộn".
- **Chuỗi số mẫu (A9, hậu nghiệm)** và **mẫu đứng cạnh trùng kiểu gene (AR, chốt trước, p 0,0002)**; ở cohort ngoài phép AR trượt như đã chốt
  (BD, p 0,09).
- **Ô bỏ sót kháng mạnh (EK):** ở AXO và TET, 9 trên 10 ô bỏ sót nằm ở đỉnh thang.

## Bảng 21 bộ gen nội bộ bị bỏ sót (mô tả, `bang_21_bo_gen.csv`)

| nhóm | bộ gen | năm 2015 hoặc 2016 | hồi cứu | trong chuỗi số mẫu | có mẫu đứng cạnh trùng | ô có gene trong đọc thô |
|---|---|---|---|---|---|---|
| A, không mang họ gene nào | 16 | 15 | 15 | 9 | 4 | 0 trên 33 |
| B, chỉ thiếu một gene | 5 | 3 | 2 | 0 | 0 | 4 trên 5 |

Bốn ô có gene của nhóm B là blaCARB-2 với AUG (lỗ hổng danh mục). Ngoại lệ duy nhất của nhóm A ngoài lô hồi cứu là 2019AM-3554, giải trình
tự ngay, mà mẫu đứng cạnh 2019AM-3555 mang đúng kiểu gene cho cả bảy thuốc của nó.

## Đợt FN: nhóm bất thường ngoài cũng mang dòng của chủng nhạy

13 bộ gen ngoài trống allele mà có thuốc chính mang nhãn kháng (12 có MLST). **Cả bốn dự đoán đạt**: cả bản trong serovar lẫn bản gộp đều có
đối chứng đạt (rút từ Q cho 1,00, rút từ P cho 0,00) và đều cho **π bằng 0,00**.

Phần soi hậu nghiệm (`part_fn_hau_nghiem_console.txt`) cho thấy kết quả đứng trên ít bộ gen hơn con số gợi ý. MLST chỉ phân biệt được ở
Newport ST118 (3 trên 70 bộ gen kháng có gene so với 33 trên 81 bộ gen nhạy của Newport thuộc ST118, hai bộ gen D ở đây), yếu ở Enteritidis
ST11 (0,84 so với 0,95, bốn bộ gen), và không phân biệt gì ở Anatum và Infantis. Hai bộ gen Saintpaul thuộc dòng mà cả Q lẫn P đều không có,
nên ở đó chỉ phép làm trơn quyết định. Bỏ hai bộ ấy và bỏ cả 590.12643 (bộ gen Heidelberg mà lượt đọc ở đợt FL không có lấy một đọc
Salmonella), π vẫn bằng 0,00 trên 9 bộ gen. Câu đúng mức: **ở chỗ MLST phân biệt được, nhóm bất thường ngoài giống chủng nhạy, như A3 ở
nội bộ; phần lớn còn lại MLST không đủ mịn để nói gì.**

## Đợt FM: lô hồi cứu không tách được khỏi tuổi của chủng

- **FM1 không phải phép thử:** trong các năm 2014 tới 2018, nơi có cả bộ gen hồi cứu lẫn bộ gen ngay, chỉ có 2 bộ gen Z.
- **FM2 đạt sát ngưỡng** (tin 70): Z chiếm 11 trên 1.530 bộ gen hồi cứu so với 1 trên 782 bộ gen ngay, tỉ số chênh 5,66, p một phía 0,0499.
  Nhưng 11 bộ gen Z hồi cứu được thu từ 1977 tới 2014, còn bộ gen Z giải trình tự ngay duy nhất thu năm 2015: đây là "chủng cũ", đúng như bản
  chốt đã cảnh báo.
- **FM3 đạt** (tin 60) chỉ trong tầng năm, với 5 bộ gen báo nhầm. Tính thô như FM2 (hậu nghiệm) thì **báo nhầm còn dồn vào bộ gen hồi cứu mạnh
  hơn**: 47 trên 1.530 so với 3 trên 782, tỉ số chênh 8,23, p 2,7 × 10⁻⁶. Gần một nửa (22 trên 47) là ô AXO của blaHERA, thu từ 2006 tới
  2012, đúng cặp mà đêm 33 đã thấy, tức một chuyện danh mục chứ không phải chuyện canh cấy.
- **FM4 trượt** (tin 30): không hai bộ gen Z nào lệch số hiệu BioSample không quá 2.

Theo luật đọc đã chốt: chỉ được nói nhóm bất thường ngoài dồn vào bộ gen **cũ**; không tách được hồi cứu với thời kỳ, và ở cohort ngoài chỗ dồn
ấy không đặc hiệu cho bỏ sót. Phát hiện "lô hồi cứu" vẫn chỉ đứng ở cohort nội bộ.

## Em đoán sai ở đâu

- **FM4:** chuỗi số hiệu không xuất hiện ở cohort ngoài. Có lẽ vì 13 bộ gen Z đến từ nhiều người nộp và nhiều thập kỷ khác nhau, không có lô nào
  để thành chuỗi.
- Về độ tin: em đặt FN1 ở 40 vì sợ MLST quá thô để đối chứng chạy; đối chứng chạy, nhưng phần soi hậu nghiệm cho thấy nỗi sợ ấy không sai hẳn.

## Điều em phải khai

- Những gì em biết trước khi chốt (năm của nhóm BD, serovar của 13 bộ gen đợt FL, bảng độ trễ toàn cohort) đã ghi trong bản chốt.
- FM2 đạt với p 0,0499, sát ngưỡng 0,05 đã chốt; em chấm là đạt vì ngưỡng là ngưỡng đã viết, nhưng không dùng nó làm bằng chứng cho cơ chế.
- Phép thô cho báo nhầm và phần soi từng bộ gen của FN là hậu nghiệm.

## Bản thảo

Khung bản thảo có thêm C15 tới C20 và đoạn chào sửa lại khung cơ chế. Có thêm bản nháp phần Kết quả (`ban_thao_q1/KET_QUA_EN.md`) và phần Mở đầu,
Bàn luận, Giới hạn (`ban_thao_q1/BAN_LUAN_EN.md`).
