# Bổ sung cho Phần A, viết SAU khi đã xem kết quả A1 tới A8

Viết đêm 06/12/2026, sau khi `part_a_console.txt` đã có và trước khi tính bất kỳ con số nào dưới
đây. Mọi mục ở đây là **hậu nghiệm**: câu hỏi nảy ra từ việc nhìn bảng A1 và A6. Chúng không có sức
chứng minh như A3, A4, A5 (ba mục đó chốt trước và chưa biết kết quả). Ghi rõ đã thấy gì.

## Đã thấy gì khi viết bổ sung này

1. Bảng A1 liệt kê 30 bộ gen bất đồng. Nhìn bằng mắt, số mẫu của các bộ gen kháng trống đi thành
   chuỗi liền nhau: 2015AM-0169, 0170, 0171; 2015AM-0361, 0362; 2016AM-1391, 1392, 1393;
   2016AM-2416, 2417.
2. A3: π của FN2+ là 0,07, khoảng 0,00 tới 0,28, đối chứng đạt. Không bộ gen FN2+ nào có một bộ gen
   khớp cùng kiểu hình trong cùng cụm K150. Năm bộ gen có kiểu hình (AST, AT, ASGen, SSuTGen) không
   xuất hiện ở bất kỳ bộ gen khớp nào của cohort.
3. A2 theo quy tắc chốt trước: 11 so với 3, p 0,057, **không đạt** ngưỡng 0,05. Ba bộ gen FP2+ đều
   mang gene của một integron (hai bộ mang `aac(3)-VIa` cùng `ant(3'')-Ia`) và nằm ở năm 2017, 2019,
   2020, không phải 2015 hay 2016.
4. A6: ô FN dồn vào nhóm hồi cứu (18 trên 416 so với 2 trên 751), ô FP thì không (1 trên 416 so với
   9 trên 751).
5. Bảng theo năm: STR có 14, 10 và 7 ô "mang gene mà nhạy" ở 2020, 2021, 2022. Kiểm ngay: token `S`
   **không xuất hiện ở bộ gen nào** của ba năm đó (0 trên 295), trong khi cột dự đoán chính thức của
   NARMS vẫn ghi S cho 31 bộ gen. Tức STR không được đo hoặc không được báo từ 2020.

## A9. Số mẫu liền nhau (hậu nghiệm)
- Khoá: tiền tố năm và số thứ tự trong `Specimen ID`.
- Hai tập: (i) bộ gen có ít nhất một ô FN trong sáu lớp; (ii) (i) hợp với bộ gen có ô FN của STR.
- Thống kê T = số bộ gen trong tập có một bộ gen khác trong tập cùng tiền tố năm và lệch số thứ tự
  không quá 2.
- Phân bố không: hoán vị nhãn "thuộc tập" giữa các bộ gen của cohort **trong cùng tiền tố năm**,
  20.000 lần. p = tỉ lệ lần hoán vị có T không nhỏ hơn T quan sát.
- Làm y hệt cho bộ gen có ô FP (đối chứng: nếu số mẫu liền nhau là chuyện chung của mọi bất đồng thì
  FP cũng phải dồn).
- Với mỗi cặp liền nhau: khoảng cách Hamming giữa hai bộ gen, có cùng cụm K150 không, hai kiểu hình.
  Cùng một chủng nếu khoảng cách không quá 10.
- Cách đọc, viết trước khi tính: mất nguyên tố là chuyện của từng chủng nên không có lý do dồn theo
  số mẫu, trừ khi các mẫu liền nhau là cùng một chủng. Nếu T có ý nghĩa **và** các cặp liền nhau là
  các chủng khác nhau thì đó là dấu vết của một sự kiện theo lô (xử lý, nuôi cấy lẫn, gán kết quả).

## A10. Kiểu hình có tồn tại ở bộ gen khớp không (hậu nghiệm)
- Tập kháng sáu lớp của mỗi bộ gen (bỏ STR, Nal, Cip để khỏi nhiễu).
- Với mỗi bộ gen FN2+: số bộ gen khớp có đúng tập kháng đó, tính toàn cohort và trong cùng cụm K150.
- Tỉ lệ nền: với mỗi bộ gen của Q (khớp, kháng từ hai lớp), bỏ nó ra rồi hỏi có bộ gen khớp nào khác
  cùng tập kháng **trong cùng cụm** không. Nhị thức một phía: xác suất thấy không nhiều hơn số FN2+
  có bạn cùng cụm, nếu FN2+ được rút từ cùng quần thể với Q.
- Giới hạn viết trước: chủng dễ mất plasmid có thể chính là chủng mồ côi (plasmid ở vật chủ lạ), nên
  phép này không loại hẳn mất nguyên tố.

## A11. Đối xứng bên trong nhóm hồi cứu (hậu nghiệm)
Nhị thức hai phía trên (số bộ gen có FN, số bộ gen có FP) và trên (FN2+, FP2+), chỉ trong 416 bộ gen
hồi cứu. Đây là phép phân tầng làm sau khi thấy A6, nên **không thay** cho phán xử của A2.

## A12. Ô FP là gì (mô tả)
Liệt kê gene của từng ô FP theo lớp, xem có phải gene cassette của integron (`aac(3)-VIa`,
`ant(2'')-Ia`, `dfrA`) hay không.

## A13. STR chỉ trên các năm có đo (đính chính)
- Tính lại bảng của deck 53 (bắt đúng 124, bỏ sót 29, báo nhầm 38) chỉ trên 2015 tới 2019.
- Tỉ lệ kháng theo tổ hợp gene STR, chỉ trên 2015 tới 2019.
- Hệ quả phải ghi thành đính chính: mọi con số STR nội bộ có dùng 2020 tới 2022 (deck 53 slide 9,
  `SUMMARY_20261129_VI.md` mục 3, chốt trước của `gr1_str_20261129`, và mô hình hồi quy logistic
  trên 71 allele cho STR) đều đã coi 295 bộ gen không đo là nhạy.

## A14. Luật theo thời kỳ (mô tả, hệ quả thực hành)
Tỉ lệ bỏ sót của luật tra gene cho từng thuốc, tách 2015 tới 2016 (hồi cứu) và 2017 tới 2022, theo
cả hai cách đọc nhãn (chỉ R; gộp I vào R như tệp nhãn của bài báo).

---

# Bổ sung lần hai, viết sau khi đã xem A9 tới A14

Đã thấy: A9 có ý nghĩa (9 trong 20 bộ gen FN nằm sát một bộ gen FN khác, kỳ vọng 1,1, p 0,00005;
FP và FN riêng của STR thì không). Tám cặp liền nhau, không cặp nào trong vòng 10 gene. Nhưng em
nhận ra ngưỡng 10 gene quá chặt: chỉ 2 phần trăm bộ gen của cohort có hàng xóm trong vòng 10 gene,
nên hai chủng cùng ổ dịch vẫn có thể cách nhau vài chục gene vì nhiễu lắp ráp. Ba cặp (0169 với 0171,
0361 với 0362, 2416 với 2417) nằm ở phân vị 0,6 tới 2,5 của khoảng cách cặp trong cụm 90, tức họ hàng
gần. Ngay trước chuỗi 2016AM-2416, 2417 là 2016AM-2415: kháng A, **mang `blaTEM-1B`, giải trình tự
ngay**; trước chuỗi 2015AM-0169 tới 0171 là 2015AM-0168: kháng ST, mang `aph(3'')-Ib`, `aph(6)-Id`,
`tet(A)`. Cả hai là chủng khác hẳn với các bộ gen FN đứng sau nó.

Vì vậy câu "các cặp liền nhau là các chủng khác nhau" của A9 phải sửa thành: 3 trong 8 cặp là họ hàng
gần, 5 cặp là chủng khác nhau. Em **không** đổi ngưỡng 10 gene trong mã; em báo thêm phân vị.

## A15. Độ nhạy của A3 với tập tham chiếu (hậu nghiệm)
Lo ngại: Q bị hai nguyên tố ổn định chi phối (`blaCMY-2` ở cụm 105, `blaCARB-2` ở cụm 75). Nếu thứ bị
mất là plasmid nhỏ thì tập tham chiếu đúng phải là các bộ gen mang gene **ngoài** hai nguyên tố đó.
- Q2 = bộ gen khớp, kháng ít nhất một lớp, không mang `blaCMY-2` và không mang `blaCARB-2`.
- Tập đích: 17 bộ gen FN sáu lớp có `No determinants detected`.
- Cùng phép hỗn hợp, cùng đối chứng, cùng quy tắc đọc như A3.

## A16. Nếu là mất plasmid thì tỉ lệ mất phải là bao nhiêu (hậu nghiệm, mô tả)
Theo thời kỳ và theo cụm (90 và 98 so với 75 và 105 so với còn lại): số bộ gen kháng ít nhất một lớp
có gene, và số bộ gen kháng mà trống. Tỉ lệ trống trong số kháng là "tỉ lệ mất" mà giả thuyết mất
plasmid phải chấp nhận.

## A14 sửa định nghĩa
Hàng "chỉ R" của AUG phải dùng `^blaCMY` (kháng), không dùng `^blaCMY|^blaCARB` (mức I), và hàng
"chỉ R" của FOX báo nhầm 4 ô là 4 bộ gen mang `blaCMY-2` có FOX bằng 16. Chỉ dùng cột bỏ sót của
bảng A14; cột báo nhầm của AUG ở lần chạy đầu là do định nghĩa, không phải kết quả.
