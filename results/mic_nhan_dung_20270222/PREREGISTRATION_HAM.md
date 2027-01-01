# Chốt trước, đợt HAM: chạy lại HO, HS, HY với nhãn kháng đúng theo CLSI

Viết từ 21:02 đến 21:03 ngày 14/12/2026 (giờ máy; lệnh `date` chạy riêng lúc 21:02:25 và 21:03:35), TRƯỚC mọi lần khớp mô hình của đợt này. Tệp kết quả duy nhất có trước nó là phép đếm khả thi: `kha_thi_ham.txt`, giờ tệp 20:58:55, không khớp mô hình. Ba tệp chạy `ham_*.py` có giờ tệp 20:58 và chưa được chạy.

## Câu hỏi

Đợt HAH phát hiện nhãn kháng của dự án, `t >= log2(R)`, gọi một quan sát kiểm duyệt phải "> R/2" là không kháng, trong khi theo CLSI nó kháng. Đợt này chạy lại ba đợt lõi mà bản thảo dựa vào (HO, HS, HY), chỉ đổi nhãn kháng sang `nhan_khang(t, kind, rmin, "kiem_duyet")`, rồi đặt từng con số đầu bài cũ cạnh con số mới.

Mã: `code/gr2_mic/ham_ho.py`, `ham_hs.py`, `ham_hy.py`, sao chép nguyên văn `chay_ho.py`, `chay_hs.py`, `chay_hy.py`. `diff` chỉ cho thấy bốn chỗ khác: một dòng nhãn, một dòng import, thư mục ra mặc định và lời đầu tệp. Trọng số lớp vẫn tính lại từ nhãn trong từng tập con, đúng như bản gốc. Phép chấm dùng lại đúng các phép gộp của `cham_ho.py`, `cham_hs.py`, `cham_hy.py`, `hinh_bai2.py` và `hinh5_bai2.py`.

## Phép đếm khả thi (đã chạy, không khớp mô hình)

`ham_kha_thi.py` đếm trên đúng tập ô cũ của từng đợt. Tiêu chí chọn ô của cả ba đợt không phụ thuộc nhãn, nên tập ô của lần chạy lại trùng tập ô cũ. Nhãn cũ đếm lại khớp cột `n_khang` của tệp cũ ở 80 trên 80 ô (HO), 80 trên 80 (HS) và 51 trên 51 (HY).

| thuốc | bộ gen | kháng, nhãn cũ | kháng, nhãn đúng | phổ biến cũ | phổ biến đúng |
|---|---|---|---|---|---|
| sulfisoxazole | 1.564 | 0 | 227 | 0,0000 | 0,1451 |
| cefoxitin | 1.676 | 132 | 142 | 0,0788 | 0,0847 |
| năm thuốc nghiên cứu còn lại | | không đổi | không đổi | | |

- Không có bộ gen nào lật từ kháng sang không kháng. Cả 237 lần lật đều là kiểm duyệt phải ("> 256" ở sulfisoxazole, "> 16" ở cefoxitin).
- Tổng ca kháng trên tập ô: HO 631 thành 868, HS 631 thành 868, HY 589 thành 826.
- Sulfisoxazole có 6 trên 8 ô đủ 5 ca kháng. Anatum và Enteritidis mỗi ô 3 ca, nên đứng ngoài mọi tỉ lệ bỏ sót, đúng như quy tắc gốc.
- Cefoxitin đổi ở ba ô: Enteritidis 1 thành 2, Heidelberg 33 thành 35, Newport 30 thành 37. Số ô đủ 5 ca vẫn là 7.
- Sulfisoxazole có 227 ca kháng, vượt ngưỡng 20 ca mỗi thuốc. Vì vậy nó vào tập so trung bình của HS (`du`) và HY (`B`), từ 5 thuốc lên 6, và vào Hình 1 thành điểm thứ sáu.

**Tôi đã xem trước một thứ, và nói ra.** Trước khi viết các dự đoán, tôi đã xem lại các kết quả theo ô CŨ của sulfisoxazole và cefoxitin. Ở mọi nhánh cũ, số bộ gen sulfisoxazole không được gọi chắc nhạy trong mỗi ô gần như bằng đúng số ca kháng theo nhãn đúng: Heidelberg 77 và 77, Saintpaul 61 và 61, Newport 33 và 33, Kentucky 10 và 10, Infantis 29 và 28, Montevideo 16 và 12. Ngoài ra, đợt HAH đã đo pipeline khuyến nghị (gần với nhánh 11 của HY) trên nhãn đúng: sulfisoxazole bỏ sót 5 trên 227, cefoxitin 2 trên 142. Do đó các dự đoán về sulfisoxazole dưới đây không phải phép thử mù. Chúng là phép thử của lập luận "mô hình kiểm duyệt đã học vùng > 256 từ chính quan sát kiểm duyệt, nên đổi nhãn chỉ đổi mẫu số".

## Vì sao phần lớn con số sẽ dịch chuyển mà kết luận không đổi (lập luận, viết trước)

1. Mô hình của HO không dùng nhãn: `TT.fit` không trọng số. Nhánh 00 và 10 của HY, nhánh A và C của HS cũng vậy. Ở các nhánh này, mọi lời gọi giữ nguyên; nhãn chỉ đổi tử số và mẫu số của tỉ lệ bỏ sót.
2. Nhánh có trọng số lớp (HS B, E; HY 01, 11) đổi mô hình ở sulfisoxazole. Trọng số cũ là 0,5 cho mọi bộ gen, vì một lớp duy nhất cho `n/(2n)`. Trọng số mới khoảng 3,4 cho ca kháng và 0,58 cho ca không kháng. Chốt chặn của HS (nhánh D, E) trước đây tắt ở sulfisoxazole vì không có ca kháng; nay nó bật và sẽ lấy đi khoảng 5% lời gọi của ca không kháng.
3. Sulfisoxazole sẽ vào mọi tập so trung bình với tỉ lệ bỏ sót gần 0. Trung bình theo thuốc vì thế bị pha loãng khoảng 5/6; mọi tỉ lệ so sánh, như giá trên một đơn vị, giữ gần nguyên, trừ chỗ sulfisoxazole mất lời gọi mà không có ca bỏ sót nào để tránh. Đó là hiệu chuẩn gộp chéo dòng: sulfisoxazole mất 0,0358 lời gọi từ nhánh 00 sang 10. Giá trên đơn vị của hiệu chuẩn sẽ TĂNG.

## Con số đầu bài và giá trị cũ (đọc lại từ tệp cũ; bản thảo in như cột cuối)

| mã | con số | cũ | bản thảo in |
|---|---|---|---|
| HO.1 | độ phủ trung bình, vô dụng trung bình, tỉ lệ chắc nhạy (không phụ thuộc nhãn) | 0,9029; 0,101; 0,849 | như vậy |
| HO.2 | bậc thang Hình 1: phổ biến và bỏ sót theo thuốc | nal 0,0137 và 1,0; chlor 0,0394 và 0,5625; cefox 0,0788 và 0,0229; amox 0,0941 và 0,0139; gent 0,1527 và 0,0157 | như vậy |
| HO.3 | bỏ sót trung bình theo thuốc; gộp theo bộ gen; tỉ số hai số | 0,323; 0,103; 3,1 | 32,3%; 10,3%; "threefold" |
| HS.1 | bỏ sót trung bình A, B, C, D, E | 0,3230; 0,0390; 0,3230; 0,0852; 0,0297 | 0,323; 0,039; 0,085; 0,0297 |
| HS.2 | tỉ lệ chắc trung bình B và D (Hình 2 thêm A, E) | 0,8784; 0,8576 (A 0,8868; E 0,8560) | 0,878; 0,858 |
| HY.1 | độ phủ 00, 01, 10, 11 | 0,8433; 0,8421; 0,9170; 0,9192 | 0,843; 0,842; 0,917; 0,919 |
| HY.2 | bỏ sót 00, 01, 10, 11 | 0,3308; 0,0377; 0,1469; 0,0283 | 0,331; 0,038; 0,147; 0,028 |
| HY.3 | tỉ lệ chắc 00, 01, 10, 11 và phần mất | 0,9279; 0,9199; 0,8842; 0,8744; mất 0,0080, 0,0437, 0,0535 | 0,0080; 0,0437; 5,3 điểm |
| HY.4 | số mức 00, 01, 10, 11 | 2,1522; 2,2973; 2,6837; 2,9287 | 2,15 lên 2,68; 0,78 mức |
| HY.5 | tác động: DONG lên độ phủ; LOP chéo lên độ phủ; LOP lên bỏ sót; DONG chéo lên bỏ sót; tương tác | +0,0754; +0,0005; −0,2059; −0,0967; +0,1746 | như vậy |
| HY.6 | thuốc đạt danh nghĩa (độ phủ ≥ 0,90) 00 và 11; tỉ số bỏ sót 00/11 | 1/7 và 6/7; 11,7 | "one of seven to six of seven"; "twelvefold" |
| HY.7 | Hình 5A: giá 01 và 10; tỉ số bề rộng 01 và 10; tỉ số hai giá | 0,027; 0,237; 1,067; 1,247; 8,7 | như vậy |

Tập thuốc: HO.2 và HO.3 dùng thuốc có bỏ sót xác định, theo `hinh_bai2.hinh_1` và `cham_ho`. HS.1, HS.2 dùng tập `du` của `cham_hs`. HY.1 và HY.4 dùng tập `mp` (7 thuốc), HY.2 và HY.3 dùng tập `B`, đúng như `cham_hy`. HY.7 theo đúng công thức của `hinh5_bai2`, với giá = Δ tỉ lệ chắc / Δ bỏ sót trên tập `B` và tỉ số bề rộng = số mức trung bình trên tập `mp` chia cho nhánh 00.

## Dự đoán (mỗi cái một xác suất, chấm đạt hoặc trượt)

- **HAM1** (bậc thang Hình 1 giữ nguyên, sulfisoxazole thành điểm thứ sáu ăn khớp): bỏ sót theo thuốc của sulfisoxazole ở HO ≤ 0,05, VÀ mọi thuốc có phổ biến đúng ≥ 0,05 đều có bỏ sót < 0,10. **80%**.
- **HAM2** (cefoxitin ở HO): bỏ sót theo thuốc của cefoxitin TĂNG so với 0,0229 và vẫn < 0,10. Số ca bỏ sót không thể giảm vì lời gọi của HO không đổi; tỉ lệ tăng khi và chỉ khi ít nhất một trong 9 ca "> 16" mới (ở các ô đủ 5 ca) bị gọi chắc nhạy. **60%**.
- **HAM3** (HO.3): bỏ sót trung bình theo thuốc rơi vào [0,25; 0,30], VÀ số gộp theo bộ gen rơi vào [0,06; 0,09], VÀ số thứ nhất vẫn ≥ 2 lần số thứ hai. **80%**.
- **HAM4** (HO.1 và năm thuốc cũ không đổi nhãn): độ phủ trung bình, vô dụng trung bình và tỉ lệ chắc nhạy không đổi ở bốn chữ số; bỏ sót của nal, chlor, amox, gent không đổi ở bốn chữ số. **95%**. Rủi ro duy nhất là phép khớp không tái lập được.
- **HAM5** (HS.1): cả bốn trung bình A, B, D, E đều GIẢM, vì sulfisoxazole vào tập `du` với bỏ sót gần 0. Thứ tự E < B < D < A vẫn giữ. **75%**.
- **HAM6** (HS.2, kết luận "trọng số rẻ hơn chốt chặn"): tỉ lệ chắc của B vẫn cao hơn của D, VÀ khoảng cách (B − D) RỘNG RA so với 0,0208, vì chốt chặn nay bật ở sulfisoxazole còn trọng số thì không lấy đi lời gọi tương ứng. **70%**.
- **HAM7** (HY.1): độ phủ của 00 và 10 không đổi ở bốn chữ số; của 01 và 11 nằm trong 0,005 quanh giá trị cũ. Rủi ro: lọc suy biến (`chac < 0,5`) bỏ thêm ô Newport của sulfisoxazole, nơi tỉ lệ chắc cũ là 0,5147. **75%**.
- **HAM8** (HY.2): cả bốn trung bình bỏ sót đều GIẢM. 00 vào [0,26; 0,30], 01 vào [0,025; 0,040], 10 vào [0,11; 0,14], 11 vào [0,018; 0,030]. **70%**.
- **HAM9** (tách bạch một phía của HY): chấm lại HY1 và HY4 trên nhãn đúng, cả hai vẫn ĐẠT. **90%**.
- **HAM10** (HY6, nhánh 11 tốt nhất ở cả hai kết cục): vẫn ĐẠT. Mép độ phủ của 11 hơn 10 chỉ 0,0022, nên đây là dự đoán mong manh nhất. **65%**.
- **HAM11** (dưới cộng tính và tác động chéo của hiệu chuẩn lên bỏ sót): tương tác vẫn > 0,10; tác động chéo DONG lên bỏ sót vẫn âm; HY3 và HY5 vẫn TRƯỢT. **80%**.
- **HAM12** (Hình 5A, điểm trọng số lớp): giá 01 vào [0,020; 0,040] VÀ tỉ số bề rộng 01 cách 1,067 không quá 0,010. **60%**.
- **HAM13** (Hình 5A, điểm gộp chéo dòng cộng trọng số): giá 10 TĂNG vào [0,26; 0,31] VÀ tỉ số bề rộng 10 vẫn là 1,247 ở ba chữ số. **70%**.
- **HAM14** (tỉ số hai giá, "8.7 times cheaper"): tỉ số giá 10 / giá 01 TĂNG trên 8,7. **55%**. Kèm phần ít rủi ro hơn: tỉ số vẫn ≥ 5. **90%**, chấm riêng là **HAM14b**.
- **HAM15** (HY.6): số thuốc đạt danh nghĩa vẫn 1/7 ở 00 và 6/7 ở 11. **80%**.
- **HAM16** (không kết luận nào của bản thảo lật): không kết luận nào trong K1 đến K10 dưới đây lật. **70%**.

Dự báo số trượt: 0,20 + 0,40 + 0,20 + 0,05 + 0,25 + 0,30 + 0,25 + 0,30 + 0,10 + 0,35 + 0,20 + 0,40 + 0,30 + 0,45 + 0,10 + 0,20 + 0,30 = **4,35** trên 17 phép thử.

## Kết luận của bản thảo và quy tắc "lật" (viết trước)

- **K1**, bậc thang Hình 1: lật nếu một thuốc có phổ biến đúng ≥ 0,05 bỏ sót ≥ 0,10, hoặc nal và chlor không còn là hai thuốc bỏ sót nhiều nhất.
- **K2**, cách gộp che thất bại: lật nếu trung bình theo thuốc < 2 lần số gộp theo bộ gen.
- **K3**, trọng số lớp hơn chốt chặn ở bỏ sót (HS): lật nếu B ≥ D.
- **K4**, trọng số lớp rẻ hơn chốt chặn (HS): lật nếu tỉ lệ chắc của B ≤ của D.
- **K5**, hai cách cùng nhau tốt nhất (HS): lật nếu E không phải bỏ sót thấp nhất trong A đến E.
- **K6**, tách bạch một phía (HY): lật nếu HY1 hoặc HY4 trượt.
- **K7**, mục tiêu rẻ hơn hiệu chuẩn nhiều lần: lật nếu giá 10 / giá 01 < 3.
- **K8**, dưới cộng tính: lật nếu tương tác ≤ 0.
- **K9**, ô 11 tốt nhất ở cả hai kết cục: lật nếu HY6 trượt.
- **K10**, cả hai sửa chữa đáng làm: lật nếu bỏ sót 00/11 < 5 lần, hoặc phần lời gọi mất (00 − 11) > 0,10.

## Quy tắc rỗng

- Một đợt chạy lại không xong trước 23:00 thì mọi dự đoán dựa vào nó là `khong_phai_phep_thu`, và bản tóm tắt nói rõ phần nào chưa làm. Thứ tự ưu tiên: HY, rồi HS, rồi HO.
- Một con số mà phép gộp gốc không tính được trên nhãn đúng (NaN) thì dự đoán về nó là `khong_phai_phep_thu`.
- Nếu lọc suy biến của HY loại sulfisoxazole khỏi tập `B`, các dự đoán vẫn chấm như đã viết, trên đúng tập mà phép gộp gốc trả ra, và bản tóm tắt ghi điều đó.

## Quy tắc đọc

- **Đ1, tái lập**: ở các thuốc không đổi nhãn (mọi thuốc trừ cefoxitin và sulfisoxazole), mọi cột theo ô của lần chạy lại phải bằng tệp cũ, sai khác ≤ 1e-9. Nếu không, lần chạy lại không phải phép đổi nhãn thuần. Khi đó tôi báo sai khác lớn nhất làm sàn nhiễu, và đọc mọi thay đổi đầu bài nhỏ hơn sàn ấy là nhiễu.
- **Đ2, phần không phụ thuộc nhãn**: ở HO, mọi cột không dùng nhãn (`phu`, `vo_dung`, `phu_chuan`, `U_tb`, `ti_chac_nhay`, `sai_chac_nhay`, `n_chac_nhay`) phải giống hệt ở cả 80 ô, kể cả cefoxitin và sulfisoxazole. Ở HY, các cột không phải bỏ sót của nhánh 00 và 10 phải giống hệt ở cả 51 ô. Ở HS, phải giống hệt `phu_A`, `phu_C`, `phu_D`, `vo_dung_A`, `vo_dung_C`, `vo_dung_D`, `ti_chac_A`, `ti_chac_C`.
- **Đ3, phép gộp**: tính lại số cũ từ tệp theo ô cũ bằng phép gộp của tôi, rồi so với số bản thảo in, ở đúng độ chính xác bản thảo in. Lệch thì phép gộp của tôi sai và phải sửa trước khi đọc số mới.
- **Đ4, "dịch chuyển"**: một con số đầu bài "dịch chuyển" khi giá trị làm tròn tới độ chính xác bản thảo in bị đổi. Một kết luận "lật" theo đúng quy tắc K ở trên.
- **Đ5**: với mỗi con số dịch chuyển, bản tóm tắt nói nó dịch chuyển vì pha loãng (sulfisoxazole vào tập), vì mẫu số cefoxitin, hay vì mô hình có trọng số đổi.
- **Đ6**: các so sánh với hai điểm Hình 5A không chạy lại (gradient boosting 0,053, relaxed proportional odds 0,677) là so sánh trộn nhãn. Chúng vẫn được báo, nhưng ghi rõ là trộn.
