# Đêm thứ hai mươi tư: phần sai còn lại của bảng tra là chỗ nhãn không lặp lại được

Sáu đợt chốt trước trong `results/gr1_era_20261211/PREREGISTRATION_*.md` (DO, DP, DQ, DR, DS, DT), tất cả viết trước khi chạy lượt nào. **24 dự đoán, 8 sai**;
độ tin trung bình 65,8 phần trăm dự báo 8,2 lần trượt, em trượt 8.

Đêm qua đợt DM chốt rằng bảng tra là **trần** của cách tiếp cận 30 họ gene. Đêm nay hỏi tiếp hai câu: phần sai còn lại của chính bảng tra là gì, và bậc đầu
vào kế tiếp (mức allele) có vượt được trần không.

## Chỗ đã có đáp án trên đĩa, nên em không hỏi lại

**Đợt O ngày 08/12** (`gr1_catalog_20261208/ADDENDUM_O_allele.md`) đã đẩy lên mức allele và trả lời: trong 30 họ chỉ còn **một** cặp (thuốc, họ) mà các
allele bên trong khác nhau có ý nghĩa (`aac` cho gentamicin); và mô hình học trên ma trận allele, giao thức giữ lại một serovar, gộp mọi ô chỉ hơn luật
−0,0039 AP, khoảng −0,0235 tới +0,0147. **Đợt AZ đêm thứ tám** đo sàn lệch nhãn 0,0033 từ 131 cặp BioSample có hai khóa. Em không chốt lại những câu ấy.

## Đợt DO: hai bộ gen giống hệt nhau mà nhãn khác nhau, chừng một phần trăm

"Sinh đôi" là hai bộ gen cùng serovar và cùng **đúng** tập allele (bỏ `mdsA`, `mdsB` vì có ở mọi bộ gen). Đếm theo cặp, bảy thuốc chính.

| tỉ lệ cặp lệch nhãn | giữ cả nhóm trống allele | chỉ bộ gen mang ít nhất một allele |
|---|---|---|
| cohort ngoài | **0,00987** | 0,00357 |
| cohort nội bộ | **0,01021** | 0,00354 |
| sàn của đợt AZ | 0,0033 | |

- **DO1 và DO2 đạt:** tỉ lệ lệch cao gấp ba sàn 0,0033 của đợt AZ, nhưng vẫn dưới 0,10. Sàn AZ là **sàn dưới**, không phải mức nhiễu thật.
- **DO3 trượt, và trượt theo chiều đáng chú ý:** bỏ nhóm trống allele ra thì tỉ lệ lệch **giảm** xuống 0,0035, tức đúng bằng sàn AZ. Trong nhóm **có mang
  gene**, kiểu gen giống hệt thì nhãn giống hệt, ở mức nhiễu kỹ thuật. Toàn bộ chỗ lệch nằm ở nhóm **không mang gene nào**.
- **DO4 trượt:** cohort nội bộ không thấp hơn cohort ngoài (0,01021 so với 0,00987).

## Đợt DP: ca luật bỏ sót dồn đúng vào chỗ có sinh đôi lệch nhãn

| ngoài cohort | bỏ sót có sinh đôi lệch | bỏ sót không | tỉ số chênh | Fisher p |
|---|---|---|---|---|
| mọi bộ gen | 44 | 10 | **16,1** | 1,07e−20 |
| chỉ bộ gen mang allele | 19 | 10 | **28,6** | dưới 1e−4 |

- **Cả bốn dự đoán đạt.** 81,5 phần trăm ca luật bỏ sót ngoài cohort có một sinh đôi lệch nhãn; nội bộ tỉ số chênh 4,6.
- **Một hạn chế em phải tự ghi:** với nhóm **không mang allele nào**, "có sinh đôi lệch nhãn" gần như là cách nói khác của "luật bỏ sót", nên phép thử như
  đã chốt là **gần tự đúng**. Bản hạn chế, chỉ tính bộ gen mang ít nhất một allele, mới là bản có nội dung: ở đó tỉ số chênh vẫn **28,6** và 19 trên 29 ca
  bỏ sót có sinh đôi lệch nhãn, trong khi tỉ lệ lệch nền của nhóm ấy chỉ 0,0036.

## Đợt DS: một cờ hậu kiểm dùng được

Cờ bật khi bộ gen thuộc nhóm sinh đôi có ít nhất một bộ gen khác mang nhãn **khác** cho cùng thuốc. Nó cần nhãn của chính ô ấy, nên là **hậu kiểm**, không
phải dự đoán.

| ngoài cohort | tỉ lệ ô bị bật | bắt được ca bỏ sót | bắt được ca báo nhầm | độ chính xác |
|---|---|---|---|---|
| mọi bộ gen | 0,2169 | **0,8148** | 0,1667 | 0,0199 |
| chỉ bộ gen mang allele | **0,0644** | 0,6552 | 0,1667 | 0,0529 |

- **DS1, DS2, DS4 đạt. DS3 trượt:** cờ chỉ bắt được 16,7 phần trăm ca báo nhầm. Nó là cờ cho **bỏ sót**, không phải cho báo nhầm.
- Ở cohort nội bộ, bản không hạn chế bật tới 79,7 phần trăm số ô (vì chỉ một serovar và nhóm trống rất lớn), nên bản dùng được là bản hạn chế: bật 2,85
  phần trăm số ô và bắt 3 trên 5 ca bỏ sót.

## Đợt DT: bỏ các ô bị cờ ra thì bảng tra gần như không sai nữa

| bảy thuốc chính | số ô | ca kháng | luật bỏ sót | luật báo nhầm | tỉ lệ bỏ sót |
|---|---|---|---|---|---|
| nội bộ, trước khi lọc | 8.078 | 921 | 38 | 11 | 0,0413 |
| nội bộ, sau khi lọc | 1.638 | 859 | **2** | 5 | **0,0023** |
| ngoài cohort, trước | 12.071 | 2.143 | 54 | 48 | 0,0252 |
| ngoài cohort, sau | 9.453 | 2.021 | **10** | 40 | **0,0049** |

- **Cả bốn dự đoán đạt.** Lọc giữ lại 93,3 phần trăm số ca kháng nội bộ mà đưa bỏ sót từ 38 xuống **2**.
- Trên tập kiểm nội bộ, năm thuốc, ở ngân sách gọi kháng: trước khi lọc luật bỏ sót 5 và mô hình 5; **sau khi lọc cả hai bằng 0**.
- **Phải nói kèm:** lọc theo cờ là **chọn mẫu theo nhãn**, nên con số sau khi lọc không phải sai số thật trên quần thể, mà là sai số trên nhóm ô có nhãn
  lặp lại được.

## Đợt DQ: mức allele không vượt được trần

Lặp lại đúng giao thức của đợt DM, chỉ đổi đặc trưng từ 30 cột họ gene sang **42 cột allele** (allele có ở ít nhất 10 bộ gen trong 3.685 bộ gen).

| nhóm luật họ gọi âm | ca kháng ngoài cohort | diện tích ROC, mức họ (DM) | mức allele (DQ) | bắt được ở ngân sách |
|---|---|---|---|---|
| AMP | 11 | 0,440 | 0,419 | 0 |
| FIS | 11 | 0,614 | 0,500 | 0 |
| TET | 19 | 0,428 | 0,450 | 0 |
| gộp | 41 | 0,481 | **0,455** | **0 trên 41** |

- **DQ1 và DQ4 đạt. DQ2 và DQ3 trượt:** mức allele **thấp hơn** mức họ, và vẫn bắt được đúng con số không.
- Theo luật đọc đã chốt: điều treo số 26 phải nói hẹp lại, **bậc đầu vào kế tiếp không phải allele**.

## Đợt DR: GCN với nút allele cũng không hơn, và kém vững hơn

| trung bình năm thuốc | hạt 42 | hạt 7 | hạt 2026 | biên độ ba hạt |
|---|---|---|---|---|
| CX, nút họ gene | 0,9609 | 0,9611 | 0,9614 | **0,0005** |
| DR, nút allele | **0,9368** | 0,9616 | 0,9609 | **0,0248** |

- **DR3 đạt** (bỏ sót kỳ vọng 7 ở ngân sách của luật, trong mức 7 em chốt). **DR1, DR2, DR4 trượt.**
- Hai trên ba hạt cho đúng mức của nút họ gene; hạt 42 sập ở AXO (0,8750 so với 1,0000), kéo trung bình xuống 0,9368 và biên độ ba hạt lên 0,0248, tức gấp
  năm mươi lần biên độ của bản nút họ gene.
- Đọc cùng đợt DQ: tăng độ phân giải từ 30 họ lên 42 allele **không thêm gì** và làm mô hình kém vững hơn.
