# Chốt trước, đợt DA: mô hình họ gene có qua được serovar khác không (09/12/2026, đêm thứ hai mươi hai)

## Chuyện gì đang treo

Bảng tra không cần biết serovar: nó đọc gene rồi gọi. Mô hình thì học trên 816 bộ gen Typhimurium, nên nó có thể đã học thói đi kèm của riêng Typhimurium.
Cohort ngoài có 2.518 bộ gen, tám serovar, và cùng 30 cột họ gene, nên câu hỏi trả lời được thẳng mà không cần dựng lại đồ thị protein nào.

## Những gì em đã biết trước khi chạy

- Cohort ngoài: 2.518 bộ gen, Anatum 349, Newport 347, Heidelberg 343, Enteritidis 341, Saintpaul 338, Infantis 331, Kentucky 250, Montevideo 219.
- Nhãn ngoài trong `external_labels_lab_plus_mic_clsi.csv` là **nhãn đo**: hoặc MIC cắt theo CLSI, hoặc chữ S/R của một bản ghi "Laboratory Method";
  đợt kiểm toán AG đã xác nhận đây không phải dự đoán XGBoost (con số 75,9 phần trăm máy đoán là của bảng nhãn cũ `external_labels.csv`).
- Số ô có nhãn rất lệch giữa các thuốc: AMP 2.275, AXO 1.954, CHL 2.253, FOX 1.933, **AUG chỉ 430 và toàn là nhãn chữ**.
- **Một chỗ lệch chính sách nhãn phải nói trước:** nhãn nội bộ của GCN gộp trung gian vào kháng ở AUG, CHL, FOX (nhãn của bài báo), còn nhãn ngoài bỏ
  trung gian. AMP và AXO không lệch. Vì thế đầu đề đọc trên AMP và AXO; ba thuốc kia báo kèm chữ "lệch chính sách nhãn".

## Định nghĩa, chốt trước khi chạy

- Lấy đúng checkpoint của đợt CX hạt 42 (năm thuốc), áp vào ma trận họ gene của cohort ngoài, cùng 30 cột và đã kiểm trùng thứ tự cột.
- Đo mỗi thuốc: n, số ca kháng, diện tích ROC. Đo mỗi serovar: diện tích ROC khi serovar ấy có ít nhất 20 bộ gen có nhãn và có cả hai lớp.
- So với luật trên đúng những bộ gen ấy: bỏ sót của luật, và bỏ sót kỳ vọng của mô hình ở đúng ngân sách gọi kháng của luật, qua `fn_q`.

## Dự đoán, viết trước khi chạy

**DA1.** Trung bình năm thuốc của diện tích ROC ngoài cohort **ít nhất 0,90**. Tin chừng 50 phần trăm.

**DA2.** Ở ngân sách của luật, luật bỏ sót **ít hơn hẳn** mô hình, gộp qua năm thuốc. Tin chừng 70 phần trăm.

**DA3.** Trong các ô serovar đủ điều kiện, biên độ diện tích ROC (lớn nhất trừ nhỏ nhất) **ít nhất 0,10**. Tin chừng 60 phần trăm.

**DA4.** Diện tích ROC ngoài cohort thấp hơn tập kiểm nội bộ ở **ít nhất 4 trên 5** thuốc. Tin chừng 70 phần trăm.

**DA5.** Riêng AMP và AXO, hai thuốc không lệch chính sách nhãn, diện tích ROC ngoài cohort **ít nhất 0,90 ở cả hai**. Tin chừng 55 phần trăm.

## Luật đọc kết quả, chốt trước

- DA1 và DA5 đạt, DA2 đạt: nói rằng mô hình qua được serovar khác nhưng vẫn không hơn luật, nên lý lẽ chọn luật mạnh thêm.
- DA1 trượt: nói rằng mô hình không qua được serovar khác và không được trích con số nội bộ như con số triển khai.
- DA3 đạt: mọi con số cohort ngoài phải báo theo serovar, không gộp.

## Không được nói

- Nhãn chữ của AUG (430 ô) không ghi chuẩn và năm, nên không được dùng AUG làm bằng chứng chính (điều treo số 19).
- Đây là một cohort thứ hai, không phải một phép thử tiên lượng; không được gọi là "validation ngoài" trần.
