# Chốt trước, đợt BX: chỗ lệch giữa hai phiên bản chú giải là phần mềm hay là lô (08/12/2026, đêm thứ mười sáu)

## Chuyện gì đang treo

Đợt BJ (đêm thứ mười một) thấy ở cohort ngoài, bộ gen chú giải bằng AMRFinderPlus 4.2.7 có ô sai nhiều hơn
bộ gen chú giải bằng 4.2.5 (0,1066 so với 0,0641, p 0,015), và mang thêm 0,892 allele mỗi bộ gen. Đợt ấy để
ngỏ: khác biệt theo phần mềm hay theo lô. Chỉ mục giữ một việc treo: chú giải lại toàn bộ bằng một phiên bản.

## Những gì em đã biết trước khi chạy

- Số liệu của đợt BJ ở trên; luật là danh mục máy mức allele (`av_bang_allele.csv`), mười sáu thuốc.
- 272 bộ gen 4.2.7 **không** phải lô Oceania (lô ấy là 4.2.5 hết, đợt AQ).
- **Thành phần serovar lệch nặng:** 272 bộ gen 4.2.7 gồm Kentucky 81, Heidelberg 76, Infantis 43, Anatum 21,
  Saintpaul 18, Newport 18, Montevideo 14, Enteritidis 1; còn 2.246 bộ 4.2.5 gồm Enteritidis 340, Newport 329,
  Anatum 328, Saintpaul 320, Infantis 288, Heidelberg 267, Montevideo 205, Kentucky 169.
- Em **chưa** tách theo serovar, chưa tách bỏ sót với báo nhầm theo phiên bản, chưa xem allele nào gây chênh.

## Định nghĩa, chốt trước khi chạy

- Bộ gen, nhãn, luật và "bộ gen có ô sai" (ít nhất một ô bỏ sót hoặc báo nhầm) y hệt `part_bj.py`.
- **Allele chỉ của 4.2.7:** allele có ở ít nhất một bộ gen 4.2.7 mà không có ở bộ gen 4.2.5 nào.
- **Phân tầng:** Mantel Haenszel theo serovar, chỉ các serovar có cả hai phiên bản.

## Dự đoán, viết trước khi chạy

**BX1.** Phân tầng theo serovar, tỉ số chênh "có ô sai" giữa 4.2.7 và 4.2.5 **vẫn từ 1,3 trở lên**. Tin chừng 40
phần trăm.

**BX2.** Trong các ô sai, tỉ phần báo nhầm **cao hơn** ở bộ gen 4.2.7. Tin chừng 65 phần trăm.

**BX3.** Bỏ các allele chỉ của 4.2.7 khỏi kiểu gen của bộ gen 4.2.7 thì xóa được **ít nhất một nửa** phần chênh
của tỉ lệ có ô sai (0,1066 xuống nhiều nhất 0,0854). Tin chừng 30 phần trăm.

**BX4.** Phân tầng theo serovar, bộ gen 4.2.7 vẫn mang **nhiều hơn ít nhất 0,5** allele mỗi bộ gen. Tin chừng 50
phần trăm.

## Luật đọc kết quả, chốt trước

- BX1 trượt: phần lớn chỗ chênh là thành phần serovar của lô, không phải phần mềm; việc chú giải lại vẫn nên
  làm cho sạch, nhưng không còn là lý do giải thích tỉ lệ sai.
- BX1 đạt và BX3 đạt: phiên bản mới gọi những allele mà bản cũ không biết, và chính chúng gây ô sai.
- BX1 đạt và BX3 trượt: chênh nằm ở allele cả hai bản đều biết, tức độ nhạy gọi khác nhau; phải chú giải lại.

## Phải báo dù kết quả thế nào

- Bảng theo serovar: số bộ gen, tỉ lệ có ô sai, số allele trung bình theo phiên bản.
- Các allele chỉ của 4.2.7 và chúng gây bao nhiêu ô sai.

## Không được nói

- Phiên bản đi cùng lô gửi, nên kể cả phân tầng theo serovar cũng không tách hẳn được phần mềm khỏi lô.
