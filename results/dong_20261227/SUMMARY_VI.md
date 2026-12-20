# Đêm thứ ba mươi chín (27/12/2026): ở cohort ngoài, bộ gen kháng mà không mang gene nằm giữa các chủng nhạy, đo trên toàn nhiễm sắc thể

Chốt trước: `PREREGISTRATION_FT.md`, viết xong trước khi tải bản lắp ráp nào. **3 dự đoán, 3 phép thử thật, 0 sai.**

## Kết quả chính, một đoạn

Đợt FN (đêm 35) chỉ có kiểu MLST để đo dòng ở cohort ngoài, và kết quả dựa chủ yếu vào hai bộ gen Newport. Đêm nay em tải bản lắp ráp của 456 bộ gen ở
sáu serovar từ BV-BRC và mô tả mỗi bộ gen bằng việc có hay không 200.000 k-mer của **nhiễm sắc thể** LT2, để plasmid kháng không làm lệch phép so.
Bốn trong sáu serovar tách được chủng kháng với chủng nhạy theo hàng xóm gần nhất (Anatum, Enteritidis, Newport, Saintpaul; ở Q trung vị 9 tới 10 trên 10
hàng xóm là Q, ở P chỉ 0 tới 2). Trong bốn serovar ấy, **8 trên 11 bộ gen Z nằm giữa các chủng nhạy**, và trên cả 13 bộ gen Z, số hàng xóm kháng trung bình
(4,08) thấp hơn nhóm Q rút khớp serovar ở cả 1.000 lần rút. Phát hiện A3 của cohort nội bộ nay có bản sao ở cohort ngoài với độ phân giải nhiễm sắc thể.

## Ba ngoại lệ, và điều chúng cho thấy (hậu nghiệm)

- **Anatum 590.15818** có 9 trên 10 hàng xóm là Q: bộ gen này giống chủng kháng.
- **Hai bộ gen "Saintpaul" (590.13676, 590.12900)** cách mọi bộ gen Saintpaul chừng 20 phần trăm k-mer, tức không phải Saintpaul. **590.12900 gần như
  trùng ba bộ gen Enteritidis nhạy** (121 trên 200.000 k-mer khác với bộ gần nhất). Đợt BD (đêm thứ chín) đã thấy mẫu đứng cạnh 590.12899 là Enteritidis
  mang đúng bốn gene của kiểu hình kháng của 590.12900. Vậy với bộ gen này, bản ghi nói Saintpaul kháng bốn thuốc, còn DNA đem giải trình tự là một
  Enteritidis nhạy: một ca nhầm mẫu cụ thể, ở mức serovar.
- **Bộ gen Z "Heidelberg" 590.12643** chỉ có 36.586 trên 200.000 k-mer của LT2, khớp với chuyện lượt đọc của nó không có đọc Salmonella nào (đợt FL); một
  bộ gen P "Heidelberg" khác (590.12896) gần như trùng nó. Hai bản ghi ghi Salmonella mà bộ gen không phải Salmonella enterica.
- **Tỉ lệ nền:** 14 trên 443 bộ gen Q và P cũng xa mọi bộ gen cùng serovar của bản ghi (khoảng 3 phần trăm), so với 2 trên 13 bộ gen Z (p một phía 0,07,
  hậu nghiệm). Bản ghi serovar không khớp bộ gen không hiếm trong dữ liệu công khai.

## Điều em phải khai

- Em tải 456 bản lắp ráp qua API công khai của BV-BRC và chỉ lưu hồ sơ k-mer, không lưu trình tự.
- Khoảng cách 590.12900 tới bộ gen Enteritidis gần nhất in ra 0,00061 theo phép nhân ma trận số thực 32 bit; đếm nguyên là 121 k-mer, tức 0,000605. Em ghi
  con số đếm nguyên.

## Tính lại độc lập

`code/gr1_catalog/verify.py` nay chạy **1.026 phép kiểm** (gồm khối của đêm 38 và 39) và in `TAT CA KHOP` (`verify_console.txt`).

## Đính chính sau đêm thứ bốn mươi và phép soát lần ba

Câu "mẫu đứng cạnh 590.12899 là Enteritidis mang đúng bốn gene" cần đọc theo bản ghi: 590.12899 **ghi** là Enteritidis, nhưng đêm thứ bốn mươi cho thấy
bộ gen của nó là Saintpaul. Hai bản ghi có vẻ đã tráo bộ gen cho nhau. Chữ "một ca nhầm mẫu cụ thể" là suy luận, chưa có xác nhận phòng thí nghiệm, và
590.12900 là một trong ba ngoại lệ của 8 trên 11, không nằm trong 8. Chữ cũ ở trên giữ nguyên như đã gửi.

## Đính chính đêm thứ bốn mươi mốt

590.12643 và 590.12896 (và 590.12897, 28901.8768) không phải "không phải *Salmonella*" mà là ***Salmonella* phân loài IIIa**, ST869. Bộ gen "Saintpaul"
590.12900 nằm trong một bộ 13 lượt chạy bị xoay một vị trí: bộ gen của nó là của chủng ở lượt kế tiếp, một Enteritidis (`lech_mot_20261229/SUMMARY_VI.md`).
