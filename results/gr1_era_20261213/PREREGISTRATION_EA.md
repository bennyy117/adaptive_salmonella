# Chốt trước, đợt EA: bộ gen luật bỏ sót có ngắn hơn chính sinh đôi của nó không (13/12/2026, đêm thứ hai mươi sáu)

## Chuyện gì đang treo

Đợt A11 (20/11) đã đo: 12 bộ gen Typhimurium kháng AMP mà trống gene có bản lắp ráp nằm ở **phía nhạy**, ngắn hơn nhóm kháng có gene 131 kb, nên bản lắp
ráp của chúng **không chứa** đoạn DNA mà bộ gen kháng khác có. Đêm thứ hai mươi tư thêm một mảnh khác: 81,5 phần trăm ca luật bỏ sót có một bộ gen **giống
hệt** mang nhãn ngược lại. Hai mảnh ấy chưa được ghép. Nếu ca bỏ sót ngắn hơn **chính sinh đôi của nó** thì đó là chuyện mất DNA; nếu dài bằng sinh đôi thì
đó là chuyện nhãn hoặc chuyện mẫu không khớp.

## Những gì em đã biết trước khi chạy

- Thông số lắp ráp có đủ cho **cả 1.167** bộ gen nội bộ (`a11_internal_meta.csv`: độ dài, số contig, N50). Cohort ngoài **không có**, nên đêm nay chỉ chạy
  nội bộ.
- 38 ô luật bỏ sót nội bộ nằm ở **21** bộ gen; 11 ô báo nhầm nằm ở **7** bộ gen; hai nhóm không giao nhau.
- Kết luận của A11 ở trên. Em **chưa** so bộ gen nào với sinh đôi của chính nó.

## Định nghĩa, chốt trước khi chạy

- Nhóm sinh đôi như đợt DO: cùng serovar (nội bộ chỉ Typhimurium) và cùng **đúng** tập allele, bỏ `mdsA`, `mdsB`.
- Với mỗi bộ gen trong 21 bộ gen bị bỏ sót, lấy **trung vị** của nhóm sinh đôi (bỏ chính nó) cho ba thông số, rồi tính hiệu (bộ gen trừ trung vị nhóm).
- Phép thử: Wilcoxon dấu hạng một phía trên hiệu độ dài, giả thuyết đối là **ngắn hơn**.

## Dự đoán, viết trước khi chạy

**EA1.** Trung vị hiệu độ dài là **số âm**, tức bộ gen bị bỏ sót ngắn hơn sinh đôi của nó. Tin chừng 65 phần trăm.

**EA2.** Wilcoxon một phía cho **p dưới 0,05**. Tin chừng 50 phần trăm.

**EA3.** Trung vị hiệu số contig là **số âm**, tức ít contig hơn sinh đôi (đúng chiều A11 thấy ở nhóm D). Tin chừng 55 phần trăm.

**EA4.** **Ít nhất 15** trong 21 bộ gen có nhóm sinh đôi gồm từ hai bộ gen khác trở lên, tức phép thử hỏi được. Tin chừng 70 phần trăm.

## Luật đọc kết quả, chốt trước

- EA1 và EA2 đạt: ca luật bỏ sót thật sự thiếu DNA so với chính sinh đôi của nó, nên "bậc đầu vào kế tiếp" là **lắp ráp hoặc dữ liệu đọc thô**, và điều
  treo số 26 đóng được.
- EA1 trượt: ca bỏ sót dài bằng sinh đôi, nên chuyện không nằm ở DNA bị mất mà ở nhãn hoặc ở chuyện mẫu đo không phải mẫu giải trình tự; điều treo số 26
  phải nói rằng **không có** bậc đầu vào nào trong dữ liệu này chữa được.

## Không được nói

- 21 bộ gen là ít; mọi p ở đây phải báo kèm số ca.
- Thông số lắp ráp của NCBI không phải phép đo trực tiếp chuyện mất plasmid; nó chỉ nói bản lắp ráp ngắn hơn.
