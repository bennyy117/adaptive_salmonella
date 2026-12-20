# Đêm thứ hai mươi sáu: ca luật bỏ sót thiếu DNA so với chính sinh đôi của nó, và có một dấu hiệu không cần nhãn

Bốn đợt chốt trước trong `results/gr1_era_20261213/PREREGISTRATION_*.md` (EA, EB, EC, ED), tất cả viết trước khi chạy lượt nào. **16 dự đoán,
2 sai**; độ tin trung bình 61,6 phần trăm dự báo 6,2 lần trượt, em trượt 2.

Đêm thứ hai mươi tư cho thấy 81,5 phần trăm ca luật bỏ sót có một bộ gen **giống hệt** mang nhãn ngược lại. Đợt A11 ngày 20/11 thì cho thấy 12 bộ gen
Typhimurium kháng AMP mà trống gene có bản lắp ráp nằm ở **phía nhạy**. Hai mảnh ấy chưa được ghép, và đêm nay ghép.

## Đợt EA: ca bỏ sót ngắn hơn chính sinh đôi của nó

Với mỗi trong 21 bộ gen bị luật bỏ sót ở ít nhất một thuốc, so với **trung vị nhóm sinh đôi của chính nó** (cùng serovar, cùng đúng tập allele, bỏ nó ra).

| 20 bộ gen có nhóm sinh đôi đủ lớn | kết quả |
|---|---|
| trung vị hiệu độ dài lắp ráp | **âm 10.230 bp** |
| số bộ gen ngắn hơn sinh đôi | 16 trên 20 |
| Wilcoxon dấu hạng một phía | **p = 0,0148** |
| trung vị hiệu số contig | **âm 12,0** |
| số bộ gen ít contig hơn | 17 trên 20 |

- **Cả bốn dự đoán đạt.** Bản lắp ráp của ca bỏ sót ngắn hơn và **ít phân mảnh hơn** sinh đôi của nó.
- Phải nói kèm **độ lớn**: 10 kb là nhỏ, kém xa khoảng cách 131 kb mà đợt A11 thấy giữa nhóm kháng có gene và nhóm kháng trống gene. Và nhóm sinh đôi của
  một bộ gen trống gene cũng gồm toàn bộ gen trống gene, nên phép so này chặt hơn A11 nhưng hiệu nhỏ hơn.
- Hướng "ít contig hơn" đáng chú ý: nếu là lắp ráp hỏng thì phải **nhiều** contig hơn. Đây là bản lắp ráp sạch của một bộ gen thiếu đoạn DNA, không phải
  bản lắp ráp vỡ.

## Đợt EB: số contig là một dấu hiệu không cần nhãn, và nó mạnh hơn em đoán

Phân biệt 21 bộ gen bị bỏ sót với 1.108 bộ gen còn lại trong nhóm luật gọi âm, chỉ bằng thông số lắp ráp.

| diện tích ROC | thô | chuẩn hóa trong cụm k150 |
|---|---|---|
| độ dài lắp ráp | 0,584 | 0,651 |
| **số contig** | **0,761** | 0,753 |
| N50 | 0,712 | 0,727 |

- **EB1, EB2, EB3 đạt. EB4 trượt:** em đoán số contig dưới 0,60; nó đạt **0,761**, chiều "ít contig hơn thì dễ bị bỏ sót".

### Phần làm sau: loại hai cách đọc rẻ tiền

**Một,** nhóm luật gọi âm của một thuốc vẫn có thể mang gene của thuốc khác, nên số contig có thể chỉ đang đo chuyện "có mang yếu tố di động hay không".
Loại chỗ ấy ra thì tín hiệu **mạnh lên**: chỉ xét bộ gen **không mang allele nào**, diện tích ROC của số contig là **0,866** (16 ca bỏ sót trên 915 bộ
gen), trung vị 35 contig so với 49. Trong nhóm **có** mang allele thì chỉ 0,538.

**Hai,** có thể đó là dấu hiệu của lô giải trình tự: 15 trên 16 ca ấy nằm ở lô 2015 tới 2016, và lô ấy có trung vị 41 contig so với 56 của lô sau. Nhưng
tính **riêng trong từng năm** thì tín hiệu vẫn còn: 0,774 ở năm 2015 và 0,785 ở năm 2016. Vậy số contig không phải chỉ là dấu của lô.

## Đợt EC: gộp chín dấu hiệu không cần nhãn lại thì cũng chỉ bằng một dấu hiệu

Chín đặc trưng, tất cả tính được mà không cần nhãn nào: ba thông số lắp ráp, ba bản chuẩn hóa trong cụm k150, cỡ nhóm sinh đôi, cỡ cụm k150, và số allele
mang. Hồi quy L1, CV năm lớp lồng nhau, và một đối chứng hoán vị 200 lần.

| | kết quả |
|---|---|
| diện tích ROC, CV lồng nhau | **0,7510** |
| đối chứng hoán vị, trung vị | 0,4810 |
| đối chứng hoán vị, phân vị 95 | 0,6201 |
| đặc trưng tốt nhất một mình (đợt EB) | 0,7606 |
| bắt được ở ngân sách 5 phần trăm | 4 trên 21 |

- **EC2, EC3, EC4 đạt. EC1 trượt đúng một phần nghìn:** em chốt "dưới 0,75" và nó ra 0,7510.
- Tín hiệu là **thật**, cao hơn hẳn phân vị 95 của hoán vị, nhưng gộp chín đặc trưng **không** hơn được một mình số contig. Và ở ngân sách 5 phần trăm số
  bộ gen nó chỉ bắt được 4 trên 21 ca.
- Em ghi rõ EC chạy **sau khi** đã thấy EB, nên nó không phải phép thử độc lập với EB.

## Đợt ED: dấu hiệu không cần nhãn vẫn không thay được cờ hậu kiểm

Cùng ngân sách 48 ô đo lại ở cohort nội bộ:

| cách chọn 48 ô | ô sai của luật bắt được | bỏ sót | báo nhầm |
|---|---|---|---|
| (a) cờ hậu kiểm bản hạn chế | **9** | 3 | 6 |
| (b) xếp hạng theo mô hình không cần nhãn | 2 | 2 | 0 |
| (c) trộn, nửa mỗi bên | 3 | 3 | 0 |

- **Cả bốn dự đoán đạt.** Dấu hiệu không cần nhãn là thật nhưng ở cùng ngân sách nó bắt được 2 ô sai so với 9 của cờ hậu kiểm.
- Vậy dự án vẫn giao **đúng một thứ**: cờ hậu kiểm của đợt DS. Dấu hiệu lắp ráp chỉ nên dùng làm lời cảnh báo mềm trước khi đo, không thay thế.

## Phép tính lại độc lập

`code/gr1_catalog/verify.py` nay chạy **760 phép kiểm** và in `TAT CA KHOP`. Khối của đêm này tính lại đợt EA tới ED bằng đường khác: diện tích ROC
tính qua hạng thay cho sklearn, và hiệu với sinh đôi dựng lại từ bảng gốc. Console: `results/gr1_era_20261214/verify_console.txt`.
