# Đêm thứ năm mươi (07/01/2027): ở cohort nội bộ, ô bỏ sót trống allele không đứng cạnh ô báo nhầm bù cho nó

Chốt trước: `PREREGISTRATION_GK.md` (tạo lúc 20:23:16, dữ liệu đã có trên máy nhưng chưa từng được xếp cạnh nhau). **2 dự đoán, 2 phép thử thật, 2 sai.**

## Kết quả

Không bộ gen nào trong 16 bộ gen trống allele bị bỏ sót có một bộ gen báo nhầm của cohort (7 bộ gen, 11 ô) cùng năm, cách không quá hai số mẫu, mà ô báo
nhầm trùng thuốc với ô bỏ sót. Quan sát 0, kỳ vọng hoán vị 0,041: **GK1 và GK2 trượt**. Phép thử có lực yếu (kỳ vọng rất nhỏ), nhưng kết luận rõ: các ô
bỏ sót nội bộ không phải là nửa còn lại của một cặp đổi bộ gen giữa hai bộ gen đều có trong cohort. Điều này khớp với các phát hiện cũ: bộ gen trống allele
nội bộ giống chủng nhạy ở cùng dự án (C15), còn bộ gen báo nhầm nội bộ phần lớn mang gene dưới một bản sao (C22), tức hai hiện tượng khác nhau.

| Mã | Dự đoán | Tin | Kết quả |
|---|---|---|---|
| GK1 | Có ít nhất một cặp bù | 15 | **Trượt**: 0 |
| GK2 | Vượt kỳ vọng hoán vị | 12 | **Trượt**: 0 so với 0,041 |

## Ý nghĩa

Nếu canh cấy đem giải trình tự của các ô bỏ sót nội bộ là chủng khác, chủng ấy không phải là một bộ gen khác của cohort đứng cạnh nó với gene bị thiếu; nó
là một chủng nhạy mà bản ghi kháng sinh đồ của nó (nếu có) không nằm cạnh. Bằng chứng nội bộ vẫn dựa vào dòng, lô, chuỗi số mẫu và mẫu cạnh nhau có kiểu
gene khớp kiểu hình (C15 tới C18).

## Tính lại độc lập

`code/gr1_catalog/verify.py` (khối của đêm này đã chèn vào) chạy **1.099 phép kiểm** và in `TAT CA KHOP` (`verify_console.txt`).

## Đính chính sau phép soát lần tám

Câu "các ô bỏ sót nội bộ không phải là nửa còn lại của một cặp đổi bộ gen giữa hai bộ gen đều có trong cohort" là đúng; nhưng câu ở mục Ý nghĩa ("chủng
ấy không phải là một bộ gen khác của cohort đứng cạnh nó") chỉ được đọc trong phạm vi phép thử: hai số mẫu mỗi phía, và chỉ với bộ gen báo nhầm cùng thuốc.
Phép thử không loại trừ các bộ gen cohort ở xa hơn, hay các bộ gen cohort không có ô báo nhầm.

