# Đêm thứ bốn mươi hai (30/12/2026): phép xoay được xác nhận ở đọc thô và kháng sinh đồ, nhưng nó là một sự cố riêng, không phải cơ chế chung

Chốt trước: `PREREGISTRATION_GA_GB.md` (đợt GA, GB) và `PREREGISTRATION_GC.md` (đợt GC, viết thêm trước khi lấy kháng sinh đồ). **8 dự đoán, 8 phép
thử thật, 3 sai**; độ tin trung bình 58,8 phần trăm. Khai báo trước khi chấm: `KHAI_BAO_TRUOC_CHAM.md`.

## Kết quả chính, một đoạn

Bộ 13 lượt chạy bị xoay của đêm trước nay được xác nhận bằng hai đường độc lập với serovar. **Đọc thô** nộp lên ENA mang đúng bộ gen bị xoay: đọc của
hai lượt mang bộ gen IIIa khớp bộ gen tham chiếu LT2 chỉ 0,20, đọc của hai lượt mang bộ gen Heidelberg khớp 0,74 (GB1, GB2). **Kháng sinh đồ** đi theo
phép xoay: bản ghi 590.12894 (chủng N39849), mà kháng sinh đồ em chưa từng xem, kháng đúng sáu thuốc mà bộ gen ở lượt trước nó (blaCMY-2, sul2, tet(A)) giải thích, gồm
ampicillin, amoxicillin clavulanate, ceftriaxone, cefoxitin, sulfisoxazole, tetracycline, và nhạy chloramphenicol; trong khi bản ghi mà bộ gen ấy gắn
vào thì nhạy với mọi thuốc được thử (GC1). Ở mọi ô mà hai bản ghi liền nhau khác kiểu hình, kiểu gene của bộ gen khớp bản ghi kế tiếp 9 trên 9, khớp bản ghi của chính nó 0
(GC2). Nhưng ở 22 bản ghi lệch serovar khác, bộ gen khớp serovar ghi của lượt chạy liền kề **không hơn cơ hội**: 6 trên 22 so với kỳ vọng 4,42 (GA1,
GA2 trượt), trong khi mô hình cơ hội được hiệu chuẩn tốt ở 88 đối chứng (22 so với 17,71, GA4 đạt). Phép xoay là một sự cố riêng của một bộ mẫu.

## Từng dự đoán

| Mã | Dự đoán | Tin | Kết quả |
|---|---|---|---|
| GA1 | Ít nhất 40 phần trăm bản ghi lệch có bộ gen trùng serovar của láng giềng liền kề | 45 | **Trượt**: 6 trên 22 (27,3 phần trăm) |
| GA2 | Số khớp vượt kỳ vọng cơ hội, p dưới 0,05 | 55 | **Trượt**: 6 so với 4,42, p 0,24 |
| GA3 | 590.12643 có láng giềng liền kề ghi IIIa | 35 | **Trượt theo chữ**: láng giềng trước ghi `18:z4,z23:-`, quy tắc chuẩn hóa không nhận |
| GA4 | Mô hình cơ hội hiệu chuẩn ở đối chứng (0,7 tới 1,3 lần) | 55 | **Đạt**: 1,24 lần |
| GB1 | Đọc của hai lượt mang bộ gen IIIa khớp LT2 không quá 0,35 | 80 | **Đạt**: 0,199 và 0,198 |
| GB2 | Đọc của hai lượt mang bộ gen Heidelberg khớp LT2 ít nhất 0,60 | 75 | **Đạt**: 0,744 và 0,743 |
| GC1 | 590.12894 kháng AMP, TET, và AXO hoặc FOX | 50 | **Đạt**: kháng AMP, AUG, AXO, FOX, FIS, TET |
| GC2 | Kiểu gene bộ gen k khớp bản ghi k cộng 1 nhiều hơn bản ghi k ở ô khác nhau | 75 | **Đạt**: 9 so với 0 |

## Hai điều phải khai

- **Lỗi mã ở GC.** BV-BRC để trống trường kháng hay nhạy của bốn bản ghi ngoài cohort và chỉ ghi MIC. Lần chấm đầu, mã đọc ô trống thành "nhạy" nên
  chấm GC1 trượt (`part_gc_console_LOI_doc_o_trong.txt`, giữ lại). Em sửa mã để đọc MIC theo điểm gãy CLSI mà NARMS dùng, gộp mức trung gian vào kháng
  như chính sách của cohort ngoài; MIC của 590.12894 (AMP trên 32, AUG trên 32, AXO 16, FOX trên 32, FIS trên 256, TET trên 32) là kháng theo mọi bộ
  điểm gãy thường dùng, nên kết luận không phụ thuộc lựa chọn ấy.
- **Đã thấy trước một giá trị của GA3.** Khi đo tốc độ ENA, em in ra serovar `18:z4,z23:-` của lượt chạy ngay trước 590.12643, trước khi chấm. Em giữ
  nguyên quy tắc chuẩn hóa đã chốt, nên GA3 chấm trượt. `18:z4,z23:-` là serovar của phân loài IIIa, nên về sinh học láng giềng ấy là IIIa.

## Hậu nghiệm (`part_ga_hau_nghiem_console.txt`)

Tính `18:z4,z23:-` là IIIa: 7 trên 22 khớp, kỳ vọng 5,02, tỉ số 1,39, p 0,18. Dùng hai láng giềng mỗi phía: bản ghi lệch 11 trên 22 so với 7,74 (tỉ số
1,42, p 0,036), nhưng đối chứng cũng vượt (33 so với 25,80, tỉ số 1,28, p 0,013), tức lượt chạy liền nhau hay cùng serovar vì lô xếp theo nguồn mẫu.
Tỉ số của bản ghi lệch không lớn hơn hẳn đối chứng, nên theo quy tắc đọc đã chốt, em không coi xoay hay tráo là cơ chế chung của bản ghi lệch serovar.

## Điều không được nói

Đọc thô mang bộ gen bị xoay không cho biết đọc hay metadata đã lệch: nếu bảng metadata (serovar, kháng sinh đồ) trượt một hàng so với tên chủng, đọc mang
nhãn tên chủng vẫn "đúng" và chính metadata mới lệch. Chưa có xác nhận phòng thí nghiệm. GA không loại trừ tráo mẫu ở các bản ghi lệch khác; nó chỉ cho
thấy chúng không hay mang serovar của mẫu ngay cạnh.

## Ý nghĩa cho bài

C29 nay đứng trên ba đường: serovar (13 trên 13), đọc thô (GB), và kháng sinh đồ (GC, 9 trên 9 ô, gồm một bản ghi chưa từng mở). Đồng thời bài phải nói
rõ giới hạn: phép xoay giải thích ba bộ gen có ô sai trong lô ấy, còn phần lớn bản ghi lệch serovar khác không theo kiểu láng giềng.

## Tính lại độc lập

`code/gr1_catalog/verify.py` (khối của đêm này đã chèn vào) chạy **1.075 phép kiểm** sau đêm thứ bốn mươi bốn và in `TAT CA KHOP`
(`results/trao_20270101/verify_console.txt`).
