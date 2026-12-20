# Chốt trước, đợt DS: một cờ báo "ô này không đáng tin" dựng từ sinh đôi (11/12/2026, đêm thứ hai mươi tư)

## Chuyện gì đang treo

Đợt DO và DP vừa cho thấy phần sai còn lại của luật dồn vào những ô mà một bộ gen **giống hệt** lại mang nhãn khác. Nếu vậy thì có một thứ dùng được: một
**cờ chất lượng nhãn**. Khi một bộ gen mới có kết quả kháng sinh đồ, tra xem trong kho đã có bộ gen cùng serovar và cùng tập allele mà nhãn khác chưa; nếu
có thì đánh dấu ô ấy để đo lại. Đây là một quy trình hậu kiểm, **không** phải phép dự đoán, vì nó cần chính nhãn của ô ấy.

## Những gì em đã biết trước khi chạy

- Đợt DO: tỉ lệ lệch theo cặp, gộp bảy thuốc, ngoài cohort 0,00987; chỉ tính bộ gen mang ít nhất một allele thì 0,00357.
- Đợt DP: ngoài cohort, 44 trên 54 ca luật bỏ sót có sinh đôi lệch nhãn (0,8148); chỉ tính bộ gen mang allele thì 19 trên 29 (0,6552).
- Em **chưa** đếm cờ ấy bắt bao nhiêu phần trăm tổng số ô, cũng chưa xem nó có bắt được báo nhầm không.

## Định nghĩa, chốt trước khi chạy

- "Ô" là một cặp (bộ gen, thuốc) có nhãn, bảy thuốc chính.
- Cờ bật khi bộ gen ấy thuộc một nhóm sinh đôi (cùng serovar, cùng đúng tập allele) có ít nhất một bộ gen khác **cùng thuốc ấy** mang nhãn khác.
- Đo trên cohort ngoài, và riêng cohort nội bộ: tỉ lệ ô bị bật cờ; tỉ lệ ca luật bỏ sót bị bật; tỉ lệ ca luật báo nhầm bị bật; và độ chính xác của cờ, tức
  tỉ lệ ô sai của luật trong số ô bị bật.

## Dự đoán, viết trước khi chạy

**DS1.** Cờ bật ở **dưới 25 phần trăm** tổng số ô của cohort ngoài. Tin chừng 65 phần trăm.

**DS2.** Cờ bắt được **ít nhất 70 phần trăm** số ca luật bỏ sót của cohort ngoài. Tin chừng 75 phần trăm.

**DS3.** Cờ bắt được **ít nhất 50 phần trăm** số ca luật báo nhầm của cohort ngoài. Tin chừng 55 phần trăm.

**DS4.** Độ chính xác của cờ **dưới 0,10**, tức phần lớn ô bị bật vẫn là ô đúng. Tin chừng 70 phần trăm.

## Luật đọc kết quả, chốt trước

- DS1 và DS2 đạt: đây là một quy trình hậu kiểm đáng giao, và báo cáo nên mô tả nó kèm cả bốn con số.
- DS1 trượt: cờ bật quá rộng để dùng được; phải nói thẳng và không giao.

## Không được nói

- Cờ cần nhãn của chính ô ấy, nên nó **không** phải phép dự đoán và không được so với mô hình học.
- Nhóm không mang allele nào là nhóm rất lớn và rất giống nhau chỉ vì cùng trống; mọi con số phải báo kèm bản chỉ tính bộ gen mang allele.
