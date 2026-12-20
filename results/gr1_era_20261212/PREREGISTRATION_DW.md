# Chốt trước, đợt DW: cờ hậu kiểm tốn bao nhiêu lần đo lại cho mỗi ca lấy lại được (12/12/2026, đêm thứ hai mươi lăm)

## Chuyện gì đang treo

Đợt DS cho một cờ bắt 81,5 phần trăm ca luật bỏ sót với độ chính xác 0,0199. Nhưng thứ một phòng xét nghiệm cần biết là **giá**: mỗi ca lấy lại được thì
phải đo lại bao nhiêu ô. Không có con số ấy thì cờ không giao được.

## Những gì em đã biết trước khi chạy

- Ngoài cohort: cờ bật 2.618 trên 12.071 ô (0,2169), bắt 44 trên 54 ca bỏ sót và 8 trên 48 ca báo nhầm.
- Bản hạn chế (chỉ bộ gen có mang gene): bật 510 trên 7.915 ô, bắt 19 trên 29 ca bỏ sót.
- Em **chưa** tính giá, cũng chưa thử xếp hạng ô bị bật để đo lại trước phần nào.

## Định nghĩa, chốt trước khi chạy

- "Giá" là số ô phải đo lại chia số ô sai của luật bắt được (bỏ sót cộng báo nhầm), tính cho cả hai cohort và cả hai bản (mọi bộ gen, và chỉ bộ gen có
  mang gene).
- Xếp hạng trong nhóm bị bật: với mỗi ô bị bật, tính **tỉ lệ nhãn thiểu số trong nhóm sinh đôi của nó** (số bộ gen mang nhãn ít gặp hơn chia cỡ nhóm). Đo
  lại theo thứ tự tỉ lệ ấy từ nhỏ tới lớn, và vẽ xem đo lại 10, 25, 50 phần trăm số ô bị bật thì lấy lại được bao nhiêu phần trăm số ô sai.
- Mọi con số báo riêng cho hai cohort.

## Dự đoán, viết trước khi chạy

**DW1.** Giá ở cohort ngoài, bản mọi bộ gen, **trên 30 ô đo lại cho mỗi ô sai**. Tin chừng 65 phần trăm.

**DW2.** Bản hạn chế có giá **rẻ hơn** bản mọi bộ gen ở cả hai cohort. Tin chừng 75 phần trăm.

**DW3.** Xếp hạng theo tỉ lệ nhãn thiểu số, đo lại **25 phần trăm** số ô bị bật thì lấy lại được **ít nhất 50 phần trăm** số ô sai bắt được. Tin chừng 60
phần trăm.

**DW4.** Ở cohort nội bộ, bản mọi bộ gen có giá **đắt hơn** cohort ngoài. Tin chừng 70 phần trăm.

## Luật đọc kết quả, chốt trước

- DW3 đạt: giao cờ kèm cách xếp hạng, không giao cờ trần.
- DW1 đạt mà DW3 trượt: cờ quá đắt để chạy toàn bộ và không xếp hạng được; phải nói thẳng và chỉ giao bản hạn chế.

## Không được nói

- "Lấy lại được" ở đây nghĩa là ô ấy bị cờ bắt, **không** phải đo lại sẽ ra kết quả khác; dự án không có dữ liệu đo lại.
