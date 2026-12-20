# Chốt trước, đợt EY (19/12/2026): bỏ từng cặp một thì được gì mất gì

## Câu hỏi

Đêm thứ ba mươi mốt kết luận rằng không có gì bắt được ô báo nhầm sau khi đã gọi, nên cần gạt duy nhất còn lại là **thu hẹp danh mục**: bỏ bớt cặp
(thuốc, họ gene) để đổi ô báo nhầm lấy ô bỏ sót. Chưa đêm nào đo phép đổi ấy. Đợt này đo từng cặp một.

## Định nghĩa, chốt trước khi chạy

- **Tập ô**: đúng tập ô của đợt EQ đêm thứ ba mươi, cohort ngoài chấm theo thứ tự thời gian, 7.742 ô, danh mục nền soát trên cohort nội bộ. Dưới danh
  mục nền có **100** ô sai: 29 bỏ sót và 71 báo nhầm.
- **Cặp có thể bỏ**: 20 cặp (thuốc, họ gene) của bảy thuốc `K.PRIMARY` mà họ gene ấy có cột trong ma trận cohort ngoài.
- **Bỏ một cặp**: xóa họ gene ấy khỏi danh sách của thuốc ấy, giữ nguyên mọi cặp khác, rồi chấm lại trên **đúng cùng tập ô**.
- **Lãi ròng của một cặp**: số ô sai dưới danh mục nền trừ số ô sai sau khi bỏ cặp ấy. Dương nghĩa là bỏ thì tốt hơn.
- Hai thuốc FIS và TET chỉ có **một** họ gene, nên bỏ cặp của chúng nghĩa là luật không bao giờ gọi kháng cho thuốc ấy nữa. Điều đó được phép trong phép
  quét nhưng phải báo cáo riêng.

## Luật đọc, chốt trước khi chạy

- Mọi con số tính trên đúng cùng 7.742 ô; không ô nào bị loại khi đổi danh mục.
- Báo cáo tách riêng thay đổi của ô bỏ sót và ô báo nhầm, không chỉ tổng.
- Đây là phép đo **trong mẫu**: cặp nào đáng bỏ được chọn trên chính dữ liệu đang chấm. Đợt FA mới hỏi nó có chuyển được không.

## Luật rỗng

Phát biểu riêng cho một cặp cần họ gene ấy có mặt ở **từ 10 bộ gen trở lên** trong tập ô. Dưới ngưỡng thì ghi "không phải phép thử".

## Dự đoán

1. **EY1 (tin 72)**: Bỏ **(AXO, blaHERA)** làm tổng ô sai **giảm**.
2. **EY2 (tin 65)**: **Nhiều nhất 4** trong 20 cặp có lãi ròng dương khi bỏ một mình.
3. **EY3 (tin 60)**: **(AXO, blaHERA)** là cặp có lãi ròng lớn nhất.
4. **EY4 (tin 55)**: **Không cặp nào** một mình làm tổng ô sai giảm **hơn 20** ô.

## Không được nói gì

- Không được gọi đây là khuyến nghị. Phép quét này trong mẫu, và đợt FA mới nói nó có chuyển được không.
- Không được nói một họ gene "không gây kháng"; phép đo này chỉ nói nó có giúp luật đoán đúng trên cohort này không.
- Không được bỏ qua chiều ngược: mỗi cặp bị bỏ đều có thể thêm ô bỏ sót, và con số ấy phải nằm trong báo cáo.
