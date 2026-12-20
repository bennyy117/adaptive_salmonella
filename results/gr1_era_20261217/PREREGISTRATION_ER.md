# Chốt trước, đợt ER (17/12/2026): chạy cả quy trình trên cohort ngoài, từ đầu tới cuối

## Câu hỏi

Đợt EQ đo riêng phần cờ. Đợt này chạy cả quy trình như đợt EG của đêm thứ hai mươi bảy: gọi kháng bằng danh mục cố định, đánh dấu ô có sinh đôi lệch nhãn
trong kho, đo lại ô bị đánh dấu, đếm ô sai còn lại.

## Định nghĩa, chốt trước khi chạy

- Mọi định nghĩa như đợt EQ: danh mục chính soát trên cohort nội bộ, cờ bản hạn chế, kho là các năm trước.
- **Ô sai trước**: ô mà luật gọi khác nhãn, trước khi đo lại.
- **Ô sai còn lại**: ô sai mà cờ **không** đánh dấu. Giả định đo lại cho ra nhãn đúng, đúng như đêm thứ hai mươi bảy; đó là **chặn dưới**.
- **Cắt**: một trừ tỉ số ô sai còn lại trên ô sai trước.
- Nền so sánh nội bộ: 1.379 ô, 15 ô sai trước, 23 lần đo lại, 9 ô sai còn lại, cắt 0,4000.

## Luật đọc, chốt trước khi chạy

- Phép so theo serovar chỉ chạy trên serovar đủ ngưỡng của luật rỗng.
- Mọi tỉ lệ tính trên tập ô của chính nhóm đang nói.

## Luật rỗng

Phát biểu riêng cho một serovar cần từ 5 ô sai trước trở lên. Phát biểu gộp cần từ 20 ô sai trước trở lên.

## Dự đoán

1. **ER1 (tin 70)**: Quy trình cắt **ít nhất 30 phần trăm** số ô sai, tính gộp.
2. **ER2 (tin 60)**: Số lần đo lại **dưới 10 phần trăm** tổng số ô được chấm.
3. **ER3 (tin 55)**: Mức cắt **nhỏ hơn** 0,4000 của cohort nội bộ.
4. **ER4 (tin 50)**: **Ít nhất một** serovar đủ ngưỡng kết thúc với **không ô sai nào** còn lại.

## Không được nói gì

- Không được nói quy trình "đã được xác nhận ở cohort nhiều serovar" nếu mức cắt thấp hơn hẳn nội bộ; phải nói cả con số.
- Không được quên rằng cột ô sai còn lại là chặn dưới.
- Không được so trực tiếp số ô sai của hai cohort mà không nhắc rằng danh mục khác nhau.
