# Chốt trước đợt U, viết sau T, trước khi đo U

## Câu hỏi

Mô hình accessory đặt trọng số dương lên 1.450 tới 2.120 cột trong 4.073 (đo ở T), và các ca nó bỏ
sót khi vượt thời kỳ chỉ thu được khoảng hai phần ba tổng trọng số dương mà ca kháng thời kỳ mới
thu được. Mô hình 30 cột họ gene thì gần như không bị phạt. Câu hỏi thực dụng: **ép mô hình dùng ít
cột hơn thì mức phạt có mất đi không, và giá phải trả là gì?**

Nếu có thì đây là một việc làm được ngay, không cần đổi dữ liệu hay nhãn: thay phạt L2 bằng phạt L1
và siết lại.

## Đã biết trước khi viết

- Mô hình hiện dùng `LogisticRegression(C=1.0)`, tức phạt L2 mặc định, không thưa.
- Mô hình 30 cột họ gene: bỏ sót 0,0809 chia ngẫu nhiên và 0,0944 vượt thời kỳ (thời kỳ cũ).
- Mô hình 4.073 cột: 0,1489 và 0,2639.
- CHƯA chạy L1 trên dữ liệu này ở bất kỳ đợt nào.

## Dự đoán

- **U1.** Có một mức phạt L1 mà ở đó mô hình accessory có khoảng cách vượt thời kỳ (thời kỳ cũ)
  **dưới 0,05**, tức dưới một nửa mức 0,115 hiện nay.
- **U2.** Ở chính mức đó, bỏ sót khi chia ngẫu nhiên **không tệ hơn 0,02** so với mô hình L2 hiện
  nay. Tức siết lại gần như không mất gì trong mẫu.
- **U3.** Số cột khác 0 ở mức đó **dưới 100**, trung bình 7 thuốc.

Nếu cả ba đạt thì khuyến nghị rõ: dùng L1 thưa, và các con số chia ngẫu nhiên đã công bố vẫn gần
đúng trong khi con số vượt thời kỳ tốt hơn hẳn.

## Không được nói

- Chọn mức phạt bằng cách nhìn kết quả vượt thời kỳ rồi báo chính kết quả đó là **chọn trên tập
  đo**. Phải báo cả dải mức phạt, không chỉ mức tốt nhất, và phải nói rõ mức nào được chọn thế nào.
- Mô hình thưa hơn không đồng nghĩa đúng hơn về cơ chế; nó chỉ ít phụ thuộc vào bạn đồng hành hơn.
