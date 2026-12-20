# Chốt trước, đợt FF (20/12/2026): bao nhiêu phần của danh mục là soát được

## Câu hỏi

Ba đợt trước bám một cặp. Đợt này hỏi câu chung: trong hai mươi cặp (thuốc, họ gene) của danh mục, **bao nhiêu cặp có đủ bằng chứng để phép soát dám
động vào**, và cần cỡ mẫu nào cho từng cặp. Đây là chỗ biến câu chuyện blaHERA thành một quy tắc ngón tay cái.

## Định nghĩa, chốt trước khi chạy

- **Đếm đơn** của một cặp (thuốc, họ gene): số bộ gen ngoài có nhãn cho thuốc ấy mà mang họ gene ấy và **không mang** họ nào khác trong danh mục của
  chính thuốc ấy. Đây đúng là `n_don` của `K.audit`.
- **Soát được**: đếm đơn **từ 10 trở lên** trên toàn cohort, tức ngưỡng `N_MIN`.
- **Cỡ mẫu cần**: cỡ N nhỏ nhất mà kỳ vọng siêu bội cho xác suất đạt từ 10 bộ gen đơn trở lên **vượt 0,90**, tính với tham số (số bộ gen có nhãn của
  thuốc ấy, đếm đơn, N).
- **Cặp bị động vào**: cặp mà phép soát trên toàn cohort ngoài đánh dấu `liet_sai` (bỏ đi) hoặc `thieu` (thêm vào).

## Luật đọc, chốt trước khi chạy

- Mọi con số tính trên cohort ngoài, vì đó là nơi phép soát có lãi.
- Cặp có đếm đơn dưới 10 là cặp mà **không cỡ mẫu nào** trong cohort này đủ, và phải nói rõ như vậy.

## Luật rỗng

Có đúng 20 cặp; mọi phát biểu gộp đều trên 20 cặp ấy và không cần ngưỡng thêm.

## Dự đoán

1. **FF1 (tin 75)**: **Dưới một nửa** trong 20 cặp có đếm đơn từ 10 trở lên.
2. **FF2 (tin 60)**: **Ít nhất 5** cặp có đếm đơn dưới 10, tức không cỡ mẫu nào trong cohort này soát nổi.
3. **FF3 (tin 55)**: Trong các cặp soát được, **đúng một** cặp bị phép soát động vào.
4. **FF4 (tin 50)**: Trung vị đếm đơn của 20 cặp **dưới 50**.

## Không được nói gì

- Không được nói cặp không soát được là cặp sai; không soát được nghĩa là **không biết**, và đó là trạng thái khác.
- Không được đem con số cỡ mẫu này sang quần thể khác mà không tính lại tần suất của chính quần thể ấy.
