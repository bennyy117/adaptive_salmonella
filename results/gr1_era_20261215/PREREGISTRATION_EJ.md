# Chốt trước, đợt EJ (15/12/2026): cờ MIC sát vạch có thay được cờ sinh đôi không

## Câu hỏi

Phép hậu kiểm của đêm thứ hai mươi bảy cần một kho bộ gen cũ và một phép so tập allele. Một cờ rẻ hơn nhiều là: đánh dấu mọi ô có MIC **sát vạch kháng**.
Ai cũng có MIC ngay khi làm kháng sinh đồ, không cần kho, không cần giải trình tự. Đợt này hỏi cờ rẻ ấy bắt được bao nhiêu ô sai của luật tra gene so với
cờ sinh đôi, ở cùng ngân sách đo lại.

## Định nghĩa, chốt trước khi chạy

- **Ô**: một cặp (bộ gen nội bộ, thuốc trong `K.PRIMARY`) có nhãn dự án và có MIC.
- **Ô sai của luật**: ô mà luật tra gene (danh mục `K.revise(K.audit(...))`, học trên cohort ngoài) gọi khác nhãn dự án. Gồm 38 ô bỏ sót và 11 ô báo nhầm.
- **Vạch kháng của thuốc d**: giá trị MIC nhỏ nhất mà tại đó có ít nhất một bộ gen mang nhãn dự án "kháng", rút từ chính dữ liệu.
- **Cờ MIC sát vạch**: ô được đánh dấu khi MIC của nó bằng vạch kháng, hoặc bằng giá trị ngay dưới vạch trên lưới quan sát được của thuốc đó.
- **Cờ sinh đôi (bản hạn chế)**: như đêm thứ hai mươi bảy, chỉ chạy trên bộ gen mang ít nhất một allele; ô được đánh dấu khi bộ gen của nó có một sinh đôi
  (cùng tập allele) mang nhãn khác cho chính thuốc ấy.
- **Ngân sách**: số ô bị đánh dấu, tức số lần đo lại phải trả.
- **Giá**: số ô bị đánh dấu chia cho số ô sai bắt được.

## Luật đọc, chốt trước khi chạy

- Hai cờ được so trên **đúng cùng tập ô**: ô có nhãn, có MIC, và nằm trong phạm vi bản hạn chế của cờ sinh đôi.
- "Thay được" nghĩa là cờ MIC bắt **bằng hoặc nhiều hơn** số ô sai mà cờ sinh đôi bắt, ở ngân sách **bằng hoặc nhỏ hơn**.
- Cả hai cờ đều là **hậu kiểm**: cần kết quả MIC đã có. Không cờ nào chạy trước khi đo.

## Luật rỗng

Phát biểu về một cờ chỉ tính là phép thử khi tập ô so sánh có **từ 200 ô trở lên** và có **từ 5 ô sai trở lên**. Dưới ngưỡng thì ghi "không phải phép thử".

## Dự đoán

1. **EJ1 (tin 72)**: Cờ MIC sát vạch bắt được **ít ô sai hơn** cờ sinh đôi, ở ngân sách không lớn hơn ngân sách của cờ sinh đôi.
2. **EJ2 (tin 70)**: Cờ MIC sát vạch đánh dấu **trên 10 phần trăm** tổng số ô.
3. **EJ3 (tin 60)**: Có **ít nhất một** ô sai mà cờ MIC bắt được còn cờ sinh đôi bỏ qua.
4. **EJ4 (tin 30)**: Hợp của hai cờ bắt được **nhiều hơn ít nhất 3 ô sai** so với riêng cờ sinh đôi.

## Không được nói gì

- Không được gọi cờ MIC là một phép đo độc lập với nhãn: nhãn dự án suy ra từ chính MIC ấy, nên cờ này chỉ là cách đọc lại nhãn ở độ phân giải mịn hơn.
- Không được nói kết quả này đúng cho cohort ngoài; cohort ngoài có lưới MIC và nhà cung cấp khác.
- Không được nói ô bị đánh dấu là ô sai. Đánh dấu chỉ là đề nghị đo lại.
