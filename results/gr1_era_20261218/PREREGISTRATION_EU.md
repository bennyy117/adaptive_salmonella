# Chốt trước, đợt EU (18/12/2026): 71 ô báo nhầm của cohort ngoài là của ai

## Câu hỏi

Đêm thứ ba mươi để lại một lỗ hổng rõ ràng: phép hậu kiểm sinh đôi lấy lại **58,6** phần trăm ô mà luật bỏ sót nhưng chỉ **5,6** phần trăm ô báo nhầm, mà
ở cohort ngoài thì báo nhầm chiếm **71 trên 100** ô sai. Không đêm nào của dự án tìm ra thứ gì bắt được loại lỗi ấy. Đêm nay bắt đầu bằng việc mô tả
chúng: chúng thuộc về thuốc nào, họ gene nào, serovar nào, và chúng có tập trung hay rải đều.

## Định nghĩa, chốt trước khi chạy

- **Ô báo nhầm**: ô mà nhãn là không kháng còn luật tra gene gọi kháng, trong đúng tập ô được chấm của đợt EQ (bộ gen ngoài có năm thu thập, mang ít nhất
  một allele, từ năm thứ hai trở đi).
- **Danh mục**: như đêm thứ ba mươi, soát trên cohort nội bộ, `K.revise(K.audit(Xi, Yi, FAM))`.
- **Họ gene gây ra một ô báo nhầm**: mọi họ gene của thuốc ấy trong danh mục mà bộ gen có mang. Một ô có thể có nhiều họ.
- **Tập trung**: một cặp (thuốc, họ gene) chiếm **từ một phần tư** số ô báo nhầm trở lên.

## Luật đọc, chốt trước khi chạy

- Mọi tỉ lệ tính trên tập ô báo nhầm, không lấy trung bình của trung bình.
- Phát biểu về serovar tính trên số ô báo nhầm của serovar ấy chia cho số ô được chấm của chính serovar ấy, chứ không chia cho tổng.

## Luật rỗng

Có 71 ô báo nhầm. Phát biểu riêng cho một cặp (thuốc, họ gene) cần **từ 5 ô trở lên**; riêng cho một serovar cần **từ 5 ô trở lên**. Dưới ngưỡng thì ghi
"không phải phép thử".

## Dự đoán

1. **EU1 (tin 70)**: Có **ít nhất một** cặp (thuốc, họ gene) chiếm từ một phần tư số ô báo nhầm.
2. **EU2 (tin 62)**: **Ba** cặp (thuốc, họ gene) nhiều nhất cộng lại chiếm **trên một nửa** số ô báo nhầm.
3. **EU3 (tin 58)**: Tỉ lệ ô báo nhầm trên số ô được chấm **khác nhau ít nhất ba lần** giữa serovar cao nhất và serovar thấp nhất, trong các serovar đủ
   ngưỡng.
4. **EU4 (tin 55)**: **Trên một nửa** số ô báo nhầm thuộc về bộ gen mang **đúng một** họ gene của thuốc ấy, tức không phải chuyện nhiều cơ chế chồng lên.

## Không được nói gì

- Không được nói họ gene nào "sai"; danh mục đúng hay sai là chuyện của phép soát, không phải của phép mô tả này.
- Không được suy ra cho cohort nội bộ, nơi chỉ có 11 ô báo nhầm.
- Không được dùng danh mục soát trên chính cohort ngoài.
