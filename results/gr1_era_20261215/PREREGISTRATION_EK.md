# Chốt trước, đợt EK (15/12/2026): ô luật gọi sai nằm ở đâu trên thang MIC

## Câu hỏi

Nếu ô mà luật tra gene bỏ sót là ô kháng **yếu**, nằm ngay trên vạch, thì phần sai còn lại của luật phần nào là chuyện mức độ, không phải chuyện thiếu
gene. Nếu chúng nằm cao trên thang, ngang với ô kháng mà luật gọi đúng, thì chúng là kháng thật mà luật không thấy cơ chế, và cách đọc "chủng đem đo khác
bộ gen trong hồ sơ" của đêm thứ hai mươi sáu mạnh thêm.

## Định nghĩa, chốt trước khi chạy

- **Hạng MIC** của một ô: chỉ số của giá trị MIC của nó trên lưới quan sát được của thuốc đó, đếm từ 0.
- **Ô kháng luật bỏ sót**: nhãn dự án kháng, luật tra gene gọi không kháng. 38 ô.
- **Ô kháng luật gọi đúng**: nhãn dự án kháng, luật gọi kháng.
- **Ô báo nhầm**: nhãn dự án không kháng, luật gọi kháng. 11 ô.
- **Giá trị kháng thấp nhất của thuốc d**: vạch kháng, tức MIC nhỏ nhất có ít nhất một bộ gen kháng.
- Bốn thuốc có **từ 5 ô bỏ sót trở lên**: AMP (12), TET (9), FIS (7), AUG (5). Chỉ bốn thuốc này được phát biểu riêng.

## Luật đọc, chốt trước khi chạy

- So trung vị hạng MIC, không so trung bình, vì lưới bị kiểm duyệt.
- Mọi phép so gộp tính trên tập ô, không lấy trung bình của trung bình.
- "Thấp hơn" nghĩa là trung vị hạng nhỏ hơn hẳn, không tính trường hợp bằng nhau.

## Luật rỗng

Phát biểu riêng cho một thuốc cần **từ 5 ô bỏ sót trở lên**; phát biểu về ô báo nhầm cần **từ 10 ô trở lên** (hiện có 11). Phát biểu gộp cần từ 30 ô trở
lên. Dưới ngưỡng thì ghi "không phải phép thử".

## Dự đoán

1. **EK1 (tin 78)**: Gộp bảy thuốc, ô kháng luật bỏ sót có **trung vị hạng MIC thấp hơn** ô kháng luật gọi đúng.
2. **EK2 (tin 62)**: **Trên một nửa** ô kháng luật bỏ sót nằm đúng ở giá trị kháng thấp nhất của thuốc nó.
3. **EK3 (tin 65)**: Trong bốn thuốc có từ 5 ô bỏ sót trở lên, **ít nhất ba** thuốc có trung vị hạng của ô bỏ sót thấp hơn ô gọi đúng.
4. **EK4 (tin 55)**: Ô báo nhầm nằm ở **giá trị không kháng cao nhất** của thuốc nó nhiều hơn tỉ lệ ấy ở toàn bộ ô không kháng.

## Không được nói gì

- Không được nói ô bỏ sót ở MIC thấp là nhãn sai. Chúng có thể là kháng thật do cơ chế ngoài danh mục.
- Không được suy từ đây ra rằng hạ vạch kháng sẽ sửa được luật. Vạch là chuẩn lâm sàng, không phải tham số của dự án.
- Cohort nội bộ một serovar, không suy ra cho cohort ngoài.
