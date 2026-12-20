# Chốt trước đợt HAK: ghép quy tắc gene với đường ống conformal

Viết 19:01 ngày 14/12/2026, ngay sau khi chấm đợt HAJ (giờ ban đầu ghi 19:04 là đoán, đã sửa theo đồng hồ). KHÔNG sửa sau khi có kết quả.

## Ý tưởng

Đợt HAJ cho thấy hai thứ bỏ sót những ca **khác nhau**. Quy tắc gene theo danh mục máy bỏ sót đúng
những ca kháng **không mang** allele nào của thuốc (24 ca). Đường ống bỏ sót 14 ca, trong đó 8 ca thiếu
cơ chế và 6 ca **mang** cơ chế mà vẫn bị gọi chắc nhạy. Nên một phép ghép đơn giản:

> **Gọi chắc nhạy chỉ khi CẢ HAI cùng nói nhạy:** bộ gene không mang allele nào của thuốc, **và** cận
> trên conformal của đường ống nằm ở hoặc dưới ngưỡng nhạy CLSI.

Không có tham số nào để chỉnh, và lời gọi của đường ống đã là ngoài fold (bỏ một serovar), còn quy tắc
thì cố định, nên kết quả trên dữ liệu này là ước lượng ngoài mẫu trung thực.

## Đã biết từ phép đếm, nên KHÔNG phải phép thử

Số ca bỏ sót của phép ghép bằng **giao** của hai tập bỏ sót: ca kháng thiếu cơ chế **và** bị đường ống
gọi chắc. Đợt HAJ đã in con số ấy: **8 trên 631**, tức 0,0127.

## Dự đoán về phần CHƯA biết: tỉ lệ lời gọi chắc của phép ghép

- **HAK1** (tin 75) Tỉ lệ lời gọi chắc của phép ghép **từ 0,70 trở lên** (đường ống một mình 0,7504).
- **HAK2** (tin 60) So với đường ống một mình, phép ghép đổi lời gọi chắc lấy ca kháng bắt thêm với giá
  **dưới 178** xét nghiệm mỗi ca, tức rẻ hơn phép đổi giữa đường ống và quy tắc.
- **HAK3** (tin 55) Phép ghép **trội hơn** đường ống một mình trên **cả hai** trục khi tính theo thuốc ở
  **từ 4 trên 6** thuốc, hiểu là bỏ sót không cao hơn và mất không quá 0,02 lời gọi chắc.

Tổng số lần sai dự báo: 1,10 trên 3.

## Quy tắc đọc

- Nếu HAK1 và HAK2 cùng đạt thì phép ghép là **cấu hình khuyến nghị mới** của bản thảo, kèm con số.
- Nếu HAK1 trượt thì phép ghép chỉ được viết như một điểm khác trên đường đánh đổi, không phải khuyến
  nghị.
- Dù thế nào cũng phải ghi: đây là phép ghép **không học gì**, chỉ dùng danh mục có sẵn của dự án.
