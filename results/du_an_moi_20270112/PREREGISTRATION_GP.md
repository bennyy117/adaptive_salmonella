# Tiền đăng ký đêm thứ năm mươi lăm: PRJNA183848, dự án mới mà hai phép đo độc lập cùng chỉ vào

Viết 11/12/2026 lúc 23:50 giờ máy (`date` in ra 23:50:24 ngay trước khi tệp này được tạo; hai lần sửa giờ trong cùng lệnh ấy là do em gõ nhầm 23:48 rồi 23:47 trước khi đọc kết quả `date`), **trước khi** quét gene của bất kỳ bộ gen nào trong dự án này ngoài những bộ gen đã
quét ở đêm 51.

## Vì sao dự án này

Hai phép đo khác nhau cùng chỉ vào PRJNA183848 mà không hề được thiết kế để làm thế. Đêm 52 thấy nó có tỉ lệ bản ghi trái serovar cao nhất trong các dự
án ngoài ba sự cố đã biết (27 trên 432, tức 6,25 phần trăm, gấp 2,74 lần tỉ lệ chung). Đêm 54 thấy năm trong chín bản ghi "hợp hàng xóm ở mọi ô phân
biệt" nằm trong chính dự án này, một trong số đó (590.15405) hợp hàng xóm cả 17 trên 17 ô. Chưa ai mở dự án này.

## Dữ liệu và định nghĩa

Quần thể: mọi bản ghi của PRJNA183848 trong bảng quét đêm 46 (`results/quet_csdl_20270103/gg_ban_ghi.csv`), tất cả đều có kháng sinh đồ phòng thí nghiệm
vì phép quét ấy chỉ lấy bản ghi có kháng sinh đồ. Kiểu gene: phép tìm nhanh tỉ lệ k-mer allele, ngưỡng 0,5, luật bảy thuốc theo lớp, như đêm 51; phần lớn
các bộ gen này **chưa từng được quét**. Kiểu hình: như đêm 51. Thứ tự: số của mã lượt chạy trong dự án. **Hàng xóm**: bản ghi cách 1 hoặc 2 vị trí. **Ô
phân biệt** và **hợp hàng xóm**: như đêm 54. **Ứng viên**: bản ghi có ít nhất hai ô phân biệt với một hàng xóm và hợp hàng xóm ấy ở mọi ô phân biệt.

Mô hình cơ hội cho GP1: hoán vị bộ gen giữa các bản ghi **trong chính dự án này** 20.000 lần, giữ nguyên kiểu hình và thứ tự, đếm lại số ứng viên.

| Mã | Dự đoán | Tin |
|---|---|---|
| GP1 | Số ứng viên trong dự án, **sau khi bỏ năm bản ghi đã biết từ đêm 54**, vượt kỳ vọng hoán vị với p một phía dưới 0,01 | 60 |
| GP2 | Trong các ứng viên, một chiều lệch duy nhất (cộng một hoặc trừ một) chiếm ít nhất hai phần ba | 40 |
| GP3 | Có một chuỗi từ ba bản ghi liên tiếp trở lên, mỗi bản hợp kiểu hình của bản kế tiếp ở ít nhất một ô phân biệt | 35 |
| GP4 | Tỉ lệ bản ghi có ô sai trong dự án này ít nhất gấp 1,5 lần tỉ lệ 13,0 phần trăm của nhóm đối chứng đêm 51 | 55 |

Quy tắc rỗng: GP1 cần ít nhất 20 bản ghi có từ hai ô phân biệt trở lên với một hàng xóm nào đó; GP2 cần ít nhất 5 ứng viên; GP3 cần ít nhất 50 bản ghi
quét được; GP4 cần ít nhất 100 bản ghi có kiểu hình đủ năm thuốc.

Quy tắc đọc: GP1 đạt thì đây là ổ lệch bộ gen thứ tư, tìm ra bằng phép đo chứ không bằng may mắn, và bài được nói rằng phép kiểm bản ghi tìm được ổ mới.
GP1 trượt thì năm bản ghi của đêm 54 chỉ là đuôi của phân phối và bài không được gọi dự án này là ổ. GP2 đạt thì lệch có dạng trượt một vị trí như lô FDA
2012; GP2 trượt thì nó lộn xộn hơn, giống PRJNA817369.

## Điều không được nói

Dự án này chưa có xác nhận phòng thí nghiệm, như mọi ổ khác. Hợp hàng xóm không chứng minh thư viện bị đổi chỗ (đêm 54 đã cho thấy phần lớn bản ghi trái
serovar vẫn hợp chính mình, tức nhãn sai chứ không phải bộ gen sai). Số lượt chạy không phải thứ tự thao tác thật.
