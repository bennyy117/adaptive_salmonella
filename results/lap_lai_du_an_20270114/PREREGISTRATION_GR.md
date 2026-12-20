# Tiền đăng ký đêm thứ năm mươi bảy: lặp lại phát hiện hậu nghiệm của đêm 55 trên một dự án khác

Viết 12/12/2026 lúc 00:34 giờ máy (`date` in ra 00:34:19 ngay trước khi tạo tệp), **trước khi** lấy kháng sinh đồ hay quét gene bất kỳ bộ gen nào của
PRJNA183847 ngoài những bộ gen đã quét ở đêm 51.

## Vì sao

Đêm 55 đặt bốn dự đoán về PRJNA183848 và trượt cả bốn, nhưng mô tả **hậu nghiệm** lại tìm ra một dạng khác: trong chính dự án ấy, bản ghi trái serovar
có ô sai 14 trên 27 so với 43 trên 415 ở bản ghi khớp, và mở tìm kiếm ra mười vị trí thì 8 trên 27 bản ghi trái hợp một bản ghi gần đó ở mọi ô phân
biệt, trong khi 0 trên 100 bản ghi khớp làm thế. Phát hiện hậu nghiệm thì phải được kiểm trên dữ liệu khác, nếu không nó chỉ là hình thù của một lô.

Dự án **PRJNA183847** là chỗ kiểm tự nhiên: cùng họ mã dự án, tỉ lệ trái serovar cao thứ hai trong các dự án từ 200 bản ghi (21 trên 343, tức 6,12 phần
trăm, đêm 52), và em **chưa quét** nó, trừ 18 bộ gen đã nằm trong mẫu của đêm 51. Em không mở bất kỳ kết quả nào của nó trước khi viết tệp này.

## Định nghĩa

Giữ nguyên mọi định nghĩa của đêm 55: quần thể là mọi bản ghi của PRJNA183847 trong bảng quét đêm 46; kiểu gene bằng phép tìm nhanh ngưỡng 0,5 với luật
bảy thuốc theo lớp; kiểu hình từ BV-BRC theo điểm gãy CLSI, gộp trung gian vào kháng; thứ tự theo số mã lượt chạy; **ô phân biệt** là thuốc mà hai bản
ghi khác nhau; **hợp một bản ghi gần đó** nghĩa là có một bản ghi cách không quá mười vị trí mà bộ gen hợp kiểu hình của nó ở **mọi** ô phân biệt, với
ít nhất hai ô phân biệt.

| Mã | Dự đoán | Tin |
|---|---|---|
| GR1 | Trong dự án, tỉ lệ bản ghi trái có ô sai ít nhất gấp đôi tỉ lệ của bản ghi khớp, Fisher một phía p dưới 0,01 | 65 |
| GR2 | Ít nhất 15 phần trăm bản ghi trái hợp một bản ghi trong vòng mười vị trí ở mọi ô phân biệt | 55 |
| GR3 | Trong 100 bản ghi khớp bốc ngẫu nhiên (hạt 57) của chính dự án, nhiều nhất 2 bản làm thế | 70 |
| GR4 | Các khoảng lệch không dồn về một bước cố định: không chiều nào chiếm từ hai phần ba số ca trở lên | 60 |

Quy tắc rỗng: GR1 cần ít nhất 10 bản ghi trái và 100 bản ghi khớp có kiểu hình đủ năm thuốc; GR2 cần ít nhất 10 bản ghi trái quét được gene; GR3 cần ít
nhất 100 bản ghi khớp; GR4 cần ít nhất 5 ca hợp.

Quy tắc đọc: GR1 tới GR3 đạt thì phát hiện hậu nghiệm của đêm 55 lặp lại trên dữ liệu độc lập và bài được nói rằng ổ lệch bộ gen là chuyện có thể tìm
lại bằng cùng một phép đo. GR1 đạt mà GR2 trượt thì liên hệ có nhưng cơ chế "hợp hàng xóm" không phải cách giải thích. GR3 trượt thì phép đo có nền cao
ở dự án này và mọi con số của GR2 phải đọc kèm nền ấy.

## Điều không được nói

Dự án này cùng chương trình với PRJNA183848 nên không hoàn toàn độc lập; nếu lặp lại được, đó là lặp lại trong cùng một nguồn dữ liệu, không phải ở một
chương trình khác. Hợp hàng xóm vẫn không chứng minh thư viện bị đổi chỗ, và vẫn chưa có xác nhận phòng thí nghiệm nào.

---

## Đính chính thêm ngày 12/12/2026 (giờ máy in ngay trên dòng tạo đính chính này), không sửa chữ ở trên

Câu "Em không mở bất kỳ kết quả nào của nó trước khi viết tệp này" **không đúng**. Console chấm đêm 51 (`results/csdl_sai_goi_20270108/part_gl_console.txt`,
dòng 12) đã in bảng theo dự án của nhóm trái, trong đó có dòng **PRJNA183847: 18 bản ghi trái, 7 bản ghi có ô sai**. Em đã đọc console ấy trước khi viết
tệp này. Tỉ lệ của bản ghi **khớp** serovar trong dự án thì chưa in ra ở đâu cả.

Hệ quả: GR1 (bản ghi trái có ô sai ít nhất gấp đôi bản ghi khớp) **chỉ mù một nửa**: phía bản ghi trái đã lộ một phần (7 trên 18, so với kết quả cuối 9
trên 21), phía bản ghi khớp thì không. GR2 và GR3 không bị ảnh hưởng theo cách ấy: số bản ghi hợp một bản ghi gần đó và số đối chứng làm thế chưa từng được
tính cho dự án này. GR1 vẫn ghi là đạt như đã chấm, kèm ghi chú này ở mọi nơi trích nó.
