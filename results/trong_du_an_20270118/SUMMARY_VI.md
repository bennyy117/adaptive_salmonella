# Đêm thứ sáu mươi mốt: liên hệ có còn khi so sánh trong cùng một dự án không

Tiền đăng ký: `PREREGISTRATION_GV.md` (12:32 giờ máy), viết trước khi chạy phép phân tầng nào. Chấm: `part_gv_console.txt`. Không tải gì thêm.

## Vì sao đêm này quan trọng

Suốt từ đêm 51, mỗi lần em bỏ PRJNA183848 là liên hệ yếu đi. Đó là dấu hiệu rằng một phần liên hệ nằm **giữa các dự án** chứ không phải trong lòng chúng:
dự án nào hay có bản ghi trái cũng hay có ô sai vì những lý do khác. Phép đo đúng là so bản ghi trái với bản ghi khớp **của chính dự án ấy**.

## Bốn dự đoán, một sai, và cái sai ấy mới là điều cần nói

| Mã | Dự đoán | Tin | Kết quả | Số thật |
|---|---|---|---|---|
| GV1 | Tỉ số chênh Mantel Haenszel trên 1, p dưới 0,05 | 55 | ĐẠT | **1,754** (1,120 tới 2,746), p một phía 0,0088 |
| GV2 | Nhỏ hơn tỉ số chênh thô 1,92 | 70 | ĐẠT | 1,754 |
| GV3 | Các dự án đồng nhất về độ lớn | 60 | **TRƯỢT** | Breslow Day 24,19 với 8 bậc tự do, p 0,0021 |
| GV4 | Số tầng có tỉ số chênh trên 1 nhiều hơn số tầng dưới 1 | 55 | ĐẠT | 5 so với 4 |

Chín tầng dùng được, gồm 169 bản ghi trái và 592 bản ghi khớp.

## Đọc kết quả theo đúng quy tắc đã viết

**Liên hệ có thật bên trong dự án.** Đây là lập luận mạnh nhất mà dữ liệu công khai cho được: khác biệt giữa các dự án (thời kỳ, phòng thí nghiệm, bộ
thuốc thử) không tạo ra nó, vì phép so diễn ra trong lòng từng dự án.

**Nhưng độ lớn không đồng nhất, nên không được gộp thành một con số.** Quy tắc đọc em viết trước: "GV3 trượt thì độ lớn khác nhau giữa các dự án và không
được gộp thành một con số." Tỉ số chênh từng dự án chạy từ 0 và 0,56 và 0,63 và 0,88 ở một đầu, tới 1,85 và 11,0 và 23,0 ở đầu kia. Nghĩa là liên hệ
không phải một hiệu ứng nền đều khắp, mà là **vài sự cố** nằm trong vài dự án, đúng như cách bài đã mô tả từ đêm 51.

Hai dự án cao nhất là PRJNA183848 (13 trên 26 bản ghi trái có ô sai, so với 5 trên 60 bản ghi khớp) và PRJNA284276 (4 trên 6 so với 2 trên 25) — chính là
hai dự án mà đêm 47 và đêm 54 đã tìm ra ca lệch bộ gen cụ thể. Dự án của lô xoay FDA 2012 (PRJNA292661) lại có tỉ số chênh **dưới 1**, điều ấy hợp lý: ở
đó bộ gen bị xoay nhưng phần lớn bản ghi vẫn ghép đúng với kiểu hình của chúng theo cách mà luật gene không phát hiện được.

## Ảnh hưởng tới bản thảo

Thêm một câu mạnh (liên hệ tồn tại trong lòng dự án, Mantel Haenszel 1,75, p 0,009) và một câu bắt buộc đi kèm (độ lớn khác nhau giữa các dự án,
Breslow Day p 0,002, từ dưới 1 tới 23), kèm cách đọc: đây là sự cố, không phải nền.
