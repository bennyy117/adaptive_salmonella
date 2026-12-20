# Đêm thứ năm mươi tư: bộ gen của bản ghi trái hợp kiểu hình của chính nó hay của hàng xóm

Tiền đăng ký: `PREREGISTRATION_GO.md` (23:41 giờ máy), viết trước khi lấy kháng sinh đồ của bản ghi liền kề nào. Chấm: `part_go_console.txt`.

## Ba dự đoán, hai sai

| Mã | Dự đoán | Tin | Kết quả | Số thật |
|---|---|---|---|---|
| GO1 | Nhóm trái hợp hàng xóm nhiều hơn hợp chính nó | 55 | **TRƯỢT ngược hẳn** | hợp chính nó 478, hợp hàng xóm 97 |
| GO2 | Đối chứng không có thiên lệch ấy | 60 | ĐẠT | hợp chính nó 3.133, hợp hàng xóm 142 |
| GO3 | Tỉ lệ hợp hàng xóm ở nhóm trái cao hơn ít nhất 15 điểm | 50 | **TRƯỢT** | chênh 12,53 điểm (16,87 so với 4,34 phần trăm), tỉ số chênh 4,48, p dưới 0,00001 |

## Đọc kết quả, và đây là kết quả quan trọng nhất của đợt này

Em dự đoán sai hướng ở GO1, và sai lớn. Trên 575 ô phân biệt của 125 bản ghi trái serovar, bộ gen hợp kiểu hình của **chính bản ghi ấy** ở 478 ô, hợp
hàng xóm chỉ 97 ô. Nghĩa là ở quy mô cơ sở dữ liệu, **phần lớn bản ghi trái serovar không phải lệch bộ gen**: bộ gen vẫn dự báo đúng kiểu hình của chính
bản ghi mình, nên cái sai là **cái nhãn serovar**, đúng như sáu cặp tráo nhãn vô hại ở đêm 44.

Nhưng tín hiệu lệch bộ gen vẫn có thật và mạnh về tỉ lệ: 16,87 phần trăm ở nhóm trái so với 4,34 phần trăm ở đối chứng, gấp 4,48 lần, p dưới 0,00001. Em
đặt ngưỡng 15 điểm chênh trước khi mở dữ liệu và kết quả là 12,53 điểm, nên GO3 vẫn tính là trượt. Phải báo cả hai con số.

Đối chứng (GO2) cho thấy phép đo không có thiên lệch nền: bản ghi khớp serovar hầu như luôn hợp chính nó.

## Mô tả hậu nghiệm (không phải phép thử), `part_go_hau_nghiem_console.txt`

**Chín bản ghi trái hợp hàng xóm ở mọi ô phân biệt** (ít nhất hai ô), trên 112 bản ghi trái có ô phân biệt, tức 8,04 phần trăm; ở đối chứng chỉ 6 trên 550,
tức 1,09 phần trăm. Đây là những ứng viên lệch bộ gen sạch.

Trong chín bản ghi ấy có **590.12690 và 590.17313**, hai ca đã biết từ đêm 47, nên phép đo này tự tìm lại được chúng. Năm bản ghi còn lại nằm trong
**PRJNA183848**, chính là dự án có tỉ lệ trái cao nhất tìm được ở đêm 52 (6,25 phần trăm) mà chưa ai mở. Một trong số đó, 590.15405, có **17 ô phân biệt
và hợp hàng xóm cả 17**.

Ba dự án đã biết có sự cố lại có tỉ lệ hợp hàng xóm **thấp hơn** (8,0 so với 21,1 phần trăm), vì xáo bộ gen của PRJNA817369 không phải lệch một hai vị trí.

## Ảnh hưởng tới bản thảo

Đây là giới hạn chặt nhất mà bài có được, và phải viết vào: bản ghi trái serovar gồm **hai loại**, và loại vô hại (nhãn sai, bộ gen vẫn đúng) chiếm phần
lớn; loại sinh ô sai (lệch bộ gen) chiếm thiểu số nhưng dày gấp bốn lần so với đối chứng. Cùng với ước lượng 2 phần trăm của đêm 51, bài phải mô tả cơ
chế này là một mảnh có thật, đo được, và nhỏ.

---

## Đính chính thêm sau đêm 56 (không sửa chữ ở trên, chỉ thêm vào đây)

Đêm 56 cho thấy **tiêu chí "hợp hàng xóm ở mọi ô phân biệt" yếu hơn em tưởng khi viết phần trên**. Một bộ gen không mang gene kháng nào sẽ hợp **bất kỳ**
bản ghi nhạy nào, nên nó "hợp hàng xóm" mà không cần bất kỳ sự trùng khớp riêng nào.

Trong chín ứng viên ở trên, **bảy ca có bộ gen trống gene**, và cả 52 ô hợp của bảy ca ấy đều là ô mà hàng xóm nhạy. Chỉ **hai ca** (590.16236 và
590.17313) có bộ gen mang gene khớp một hàng xóm **kháng**. Đọc thô của hai ứng viên mạnh nhất (590.15405 và 590.16351) xác nhận chúng thật sự không
mang họ gene kháng nào trong chính ADN đã giải trình tự.

Siết tiêu chí lại thì nhóm trái còn 2 trên 112 và đối chứng còn 2 trên 550 (p 0,13, không phân biệt được); với tiêu chí lỏng tính theo từng cặp thì 12
trên 112 so với 4 trên 550 (p dưới 0,0001). Số 9 và 6 ở trên là theo định nghĩa "mọi ô phân biệt của bản ghi với mọi hàng xóm"; theo từng cặp là 12 và 4.

Bản thảo đã được sửa theo: dữ liệu công khai đủ để chỉ ra từng ca, không đủ để nói có lượng dư ở mức quần thể khi đòi bằng chứng dương.
