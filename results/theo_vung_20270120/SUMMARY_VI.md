# Đêm thứ sáu mươi hai: chỗ bỏ sót dồn vào 2015 và 2016 là của thời kỳ hay của một phòng gửi mẫu

Tiền đăng ký: `PREREGISTRATION_GX.md` (12:21 giờ máy), viết trước khi chạy phép phân tầng nào, kèm **khai rõ** những gì em đã mở trước
(bảng vùng của đợt AO). Chấm: `part_gx_console.txt`. Không tải gì thêm.

## Vì sao đêm này

Kiểm toán độc lập toàn bài hôm qua chỉ ra chỗ yếu nhất còn lại: cả lập luận "chủng khác" ở cohort nội bộ đứng trên 16 bộ gen, 15 trong đó
thuộc một lô hồi cứu 2015 tới 2016, và con số giám sát mở đầu bài cũng là lô ấy. **Một** sự cố ở **một** phòng gửi mẫu, trong **một** mùa,
có thể sinh ra tất cả cùng lúc: bộ gen trống gene, chúng dồn vào số mẫu liền nhau, hàng xóm khớp kiểu hình, dòng chủng nhạy, và cả độ dốc
theo thời đại. Bài thừa nhận "lô, thời kỳ và phòng thí nghiệm trùng nhau" nhưng chưa có phép nào tách ra.

Trường `Region Name` là cái gần "phòng gửi mẫu" nhất mà dữ liệu cho: NARMS gom các phòng y tế công của bang thành mười vùng. Nếu hiệu ứng
thời kỳ còn đứng **bên trong** từng vùng thì nó không phải chuyện của một phòng.

## Bốn dự đoán, không trượt cái nào

| Mã | Dự đoán | Tin | Kết quả | Số thật |
|---|---|---|---|---|
| GX1 | Mantel Haenszel trên 1, p dưới 0,05 | 75 | ĐẠT | **3,408** (1,558 tới 7,457), z 3,035, p một phía **0,0012** |
| GX2 | Nhỏ hơn tỉ số chênh thô | 55 | ĐẠT | thô 4,187 so với 3,408 |
| GX3 | Breslow Day **không** bác đồng nhất | 55 | ĐẠT | chi bình phương 11,377 với 6 bậc tự do, **p 0,0774** |
| GX4 | Từ sáu vùng dùng được trở lên có tỉ lệ sớm không nhỏ hơn muộn | 60 | ĐẠT | **6 trên 7** |

Bảy vùng dùng được trên mười, gồm 326 ô kháng thời kỳ sớm và 372 ô thời kỳ muộn, chứa đủ cả 38 ô bỏ sót. Ba vùng bị loại (1, 7, 9) không có
ô bỏ sót nào.

## Đọc kết quả theo đúng quy tắc đã viết

**Hiệu ứng thời kỳ không phải chuyện của một phòng gửi mẫu.** Phân tầng theo vùng, tỉ số chênh vẫn 3,41 với p 0,0012. Vì phép so diễn ra
trong lòng từng vùng, khác biệt giữa các vùng không tạo ra nó. Ô bỏ sót thời kỳ sớm xuất hiện ở **sáu vùng khác nhau** (vùng 10, 2, 3, 4, 5,
6), không dồn một chỗ.

**Và lần này độ lớn đồng nhất.** Khác hẳn đêm 61: ở dữ liệu công khai Breslow Day bác đồng nhất (p 0,0021) nên không được gộp; ở đây p là
0,0774, không bác. Nghĩa là hiệu ứng thời kỳ có cùng độ lớn khắp các vùng, hợp với **một thay đổi của cả chương trình** (giải trình tự hồi
cứu các chủng lưu 2015 tới 2016) hơn là vài sự cố rời rạc.

**Nhưng, theo đúng câu em chốt trước:** vùng là **nhóm nhiều phòng**, nên phép này chỉ loại trừ được "**một** phòng duy nhất giải thích hết",
chứ **không** loại trừ sai sót phòng thí nghiệm nói chung, và cũng không loại trừ một sự cố riêng xảy ra trong mỗi vùng. Bài phải viết đúng
mức ấy.

## Đơn vị bộ gen, báo kèm (không phải phép thử)

18 trên 120 bộ gen có ô kháng ở thời kỳ sớm có ít nhất một ô bỏ sót, so với 3 trên 128 ở thời kỳ muộn. Cùng chiều, cùng cỡ.

## Ảnh hưởng tới bản thảo

Đây là câu trả lời cho câu phản biện nặng nhất (`PHAN_BIEN_DU_KIEN_VI.md` mục 21). Thêm một khẳng định mới (C45) và một câu ở phần Giới hạn:
độ dốc theo thời kỳ đứng bên trong vùng, với độ lớn đồng nhất, nên không phải một phòng duy nhất; nhưng vùng không phải phòng, nên sai sót
phòng thí nghiệm vẫn chưa bị loại.

## Hậu nghiệm: phép đếm theo bộ gen và một phép hoán vị (`part_gx_hau_nghiem_console.txt`)

**MÔ TẢ HẬU NGHIỆM, KHÔNG PHẢI PHÉP THỬ.** Phép chính đếm theo **ô**, nhưng 38 ô bỏ sót chỉ dựa trên **21 bộ gen**, nên các ô của cùng một bộ
gen không độc lập và khoảng tin của phép chính hẹp hơn thực tế. Em làm lại ở đơn vị bộ gen (mỗi bộ gen đếm một lần, "có ít nhất một ô bỏ sót"
trên "có ít nhất một ô kháng"):

| Đơn vị | Mantel Haenszel | Khoảng 95 phần trăm | p một phía | Breslow Day |
|---|---|---|---|---|
| Ô (phép chính của GX) | 3,408 | 1,558 tới 7,457 | 0,0012 | p 0,0774 |
| **Bộ gen** | **6,785** | 1,845 tới 24,947 | **0,0018** | **p 0,4617** |

Kết luận không yếu đi mà mạnh hơn, và tính đồng nhất giữa các vùng còn rõ hơn (p 0,46 thay vì 0,08). Khoảng tin rộng hơn nhiều, đúng như phải
có khi mẫu số là 248 bộ gen chứ không phải 921 ô.

**Và một phép hoán vị không giả định gì:** xáo nhãn thời kỳ **bên trong từng vùng**, 200.000 lần. Số bộ gen vừa thuộc thời kỳ sớm vừa có ô bỏ
sót là **18**; chỉ 245 trên 200.000 lần xáo đạt tới con số ấy, tức **p 0,0012**. Phép này không dùng tới xấp xỉ chuẩn nào cả.

Ô bỏ sót thời kỳ sớm nằm ở sáu vùng (10, 2, 3, 4, 5, 6) với 2, 2, 3, 6, 2 và 3 bộ gen; bốn vùng còn lại không có bộ gen nào.

## Đính chính nhỏ, ghi lúc 23:15 ngày 12/12/2026 (giờ thật)

Deck 108 em đã gửi lúc chừng 22:20 ghi "1258 phép kiểm". Con số ấy **đúng vào lúc gửi**. Nhưng ngay sau đó, cùng đêm, em thêm hai khối kiểm
nữa (hậu nghiệm của GX, rồi cả đợt GY) và **chạy lại** `verify_console.txt` của thư mục này, nên tệp ấy nay in **1.263**, còn console mới nhất
của đêm 63 in **1.277**.

Nghĩa là con số trên deck 108 không còn khớp chính tệp nguồn mà nó trỏ tới. Em **không sửa** slide đã gửi (quy tắc của dự án: không im lặng sửa
thứ đã giao). Em ghi ở đây: deck 108 đọc đúng trạng thái 22:20, và dãy số là 1.242 (sau đêm 61) rồi 1.258 (sau GX) rồi 1.263 (sau hậu nghiệm
GX) rồi 1.277 (sau GY). Phép soát số của chính em bắt chỗ lệch này, và đó là việc nó phải làm.
