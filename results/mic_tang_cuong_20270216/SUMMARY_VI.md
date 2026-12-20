# Phần thêm 13:17 ngày 14/12/2026: câu còn mở đã đóng, bằng một phép kiểm hai phút

Bản dưới để lại câu "chưa biết bật tăng cường theo từng thuốc có giữ được phần lợi mà tránh phần hại
không", và xếp nó thành một đợt chốt trước nên làm tiếp. Em chạy phép kiểm khả thi trước khi viết chốt
trước, đúng kỷ luật đã rút ra ba lần trong buổi. **Nó đóng luôn câu hỏi, và câu trả lời là không.**

## Không chọn được theo ô

Trên 74 ô, lợi ích của tăng cường trên tập giữ lại dương ở **32 ô**, trung bình **+0,0067**. Nhưng
không có tín hiệu nào để chọn:

| đại lượng dùng để chọn | tương quan hạng với lợi ích thật | p |
|---|---|---|
| lợi ích trên tập huấn luyện | am 0,083 | 0,480 |
| số vòng tăng cường đã giữ | am 0,125 | 0,289 |

Cả hai đều **âm nhẹ và không có ý nghĩa**. Và siết ngưỡng theo lợi ích huấn luyện chỉ làm tệ đi:

| ngưỡng | số ô được bật | lợi ích trung bình trên cả 74 ô |
|---|---|---|
| bật hết | 72 | +0,0067 |
| lợi huấn luyện trên 0,02 | 64 | +0,0068 |
| lợi huấn luyện trên 0,05 | 25 | +0,0060 |
| lợi huấn luyện trên 0,10 | 4 | +0,0020 |

## Cũng không chọn được theo thuốc

Mô phỏng chọn theo thuốc bằng bỏ-một-ô, tức quyết định cho mỗi ô dựa trên các ô **khác** của cùng
thuốc: đúng **41 trên 74**, tức **0,554**.

So với hai quy tắc tầm thường: luôn bật đúng 0,432, **không bao giờ bật đúng 0,568**. Phép chọn theo
thuốc **thua quy tắc không làm gì**.

Lý do nhìn thấy trong bảng theo thuốc: chloramphenicol có lợi ích trung bình lớn nhất (+0,1153) nhưng
độ tản **0,2514** và chỉ 4 trên 8 ô dương. Lợi ích của nó tập trung vào vài ô chứ không trải đều,
nên không có "thuốc nên bật" mà chỉ có "ô may mắn".

## Nghĩa là gì

Câu đúng để viết vào bản thảo: **tăng cường có cải thiện ở vài chỗ, nhưng không có cách nào biết
trước chỗ nào, kể cả từ chính dữ liệu huấn luyện.** Nên nó không phải một khuyến nghị triển khai, nó
là một quan sát.

Và nó song song với phát hiện M11 của bài: ở đó không đoán trước được chỗ vỡ độ phủ từ bộ gen chưa
gắn nhãn; ở đây không đoán trước được chỗ tăng cường giúp, từ chính nhãn đã có. Hai chuyện khác nhau,
cùng một hình dạng.

**Phép kiểm này tốn hai phút và thay cho một đợt ba mươi phút.** Đây là lần thứ tư trong buổi việc
đếm khả thi trước khi viết chốt trước trả công.

---

# Đợt HAB: lần thử thứ ba, cũng không mạnh hơn đều, nhưng nó sửa lại tiêu chí của cả vòng cung

Viết 13:07 ngày 14/12/2026. Chốt trước ở `PREREGISTRATION_HAB.md`, không sửa sau khi chạy.

**Kết quả đầu dòng.** Tăng cường gradient ngay trên hàm hợp lý có kiểm duyệt, đạo hàm tự viết và đã
kiểm bằng sai phân số, **không** cho mô hình mạnh hơn đều: log hợp lý trên tập giữ lại chỉ tốt lên ở
**4 trên 10** thuốc. Theo quy tắc đọc đã chốt, ba hướng độc lập đã thử và đều thất bại, nên giới hạn
này giờ là **kết quả**, không còn là việc chưa làm.

**Nhưng nó khác hai lần trước ở một chỗ quyết định**, và chỗ ấy sửa lại tiêu chí của cả vòng cung.

## Tăng cường KHÔNG nới tập, và giá của nó rẻ

| | tỉ lệ bề rộng so với nền | giá mỗi đơn vị bỏ sót |
|---|---|---|
| trọng số cân bằng lớp | 1,067 | **0,027** |
| **tăng cường gradient** | **1,011** | **0,053** |
| gộp chéo dòng cộng trọng số | 1,247 | 0,237 |
| bỏ giả định tỉ lệ odds | 1,922 | 0,677 |

Bốn phép chữa xếp gần như **đơn điệu** theo tỉ lệ bề rộng (tương quan hạng 0,800 trên bốn điểm, nên
là mô tả chứ không phải phép thử). Tăng cường hạ bỏ sót từ **0,1080 xuống 0,0540** mà chỉ tốn **0,3
điểm** tỉ lệ dám quyết.

Nên tiêu chí thật **không phải "mô hình hay lớp hiệu chuẩn"**. Bỏ tỉ lệ odds là sửa ở mô hình mà vẫn
mua bằng dè dặt; tăng cường cũng sửa ở mô hình mà mua bằng phân biệt. Tiêu chí là:

> **Phép chữa nào làm tập RỘNG ra thì nó mua bằng dè dặt. Phép nào không nới tập thì nó mua bằng
> phân biệt.** Và câu hỏi ấy trả lời được chỉ bằng cách in thêm một cột bề rộng.

## Chỗ tăng cường thực sự giúp, và chỗ nó hại

Lợi ích **tập trung vào một thuốc**, và đúng thuốc mà đợt HP đã chỉ ra là có tín hiệu bị bỏ phí:

| chloramphenicol | nền | tăng cường |
|---|---|---|
| log hợp lý giữ lại | am 0,8942 | **am 0,8158** |
| độ phủ hai phía | 0,8261 | **0,9124** |
| số mức | 1,4284 | 1,6379 |
| tỉ lệ bỏ sót | 0,5625 | **0,0469** |

Con số 0,0469 trùng **đúng** kết quả của trọng số cân bằng ở đợt HS. Hai cách rất khác nhau tới cùng
một điểm trên thuốc mà `floR` tách hoàn hảo.

Nhưng nó **hại** ở nơi không có cấu trúc để tìm: gentamicin log hợp lý từ am 1,0320 xuống am 1,0772
và bỏ sót từ 0,0157 lên 0,0235. Đó là lý do HAB1 trượt: 4 trên 10 chứ không 6 trên 10.

## Máy chạy đúng, và các đối chứng đều sạch

- **Đạo hàm**: kiểm bằng sai phân số trước khi chạy, lệch lớn nhất 2,6 nhân mười mũ âm bảy, tương
  quan 1,000000, đúng cho cả ba kiểu quan sát.
- **Siêu tham số** chọn trên dữ liệu tổng hợp, không dò trên đoàn hệ nghiên cứu. Trên dữ liệu tổng
  hợp không có phi tuyến, bộ ấy làm hợp lý test tệ đi chút, tức nó không tự bịa tín hiệu.
- **Máy thật sự chạy**: trung bình 170 vòng, 72 trên 74 ô dùng ít nhất một cây. Không phải trường hợp
  "không làm gì nên không hỏng".
- **Nhất quán trong**: nhánh nền khớp phép kiểm sức khoẻ với lệch **0,0000** trên cả mười thuốc, tính
  trên bản không lọc ngay từ đầu.
- **Chặn khớp quá**: 2 trên 10 thuốc, dưới nửa, không có dấu hiệu.

## Chấm

| | nội dung | tin | kết quả |
|---|---|---|---|
| HAB1 | B nâng log hợp lý ở từ 6 thuốc | 55 | **TRƯỢT**, 4 trên 10 |
| HAB2 | B nâng độ đồng thuận ở từ 6 thuốc | 40 | **TRƯỢT**, 2 trên 10 |
| HAB3 | bậc thang còn, chênh từ 0,20 | 65 | **ĐẠT**, 0,9765 trên bản không lọc |
| HAB4 | chỗ vỡ theo dòng còn | 65 | **ĐẠT**, 6 trên 10 |
| HAB5 | B không nới tập nhiều như hai lần trước | 55 | **ĐẠT**, tỉ lệ 1,011 |
| HAB6 | số vòng tăng cường lớn hơn 0 | 45 | **ĐẠT**, trung bình 170,1 |

Sáu phép thử thật, 2 sai.

HAB2 em đặt tin thấp (40) đúng vì lý do đã ghi trong chốt trước: lưới chỉ có sáu tới tám mức nên đỉnh
hiếm khi nhảy dù hợp lý cải thiện. Dự đoán ấy đúng, và nó biện minh cho việc đổi phép đo chính sang
log hợp lý.

## Nghĩa là gì

1. **Giới hạn đóng lại thành kết quả.** Ba hướng độc lập (làm giàu đặc trưng, bỏ tỉ lệ odds, tăng
   cường gradient) đều không cho mô hình mạnh hơn **đều**. Bài viết đúng như vậy vào phần Giới hạn.
2. **Nhưng tiêu chí của vòng cung sắc hơn.** Câu cũ gán sự khác nhau cho "mô hình so với hiệu chuẩn",
   và đợt này bác câu ấy: hai phép chữa cùng ở mô hình mà một mua dè dặt, một mua phân biệt. Câu đúng
   là **nới tập hay không nới tập**, và nó kiểm được bằng một cột.
3. **Và có một chỗ tăng cường đáng dùng.** Ở thuốc có cấu trúc thật để tìm, nó đạt đúng kết quả của
   trọng số cân bằng mà gần như không tốn gì. Một bản triển khai thực tế có thể bật nó theo từng
   thuốc, dựa trên chính log hợp lý trên tập giữ lại trong nội bộ tập huấn luyện.

**Còn mở:** chưa biết chọn bật tăng cường theo từng thuốc, bằng log hợp lý nội bộ, có giữ được phần
lợi mà tránh được phần hại không. Đó là một đợt chốt trước rõ ràng và nên làm tiếp.
