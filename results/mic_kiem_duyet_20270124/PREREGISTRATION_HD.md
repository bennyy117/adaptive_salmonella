# Tiền đăng ký đợt HD: hai cách tính essential agreement, và một nhánh thứ tự

Giờ máy khi viết tệp này: **01:36 ngày 14/12/2026**, lấy từ `stat` của chính tệp này. Viết **trong khi**
đợt HC còn đang chạy.

> **Tự đính chính, viết lúc 01:38 cùng ngày.** Bản đầu của tệp này ghi "02:20", là giờ em **ước lượng**
> chứ không chạy `date`. Giờ thật khi viết là 01:36. Đây đúng lỗi sổ phương pháp đã ghi sau các đêm 41
> tới 48, và em lặp lại nó. Giờ đã sửa theo thời gian tạo tệp.

## 0. Khai đầy đủ những gì em đã thấy trước khi viết tệp này

Em đã xem kết quả của **bốn trên mười bốn** thuốc trong đợt HC (amoxicillin clavulanate, ampicillin,
azithromycin, và một phần cefoxitin). Những gì em đã thấy:

- Ở ampicillin (kiểm duyệt 0,875): nhánh ngây thơ B2 cho EA 0,933 nhưng trúng khoảng 0,335; nhánh có
  kiểm duyệt M1 cho EA 0,460 nhưng trúng khoảng 0,840. Hai thước đo **xếp hạng ngược nhau**.
- Ở azithromycin (kiểm duyệt 0,003): khoảng cách ấy gần như biến mất.
- Hằng số hợp lý B0 cho EA rất thấp, có lúc bằng 0.

Nên các dự đoán dưới đây **không mù**, và em ghi rõ cái nào suy được từ bốn thuốc ấy.

Và một điều em học được từ tra y văn, **sau khi** chốt HC: ISO 20776-2 và gói `MIC` của R **có sẵn** cách
tính essential agreement khoan dung với giá trị bị kiểm duyệt (`tolerate_leq`, `tolerate_matched_censoring`).
Nên luận điểm của đêm nay **không** phải "essential agreement hỏng", vì ngành đã biết. Luận điểm đúng là:
**bản mà các bài học máy báo cáo là bản chặt**, và trên panel kiểm duyệt nặng, bản chặt xếp hạng mô hình
**ngược** với bản khoan dung và ngược với hợp lý.

## 1. Hai cách tính, định nghĩa chốt ở đây

Với `t` là log2 của giá trị ghi, và khoảng thật suy từ dấu kiểm duyệt:

| cách ghi | khoảng thật | EA **chặt** | EA **khoan dung** |
|---|---|---|---|
| chính xác `v` | `(t-1, t]` | `|p - t| <= 1` | `|p - t| <= 1` |
| `<= v` | `(-vô cực, t]` | `|p - t| <= 1` | `p <= t + 1` |
| `> v` | `(t, +vô cực)` | `|p - t| <= 1` | `p >= t - 1` |

EA khoan dung là: giá trị dự đoán nằm trong vòng một bậc pha loãng của **một giá trị nào đó** thuộc tập
mà số đo cho phép. Đây là tinh thần của ISO 20776-2, viết lại cho rõ.

## 2. Nhánh mới M2, mô hình thứ tự có kiểm duyệt

M1 của đợt HC dùng Gauss. Nhưng MIC ở đây chỉ có 5 tới 9 bậc rời rạc và phân bố thường **hai đỉnh**
(ampicillin: 60,6 phần trăm ghi `<= 1`, 26,5 phần trăm ghi `> 32`). Một Gauss đơn đỉnh không tả được
hình đó, nên một phần thiệt của M1 là **sai dạng mô hình**, không phải do phép kiểm duyệt.

M2 bỏ giả thiết Gauss: hồi quy thứ tự logit tích luỹ trên chính các bậc của lưới, kiểm duyệt vào thẳng
hàm hợp lý bằng cách cộng xác suất của các bậc mà số đo cho phép. Mã: `code/gr1_mic/mo_hinh_thu_tu.py`,
viết xong **trước** tệp này và chưa chạy lượt nào.

Dự đoán điểm của M2 lấy bằng **kỳ vọng** trên lưới; bậc có xác suất lớn nhất được báo kèm.

## 3. Dự đoán

| mã | dự đoán | tin | ghi chú |
|---|---|---|---|
| HD1 | Trên 14 thuốc, EA chặt và EA khoan dung xếp hạng B2 với M1 **ngược nhau** ở từ **6** thuốc | 70 | suy được một phần từ 4 thuốc đã thấy |
| HD2 | Hiệu giữa EA khoan dung và EA chặt của **M1** tương quan dương với tỉ lệ kiểm duyệt, r từ **0,6** | 75 | suy được một phần |
| HD3 | M2 hơn M1 trên log hợp lý ở từ **10 trên 14** thuốc | 70 | chưa thấy gì, Gauss sai dạng là lý lẽ tiên nghiệm |
| HD4 | M2 hơn M1 trên EA **chặt** ở từ **10 trên 14** thuốc | 65 | chưa thấy gì |
| HD5 | Trên EA **khoan dung**, bảng tra B1 **không còn** hơn cả B2 lẫn M2 ở từ 10 thuốc | 50 | chưa thấy gì |
| HD6 | Mô hình đã triển khai B3 đứng đầu EA **chặt** ở từ **10 trên 14** thuốc | 80 | trong mẫu, nên gần như chắc |
| HD7 | Trên **log hợp lý**, B3 **không** đứng đầu ở từ 7 thuốc | 55 | chưa thấy gì |

## 4. Quy tắc đọc, chốt trước

- HD1 và HD2 là **lõi của đêm**. Nếu cả hai đạt thì câu được phép viết là: trên panel kiểm duyệt nặng,
  con số essential agreement mà các bài học máy báo cáo phụ thuộc vào quy ước tính toán nhiều tới mức nó
  đảo thứ hạng hai mô hình, và mức đảo đi theo tỉ lệ kiểm duyệt.
- Nếu HD3 đạt mà HD4 **trượt** thì câu phải viết là: sửa dạng mô hình chữa được phần hợp lý nhưng không
  chữa được phần EA chặt, tức chỗ hỏng nằm ở **thước đo**, không nằm ở mô hình.
- Nếu HD3 **trượt** thì phải nghi phép cài M2 trước khi nghi lý lẽ, và phải chạy đối chứng trên dữ liệu
  sinh ra từ chính mô hình thứ tự.
- Không được viết rằng đợt này phát minh ra EA khoan dung: ISO 20776-2 và gói `MIC` của R đã có.
- Không được viết rằng phép khớp có kiểm duyệt là mới: y văn Klebsiella đã có.
- Mọi câu về B3 phải kèm "trong mẫu".

## 5. Phải báo dù kết quả thế nào

Cả ba thước đo cho cả sáu nhánh trên cả 14 thuốc; tỉ lệ kiểm duyệt từng thuốc; biên độ qua tám lần bỏ
serovar; và danh sách thuốc mà M2 không hội tụ, nếu có.
