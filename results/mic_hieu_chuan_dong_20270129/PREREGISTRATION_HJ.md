# Tiền đăng ký đợt HJ: hiệu chuẩn trên một dòng bị giữ lại, thay vì trên một lát cắt ngẫu nhiên

Viết **04:47 ngày 14/12/2026** (đã chạy `date`). Viết **trước khi chạy bất kỳ mô hình nào**. Dữ liệu là
**Salmonella**.

## Vì sao đợt này, và vì sao KHÔNG đi tìm nguyên nhân nữa

Đợt HI dựng được một lớp hiệu chuẩn cho độ phủ đúng danh nghĩa **10 trên 10** thuốc khi chia ngẫu nhiên,
nhưng tụt ở **9 trên 10** khi chia theo dòng, sâu nhất là nalidixic acid âm 0,139.

Em đã thử **ba** cách giải thích chỗ tụt ấy, trên cùng mười điểm, và **không cách nào đứng**: R bình
phương của gene cho Pearson cộng 0,434, độ lệch nền giữa các dòng cho cộng 0,013, tỉ số lệch trên độ tán
cho âm 0,103. Cách thêm đặc trưng QRDR thì **không chạy được**, vì trong đoàn hệ có MIC phòng thí nghiệm
chỉ 17 bộ gen mang thay thế QRDR kinh điển và chỉ 1,4% kháng nalidixic.

Nên đợt này **bỏ hẳn việc đi tìm nguyên nhân**, và thay vào đó sửa cái có thể sửa mà không cần biết
nguyên nhân.

## Thay đổi kiến trúc, chốt trước

Conformal chuẩn hiệu chuẩn trên một **lát cắt ngẫu nhiên** của tập huấn luyện. Lát ấy chứa đúng những
dòng đã có trong tập huấn luyện, nên điểm lệch của nó chỉ phản ánh biến thiên **trong dòng**. Khi triển
khai gặp một dòng mới, ngưỡng ấy lạc quan.

Đổi một chỗ: **hiệu chuẩn trên một serovar bị giữ lại khỏi tập huấn luyện**, chứ không trên lát ngẫu
nhiên. Khớp mô hình trên sáu serovar, hiệu chuẩn trên serovar thứ bảy, chấm trên serovar thứ tám. Điểm
lệch khi ấy đã mang sẵn biến thiên **giữa các dòng**. Đó là thay đổi duy nhất. Mức danh nghĩa vẫn 0,90,
điểm lệch vẫn chịu được kiểm duyệt, chấm vẫn chỉ trên quan sát đo chính xác.

Nền so sánh là **đúng các con số của đợt HI**, không chạy lại.

## Sáu dự đoán

| mã | dự đoán | tin |
|---|---|---:|
| **HJ1** | Hiệu chuẩn theo dòng **nâng** độ phủ dưới lối chia dòng ở **từ 8 trên 10** thuốc | 75 |
| **HJ2** | Nalidixic acid lên **từ 0,87** (đợt HI: 0,774) | 60 |
| **HJ3** | Số thuốc nằm trong 0,03 quanh 0,90 lên **từ 7 trên 10** (đợt HI: 4 trên 10 khi chia theo dòng) | 55 |
| **HJ4** | Cái giá là bề rộng: bề rộng tập **tăng** ở **từ 8 trên 10** thuốc | 80 |
| **HJ5** | Thuốc được nâng độ phủ nhiều nhất cũng là thuốc phình bề rộng nhiều nhất, tương quan hạng **từ 0,5** | 55 |
| **HJ6** | Dù đã sửa, fold Kentucky của nalidixic acid **vẫn dưới 0,87**, vì đó là lệch nền mà không phép hiệu chuẩn nào thấy trước được | 50 |

**HJ1 là câu chính.** HJ6 là câu nói rằng phép sửa này chỉ sửa được một phần.

## Quy tắc rỗng, chốt trước

- Vẫn mười thuốc của đợt HI. Một ô chỉ vào phép tính nếu tập chấm có từ **20** quan sát đo chính xác và
  serovar dùng để hiệu chuẩn có từ **40**.
- Mỗi thuốc phải có từ **5** ô dùng được, nếu không thì thuốc ấy ra khỏi mọi phép chấm.
- Nếu dưới **5** thuốc đạt thì dự đoán ấy **không phải phép thử**.
- HJ6 chỉ chấm nếu ô Kentucky của nalidixic acid có từ 20 quan sát đo chính xác.

## Quy tắc đọc, chốt trước

- Nếu **HJ1 trượt**, tức hiệu chuẩn theo dòng không nâng được độ phủ, thì phải viết rằng **chỗ vỡ không
  nằm ở cách hiệu chuẩn**, và không được đề xuất cách này.
- Nếu HJ1 đạt mà **HJ4 trượt**, tức độ phủ lên mà bề rộng không tăng, thì phải nghi ngờ cài đặt và đi
  kiểm trước khi mừng: không có bữa trưa miễn phí ở đây.
- Nếu **HJ3 trượt** thì chỉ được nói phép sửa **giảm** mức vỡ, không được nói nó **chữa khỏi**.
- Không được quay lại giải thích nguyên nhân chỗ vỡ bằng dữ liệu này nữa. Ba lần thử đã hết phần tin cậy
  của mười điểm ấy. Muốn hỏi nguyên nhân thì phải hỏi trên dữ liệu khác.
- Mọi cách đọc nghĩ ra sau khi thấy số phải ghi rõ là **hậu nghiệm**.

## Bổ sung lúc 04:48, vẫn trước khi chạy: đối chứng cùng cỡ

Nhánh mới khớp trên sáu serovar còn đợt HI khớp trên bảy, nên nếu chỉ so với HI thì lẫn cả chuyện cỡ tập
huấn luyện. Thêm **đối chứng trộn**: tập hiệu chuẩn **cùng kích thước**, nhưng rút ngẫu nhiên từ mọi
serovar không được chấm, nên tập huấn luyện cũng cùng cỡ. Hai nhánh khi ấy chỉ khác nhau đúng một chuyện:
tập hiệu chuẩn là **một dòng** hay **trộn nhiều dòng**.

Mọi dự đoán HJ1 tới HJ5 từ đây chấm **so với nhánh trộn**, không so với số của đợt HI. HJ2 vẫn chấm theo
ngưỡng tuyệt đối 0,87, và HJ3 vẫn theo ngưỡng tuyệt đối 0,03 quanh 0,90.
