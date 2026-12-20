# Tiền đăng ký đợt HK: gộp điểm lệch từ nhiều dòng, thay vì tin vào một dòng

Viết **05:04 ngày 14/12/2026** (đã chạy `date`). Viết **trước khi chạy bất kỳ mô hình nào**. Dữ liệu là
**Salmonella**.

## Vì sao đợt này

Đợt HJ thử hiệu chuẩn trên **một** serovar bị giữ lại và nó **tệ hơn** cách trộn: 4 trên 10 thuốc đúng
danh nghĩa so với 8 trên 10. Lý do đo được trực tiếp, đúng ở **10 trên 10** thuốc với cỡ mẫu khớp nhau:
ngưỡng từ một dòng **tản hơn 1,73 lần** (ciprofloxacin 5,39 lần). Một dòng không cho ta biến thiên giữa
các dòng, nó cho ta đặc thù của đúng dòng ấy.

Nên đợt này giữ ý tưởng, bỏ chỗ hỏng: **gộp điểm lệch từ bảy dòng giữ lại** rồi mới lấy phân vị.

## Ba nhánh, chốt trước

Với serovar đem chấm là S, bảy serovar còn lại là T.

- **A, ngẫu nhiên**: khớp trên một phần của T, hiệu chuẩn trên lát cắt ngẫu nhiên còn lại của T. Đây là
  conformal chuẩn, và là cách đợt HI đã dùng.
- **B, chéo theo dòng**: với mỗi `t` trong T, khớp trên `T trừ t` rồi chấm điểm lệch trên `t`. **Gộp cả
  bảy bộ điểm lệch** rồi lấy phân vị. Mô hình đem dự đoán khớp trên toàn bộ T. Đây là cấu trúc conformal
  chéo chuẩn trong y văn, chỗ mới chỉ là chia theo **dòng** thay vì chia ngẫu nhiên.
- **C, một dòng**: lấy thẳng từ đợt HJ, đã biết là tệ.

Mức danh nghĩa 0,90. Điểm lệch vẫn là một trừ khối xác suất đặt lên khoảng quan sát được. Chấm vẫn chỉ
trên quan sát đo chính xác.

## Sáu dự đoán

| mã | dự đoán | tin |
|---|---|---:|
| **HK1** | B hơn C (một dòng) về độ phủ, ở **từ 8 trên 10** thuốc | 70 |
| **HK2** | B đạt **từ 7 trên 10** thuốc nằm trong 0,03 quanh 0,90 | 60 |
| **HK3** | B hơn A (ngẫu nhiên) về độ phủ, ở **từ 6 trên 10** thuốc | 50 |
| **HK4** | Ngưỡng của B **lớn hơn** của A ở **từ 8 trên 10** thuốc | 70 |
| **HK5** | Bề rộng của B **lớn hơn** của A ở **từ 8 trên 10** thuốc | 70 |
| **HK6** | Fold Kentucky của nalidixic acid vẫn **dưới 0,87** ở nhánh B | 65 |

**HK3 là câu quan trọng nhất**: nó hỏi thẳng rằng thông tin giữa các dòng có giúp gì không, một khi đã
khử được phần nhiễu. HK1 chỉ hỏi rằng gộp có tốt hơn không gộp.

## Ghi riêng về hiệu chuẩn tin cậy của chính em

Đợt HJ em đặt tin trung bình 62,5, dự báo 2,25 lần trượt, mà **trượt 5 trên 6**. Đó là lần tự tin quá
mức rõ nhất nhiều đêm nay. Em đã hạ tin của đợt này so với mức em định đặt ban đầu: HK1 từ 80 xuống 70,
HK4 và HK5 từ 75 xuống 70.

## Quy tắc rỗng, chốt trước

- Vẫn mười thuốc của đợt HI. Một ô chỉ vào phép tính nếu tập chấm có từ **20** quan sát đo chính xác.
- Nhánh B chỉ tính nếu gộp được từ **5** dòng và tổng điểm lệch từ **100**.
- Mỗi thuốc phải có từ **5** ô dùng được ở **cả ba** nhánh, nếu không thì thuốc ấy ra khỏi mọi phép chấm.
- Nếu dưới **5** thuốc đạt thì dự đoán ấy **không phải phép thử**.

## Quy tắc đọc, chốt trước

- Nếu **HK1 trượt**, tức gộp cũng không hơn một dòng, thì phải viết rằng **chia hiệu chuẩn theo dòng là
  một hướng chết**, và dừng hẳn hướng này.
- Nếu HK1 đạt mà **HK3 trượt**, tức gộp chỉ cứu được chỗ HJ làm hỏng chứ không hơn conformal chuẩn, thì
  phải viết đúng như vậy: **thông tin giữa các dòng không thêm gì**, và conformal chuẩn vẫn là lựa chọn
  nên dùng vì nó rẻ hơn.
- Nếu **HK4 hoặc HK5 trượt** trong khi HK3 đạt thì phải nghi ngờ cài đặt: độ phủ không thể lên mà ngưỡng
  và bề rộng đều không đổi.
- **Không được** quay lại giải thích nguyên nhân chỗ vỡ ở nalidixic acid bằng dữ liệu này. Ba lần thử ở
  đợt HI đã hết phần tin cậy của mười điểm ấy.
- Mọi cách đọc nghĩ ra sau khi thấy số phải ghi rõ là **hậu nghiệm**.
