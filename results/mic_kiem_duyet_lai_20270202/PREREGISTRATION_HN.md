# Tiền đăng ký đợt HN: đưa ca kháng trở lại phép thử, và hỏi xem thước đo yếu hơn có rỗng không

Viết **05:56 ngày 14/12/2026** (đã chạy `date`). Viết **trước khi chạy bất kỳ mô hình nào**. Dữ liệu là
**Salmonella**.

## Vì sao đợt này

Đợt HM làm nổ quy tắc rỗng, và chỗ nổ chỉ ra một giới hạn của cả vòng cung: mọi phép chấm độ phủ của HI,
HJ, HK, HL chỉ tính trên quan sát **đo chính xác**, mà bộ gen **kháng** thì MIC hay bị **kiểm duyệt
trên**. Đo được: **2.026 ca kháng, chỉ 416 ca đo chính xác, tức 79,5% biến mất**.

Nên các con số độ phủ của vòng cung nói về bộ gen phần lớn là **nhạy**, và chưa nói gì về bộ gen kháng.
Đợt này sửa đúng chỗ đó.

## Cách làm, chốt trước

Chấm trên **mọi** quan sát, kể cả bị kiểm duyệt. Định nghĩa phủ cho quan sát bị kiểm duyệt:

- đo chính xác ở mức `j`: tập phải **chứa** mức `j`.
- chặn dưới, ghi `nhỏ hơn hoặc bằng v` ở mức `j`: tập phải chứa **ít nhất một** mức từ `j` trở xuống.
- chặn trên, ghi `lớn hơn v` ở mức `j`: tập phải chứa **ít nhất một** mức trên `j`.

Đây là thước đo **yếu hơn** phép chấm cũ, vì khoảng quan sát rộng hơn một điểm. Câu hỏi then chốt của đợt
này là nó có **yếu đến mức rỗng** không.

Hai nhánh: conformal **chéo theo dòng** (nhánh thắng của HK) và conformal **chuẩn**, cùng chia theo
serovar, mức danh nghĩa 0,90.

## Sáu dự đoán

| mã | dự đoán | tin |
|---|---|---:|
| **HN1** | Tính cả kiểm duyệt, độ phủ của nhánh chéo trong 0,03 quanh 0,90 ở **từ 7 trên 10** thuốc | 55 |
| **HN2** | Độ phủ theo khoảng **cao hơn** độ phủ đo chính xác ở **từ 8 trên 10** thuốc | 85 |
| **HN3** | Độ phủ trên bộ gen **kháng** **thấp hơn** trên bộ gen nhạy, ở **từ 6 trên 8** thuốc có từ 20 ca kháng | 70 |
| **HN4** | Chéo theo dòng vẫn hơn conformal chuẩn ở **từ 6 trên 10** thuốc dưới thước đo mới | 60 |
| **HN5** | Ở quan sát **chặn trên**, tập thoả tiêu chí một cách tầm thường (luôn chứa mức cao nhất) ở **từ 0,80** số quan sát ấy, tại **từ 6 trên 8** thuốc có từ 20 quan sát chặn trên | 60 |
| **HN6** | Chỉ xét bộ gen **kháng**, độ phủ dưới 0,87 ở **từ 4 trên 8** thuốc đạt | 65 |

**HN5 là câu then chốt.** Nếu nó đạt thì thước đo theo khoảng gần như **rỗng** ở phần kiểm duyệt trên, và
mọi con số độ phủ tính kèm kiểm duyệt đều phải đọc lại với cảnh báo ấy. **HN3 và HN6 là hai câu nói về
chỗ dùng được**: nếu mô hình phủ kém đúng ở ca kháng thì nó chưa dùng được trên lâm sàng.

## Quy tắc rỗng, chốt trước

- Vẫn mười thuốc của đợt HI. Một ô chỉ vào phép tính nếu tập chấm có từ **20** quan sát.
- HN3 và HN6 chỉ tính ở thuốc có từ **20** ca kháng trong tập chấm; HN5 chỉ tính ở thuốc có từ **20**
  quan sát chặn trên.
- Mỗi thuốc phải có từ **5** ô dùng được ở cả hai nhánh.
- Nếu dưới **5** thuốc đạt cho một dự đoán thì dự đoán ấy **không phải phép thử**.

## Quy tắc đọc, chốt trước

- Nếu **HN5 đạt** thì phải viết rõ rằng thước đo theo khoảng **gần như rỗng** ở phần chặn trên, và **không
  được** dùng độ phủ tính kèm kiểm duyệt làm bằng chứng rằng phương pháp dùng được cho ca kháng.
- Nếu **HN3 hoặc HN6 đạt**, tức mô hình phủ kém ở ca kháng, thì phải viết rằng cả vòng cung HI tới HN
  **chưa dùng được** cho nhóm bệnh nhân quan trọng nhất, và nói rõ con số.
- Nếu **HN4 trượt** thì phải viết rằng lợi thế của đợt HK **không sống sót** khi tính cả kiểm duyệt.
- Không được dùng thước đo yếu để thay thước đo chặt. Phải báo **cả hai** ở mọi chỗ trích.
- Mọi cách đọc nghĩ ra sau khi thấy số phải ghi rõ là **hậu nghiệm**.
