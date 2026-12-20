# Đợt HN: thước đo yếu hơn gần như rỗng, và chỗ nó không rỗng thì phương pháp hỏng nặng

Tiền đăng ký `PREREGISTRATION_HN.md` (05:56 ngày 14/12/2026, giờ thật đã chạy `date`). Chấm xong 06:03
cùng ngày. **Sáu dự đoán: hai đạt, bốn trượt.**

## Câu một dòng

Đưa ca kháng trở lại bằng thước đo theo khoảng thì **96,8%** quan sát chặn trên thoả một cách **tầm
thường**, nên con số ấy không chứng minh được gì; và ở đúng một thuốc nó **không** tầm thường, nalidixic
acid, thì độ phủ trên ca kháng chỉ **0,278**.

## 1. HN5 đạt, và đó là kết quả quan trọng nhất

Em chốt trước rằng thước đo theo khoảng có thể yếu đến mức rỗng, và đặt phép thử: với quan sát **chặn
trên**, tập có thoả một cách tầm thường bằng cách chứa mức cao nhất của lưới không.

**Đạt 7 trên 7 thuốc, trung bình 0,968** không trọng số qua các thuốc, và **0,975** khi lấy trọng số theo số quan sát chặn trên. Cụ thể: amoxicillin clavulanate 1,000, streptomycin 0,993,
chloramphenicol 0,984, sulfisoxazole 0,986, gentamicin 0,989, ceftiofur 0,952, cefoxitin 0,870.

Theo quy tắc đọc đã chốt: **không được dùng độ phủ tính kèm kiểm duyệt làm bằng chứng rằng phương pháp
dùng được cho ca kháng.** Tập chứa mức cao nhất thì mọi quan sát "lớn hơn v" đều được tính là phủ, bất kể
mô hình có biết gì về ca ấy hay không.

Cũng vì vậy mà HN3 và HN6 trượt: độ phủ trên ca kháng trông đẹp (amox clav 0,958, gentamicin 0,969,
chloramphenicol 0,953) **vì nó gần như tự động**, không phải vì mô hình đúng.

## 2. Chỗ thước đo không rỗng, phương pháp hỏng nặng

Nalidixic acid là ngoại lệ duy nhất: tỉ lệ tầm thường chỉ **0,278**, thấp hơn mọi thuốc khác ba lần. Và
đúng ở đó, độ phủ trên **23 ca kháng** rơi xuống **0,278**, trong khi trên ca nhạy là 0,918.

Cơ chế thì thẳng: nalidixic acid chỉ có 1,4% ca kháng, nên mô hình học rằng gần như mọi bộ gen đều nhạy,
và tập phù hợp, vốn hiệu chuẩn chủ yếu trên bộ gen nhạy, **không bao giờ vươn tới các mức kháng**. Những
thuốc khác che được chuyện này vì tập của chúng rộng và chạm trần lưới; nalidixic acid tập hẹp nên không
che được.

Nói cách khác: thuốc duy nhất mà thước đo nói thật cũng là thuốc mà phương pháp hỏng nặng nhất. Đó là một
cảnh báo, không phải một ngoại lệ.

## 3. Chấm sáu dự đoán

| mã | dự đoán | tin | kết quả | số thật |
|---|---|---:|---|---|
| HN1 | độ phủ theo khoảng đúng danh nghĩa, từ 7 trên 10 | 55 | TRƯỢT | 6 trên 10 |
| HN2 | độ phủ theo khoảng cao hơn độ phủ chặt, từ 8 trên 10 | 85 | **TRƯỢT** | 5 trên 10 |
| HN3 | độ phủ ca kháng thấp hơn ca nhạy, từ 6 trên 8 | 70 | TRƯỢT | 3 trên 5 |
| HN4 | chéo theo dòng vẫn hơn conformal chuẩn, từ 6 trên 10 | 60 | **ĐẠT** | 7 trên 10 |
| **HN5** | ở chặn trên, tập thoả tầm thường từ 0,80, tại từ 6 trên 8 | 60 | **ĐẠT** | **7 trên 7**, trung bình 0,968 (có trọng số 0,975) |
| HN6 | chỉ xét ca kháng, độ phủ dưới 0,87, từ 4 trên 8 | 65 | TRƯỢT | 1 trên 5 |

Sáu phép thử thật, tin đặt trước dự báo 2,05 lần trượt, **trượt 4**. Lại tự tin quá mức, và chỗ sai nặng
nhất là HN2 đặt tin 85 mà trượt.

## 4. HN4 đạt: lợi thế của đợt HK sống sót

Chéo theo dòng vẫn hơn conformal chuẩn ở **7 trên 10** thuốc dưới thước đo mới, chênh lớn nhất ở
nalidixic acid (0,908 so với 0,793) và chloramphenicol (0,923 so với 0,825). Nên kết luận của đợt HK
không bị thước đo mới lật.

## 5. Vì sao HN2 trượt, dù em đặt tin 85

Em nghĩ thước đo yếu hơn thì độ phủ phải cao hơn, gần như theo định nghĩa. Sai, vì hai con số tính trên
**hai tập khác nhau**: độ phủ chặt tính trên quan sát đo chính xác, độ phủ theo khoảng tính trên **mọi**
quan sát. Thuốc nào có nhiều quan sát bị kiểm duyệt mà mô hình đoán kém ở đó thì con số thứ hai thấp hơn,
như sulfisoxazole 0,838 so với 0,916. Đây là lỗi suy luận của em, không phải lỗi dữ liệu.

## 6. Không được viết

- **Không được** dùng độ phủ tính kèm kiểm duyệt làm bằng chứng cho ca kháng. HN5 đạt 7 trên 7.
- Không được trích các con số độ phủ ca kháng ở mục 1 như thành tích; chúng gần như tự động.
- Không được nói vòng cung này đã dùng được trên lâm sàng. Ở thuốc duy nhất đo được tử tế, nó phủ
  **0,278** trên ca kháng.
- Được phép viết rằng lợi thế của chéo theo dòng sống sót qua thước đo mới (HN4, 7 trên 10).
- Mục 2 là cách đọc **hậu nghiệm**.
