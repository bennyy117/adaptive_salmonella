# Tiền đăng ký đợt HP: lỗi nằm ở đặc trưng hay ở phương pháp

Viết **06:44 ngày 14/12/2026** (đã chạy `date`). Viết **trước khi chạy bất kỳ mô hình nào**. Dữ liệu là
**Salmonella**.

## Vì sao đợt này

Đợt HO cho thấy cận trên bỏ sót ca kháng theo một bậc thang rõ: nalidixic acid **100%**, chloramphenicol
**56,3%**, cefoxitin 2,3%, amoxicillin clavulanate 1,4%, gentamicin 1,6%. Và nó bám theo chuyện kháng
thuốc có phổ biến không.

Nhưng chưa biết vì sao. Có hai khả năng khác hẳn nhau:

- **Lỗi đặc trưng**: họ gene mắc phải không mang cơ chế kháng của thuốc ấy, nên **không mô hình nào** làm
  được. Với nalidixic acid thì điều này rất có lý, vì kháng quinolone do đột biến QRDR.
- **Lỗi phương pháp**: đặc trưng có tín hiệu, nhưng đường ống thứ tự cộng conformal **phí mất** nó, vì nó
  tối ưu cho MIC chứ không cho ranh giới nhạy kháng.

Hai khả năng ấy dẫn tới hai việc hoàn toàn khác nhau, nên phải tách ra trước khi làm gì tiếp.

## Cách làm, chốt trước

Dựng một **bộ phân loại nhị phân thẳng**: hồi quy logistic có phạt trên đúng ma trận họ gene đã dùng, dự
đoán kháng hay không, cùng lối chia theo serovar, cùng tập dữ liệu. Không có mô hình thứ tự, không có
conformal.

Đo **độ nhạy ở độ đặc hiệu 95%**, tức trong điều kiện chỉ báo động giả 5% thì bắt được bao nhiêu phần ca
kháng. Đây là thước đo so sánh được với "tỉ lệ ca kháng bị bỏ sót" của đợt HO.

Năm thuốc có từ 20 ca kháng: nalidixic acid, chloramphenicol, cefoxitin, amoxicillin clavulanate,
gentamicin.

## Sáu dự đoán

| mã | dự đoán | tin |
|---|---|---:|
| **HP1** | Ở ba thuốc đợt HO làm tốt (gentamicin, amox clav, cefoxitin), độ nhạy ở độ đặc hiệu 95% đạt **từ 0,80**, ở **cả ba** | 70 |
| **HP2** | Ở **nalidixic acid**, độ nhạy ở độ đặc hiệu 95% **dưới 0,30**, tức đặc trưng không mang cơ chế | 70 |
| **HP3** | Ở **chloramphenicol**, độ nhạy ở độ đặc hiệu 95% đạt **từ 0,60**, tức đặc trưng CÓ tín hiệu mà đường ống phí mất | 55 |
| **HP4** | Qua năm thuốc, độ nhạy của bộ phân loại tương quan hạng với "một trừ tỉ lệ bỏ sót" của HO ở mức **từ 0,7** | 65 |
| **HP5** | Ở nalidixic acid, **không** họ gene nào có tương quan tuyệt đối với nhãn kháng vượt **0,30** | 60 |
| **HP6** | Ở chloramphenicol, **có** ít nhất một họ gene tương quan tuyệt đối vượt **0,30** | 65 |

**HP3 là câu quyết định.** Nếu đạt thì lỗi là lỗi phương pháp và sửa được; nếu trượt thì cả hai thuốc hỏng
đều là lỗi đặc trưng, và phải đi tìm đặc trưng khác chứ không chỉnh thuật toán nữa.

## Quy tắc rỗng, chốt trước

- Một thuốc chỉ vào phép tính nếu có từ **20** ca kháng và từ **200** quan sát, và từ **5** fold dùng
  được.
- HP4 chỉ chấm nếu có từ **4** thuốc đạt.
- Nếu dưới **3** thuốc đạt thì mọi dự đoán **không phải phép thử**.

## Quy tắc đọc, chốt trước

- Nếu **HP2 đạt và HP3 trượt** thì phải viết rằng cả hai chỗ hỏng của đợt HO là **lỗi đặc trưng**, và
  rằng chỉnh thuật toán conformal thêm nữa là vô ích. Phải nói thẳng câu đó.
- Nếu **HP3 đạt** thì phải viết rằng đường ống đang phí tín hiệu có sẵn, và việc tiếp theo là sửa đường
  ống chứ không phải tìm đặc trưng.
- Nếu **HP1 trượt** thì nghi ngờ cài đặt: ba thuốc ấy đợt HO đã làm tốt, nên bộ phân loại thẳng phải làm
  được ít nhất tương đương.
- Không được dùng đợt này để khẳng định bộ phân loại nhị phân **tốt hơn** đường ống MIC. Nó trả lời câu
  hỏi khác, và nó không cho ra MIC.
- Mọi cách đọc nghĩ ra sau khi thấy số phải ghi rõ là **hậu nghiệm**.
