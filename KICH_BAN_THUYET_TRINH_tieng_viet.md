> **Đính chính 29/11/2026:** các kết quả trên "toàn bộ nhãn" của cohort ngoài trong tệp này dùng nhãn mà 75,9% là dự đoán của mô hình XGBoost của BV-BRC, không phải đo; nhóm "(unknown)" / "nhãn trộn phương pháp" chính là nhóm đó. Kết quả trên nhãn broth không bị ảnh hưởng. Xem `results/SUMMARY_20261129_VI.md`.

# Kịch bản thuyết trình — Deck `FINAL_merged_27_28.pptx` (14 slide)

*Viết để nói, không đọc nguyên văn. Vào thẳng vấn đề. Khoảng 10–11 phút.
Phần trong [ngoặc vuông] là gợi ý chuyển slide, không đọc lên.*

---

## Slide 1 — Tiêu đề và tóm tắt 26 slide đầu
Em chào thầy cô và các bạn. Hôm nay em báo cáo phần làm tiếp của dự án: dùng máy đọc bộ gen vi khuẩn Salmonella để đoán kháng sinh nào còn dùng được.

Em nhắc nhanh 26 slide trước. Lúc đó em đi theo cách của bài báo gốc: lấy dữ liệu gen có hay không của hơn một nghìn mẫu Typhimurium, rồi thử nhiều kỹ thuật máy học, từ chọn đặc trưng, ensemble, mô hình đồ thị, đến kiểm định thống kê và hiệu chuẩn. Độ chính xác nội bộ lên 98 đến 99 phần trăm. Nhưng dữ liệu chỉ có một dòng họ và gần như cùng một dòng, nên thử cách nào kết quả cũng dừng ở một mức, không lên thêm.

Vì vậy phần hôm nay em làm tiếp một bước mà bài báo và 26 slide đó chưa làm: kiểm tra xem mô hình có dùng được cho những dòng họ vi khuẩn khác, chưa từng gặp, hay không.

[Chuyển slide 2]

---

## Slide 2 — Khoảng trống của bài báo gốc
Bài báo gốc có ba khoảng trống.

Thứ nhất, họ báo cáo 95 phần trăm, nhưng toàn bộ mẫu chỉ là một dòng họ Typhimurium và chỉ chia dữ liệu một lần. Tức là học trên một dòng rồi kiểm tra cũng trên chính dòng đó, nên không biết có dùng được cho dòng khác mà bệnh viện hay gặp hay không.

Thứ hai, cách mô tả gen chỉ là có hay không, không ghi được đột biến điểm, mà đột biến điểm lại là cơ chế chính gây kháng nhóm fluoroquinolone.

Thứ ba, bản thân con số chính xác và cái nhãn kháng với nhạy cũng chưa ai kiểm lại xem có đáng tin không. Ba chỗ này là thứ em làm tiếp.

[Chuyển slide 3]

---

## Slide 3 — Dữ liệu và phương pháp
Về dữ liệu, em tải thêm hơn 2 nghìn 6 trăm bộ gen của 8 dòng họ khác, kèm kết quả kháng sinh đồ thật.

Cách đánh giá chặt hơn: em để riêng hẳn một dòng họ ra, không cho mô hình học, chỉ đem test ở cuối, giống thi đề chưa từng ôn. Em cũng so nhiều cách mô tả gen: gen có hay không của bài báo, đặc trưng theo cơ chế, k-mer, và pan-genome.

Nhãn thì ưu tiên loại đo bằng phương pháp chuẩn nhất; với fluoroquinolone em tải trình tự thật của gen gyrA và parC để đọc đột biến; và mọi kết quả đều chạy kiểm định thống kê, kèm sai số lâm sàng.

[Chuyển slide 4]

---

## Slide 4 — Kết quả 1: Chuyển sang 8 dòng họ chưa từng gặp
Kết quả chính: học trên Typhimurium rồi đoán cho hơn 2 nghìn 6 trăm vi khuẩn của 8 dòng họ mới, mô hình đạt trung bình khoảng 93 phần trăm, AUC 0 phẩy 96.

Đường nét đứt là mức 95 phần trăm của bài báo, nhưng đó là đo trong cùng một dòng; còn đây là trên dòng chưa từng gặp, khó hơn nhiều. Đây là năng lực tổng quát hóa mà bài báo chưa chứng minh.

[Chuyển slide 5]

---

## Slide 5 — Kết quả 2: Ổn định trên mọi dòng họ
Và không phải chỉ cao ở mức trung bình rồi vài dòng gánh. Bảng này cho thấy độ chính xác giữ trong khoảng 0 phẩy 74 đến 1 trên cả 8 dòng họ và cả 7 thuốc. Mấy ô thấp hơn, màu vàng, chủ yếu là thuốc sulfonamide, lát nữa em quay lại chỗ đó.

[Chuyển slide 6]

---

## Slide 6 — Kết quả 3: Bền với cấu trúc quần thể
Một vấn đề hay gặp là mô hình dựa vào dòng dõi vi khuẩn chứ không học đúng cơ chế. Nên em ép nó phải tổng quát qua các dòng khác nhau. Kết quả: cách mô tả theo cơ chế, cột giữa, tụt điểm ít hơn hẳn cách gen có hay không của bài báo, cột trái; còn tra cứu theo luật, cột phải, thì gần như không đổi. Nghĩa là mô tả theo cơ chế vững hơn, ít bị dòng dõi đánh lừa.

[Chuyển slide 7]

---

## Slide 7 — Kết quả 4: Fluoroquinolone cần đọc trình tự
Kháng fluoroquinolone là do đột biến điểm trong gen, mà gen có hay không thì không thấy được đột biến. Khi em đọc trình tự thật: vi khuẩn có đột biến thì tỉ lệ kháng là 0 phẩy 97, không có thì chỉ 0 phẩy 09, gần như là điều kiện bắt buộc.

Nhưng bên phải cho thấy tỉ lệ này khác nhau theo dòng họ: vài dòng như Anatum gần như không kháng do đột biến, nên chắc còn nguyên nhân khác, hoặc do nhãn. Cái này lát nữa thành một kết quả riêng.

[Chuyển slide 8]

---

## Slide 8 — Kết quả 5: Cách mô tả gen quan trọng nhất
Em so ba cách mô tả gen trên toàn bộ dữ liệu. Cách theo cơ chế, đã được chọn lọc sẵn, cho kết quả tốt nhất, hơn k-mer băm nhỏ và hơn hẳn pan-genome thô, cả hai khác biệt đều qua kiểm định.

Bài học là chọn đúng cách mô tả dữ liệu còn quan trọng hơn chọn thuật toán mạnh.

[Chuyển slide 9]

---

## Slide 9 — Kết quả 6: Thất bại nằm ở ngưỡng quyết định
Khi gặp dòng lạ điểm tụt, dễ nghĩ là mô hình kém đi. Nhưng khả năng phân biệt kháng với nhạy, cột cam, gần như không đổi; cái tụt là điểm F1, và tỉ lệ bỏ sót ca kháng, cột đỏ, tăng mạnh. Nghĩa là mô hình không kém đi, nó chỉ đặt sai cái ngưỡng quyết định, như cái cân vẫn tốt nhưng lệch vạch số 0.

Bên phải: chỉ cần khoảng 50 mẫu của dòng mới để chỉnh lại ngưỡng, tỉ lệ bỏ sót giảm từ 0 phẩy 90 xuống 0 phẩy 26. Một cách sửa khá rẻ.

[Chuyển slide 10]

---

## Slide 10 — Kết quả 7: Kháng không giải thích được, thật ra do công cụ cũ
Lâu nay có chuyện nhiều vi khuẩn kháng thuốc mà không tìm thấy gen nào gây ra, nhiều người cho là cơ chế mới. Em kiểm kỹ: với 6 trên 7 thuốc, gen đã biết giải thích được 96 đến 100 phần trăm, gần như không thiếu gì.

Thuốc còn lại là sulfonamide, và thật ra gen kháng vẫn nằm trong bộ gen, chỉ là phần mềm dò gen bản cũ năm 2019 không tìm ra. Em chạy lại bằng phần mềm bản 2026, nó tìm ra ngay 51 trên 55 ca, khớp 100 phần trăm. Gen luôn ở đó, công cụ cũ không thấy thôi.

[Chuyển slide 11]

---

## Slide 11 — Kết quả 8: Nhãn trộn phương pháp gây sai lệch
Một nguồn sai nữa nằm ở cái nhãn. Dữ liệu gom từ nhiều phòng lab với nhiều cách đo; mấy cách kém chính xác làm tỉ lệ kháng cao hơn thật 2 đến 3 lần. Khi em chỉ giữ nhãn đo bằng cách chuẩn, mấy ca kháng khác thường như Anatum với NAL hay Kentucky với CIP gần như biến mất. Vậy là do cách đo, không phải do sinh học.

[Chuyển slide 12]

---

## Slide 12 — Nói thẳng những gì KHÔNG hiệu quả
Không phải cái gì em thử cũng được. Mô hình đồ thị phức tạp không hơn cách đơn giản, thử nhiều kiểu đều vậy. Một ý tưởng khai thác kháng chéo lúc đầu trông có lợi, nhưng kiểm bằng nhãn sạch thì lợi ích không còn, chỉ là nhiễu. Thậm chí có phỏng đoán của chính em cũng bị dữ liệu bác bỏ nên em bỏ đi.

Em nghĩ nói rõ cái không được cũng quan trọng, để biết chỗ nào máy học thật sự có ích.

[Chuyển slide 13]

---

## Slide 13 — Kết luận: so với bài báo
So với bài báo và 26 slide trước, em làm được bốn việc. Một, đoán được cho 8 dòng họ mới kèm sai số lâm sàng. Hai, chỉ ra cách mô tả gen quan trọng hơn mô hình. Ba, chỉ ra khi ra ngoài phân phối thì lỗi nằm ở ngưỡng, và chỉnh lại khá rẻ bằng vài chục mẫu. Bốn, chỉ ra phần lớn kháng không giải thích được thật ra là do công cụ và nhãn, sửa được.

Còn hạn chế thì em nói thẳng: dữ liệu nội bộ chỉ một dòng, dữ liệu ngoài gom sẵn nên có thiên lệch.

[Chuyển slide 14]

---

## Slide 14 — Việc làm tiếp theo
Việc làm tiếp theo: lấy thêm dữ liệu đa dạng hơn và tìm một bộ dữ liệu khác để kiểm chứng; chạy lại phần dò gen bằng phần mềm mới cho chuẩn; làm đầy đủ phần dự đoán giá trị MIC; biến cách chỉnh ngưỡng bằng vài chục mẫu thành một quy trình dùng được thực tế; và mở rộng phần đột biến cho fluoroquinolone. Sau đó em viết lại cho hoàn chỉnh.

Phần của em tới đây là hết. Em cảm ơn thầy cô và các bạn, em mong nhận được góp ý ạ.

---

### Ghi chú cho người trình bày
- Hỏi điểm khác so với bài báo: dùng được cho dòng họ mới; lỗi nằm ở ngưỡng; kháng không giải thích được là do công cụ và nhãn.
- Hỏi vì sao mô hình đồ thị không hiệu quả: dữ liệu gần như một dòng nên đồ thị gần như một khối, không thêm được thông tin mới.
- Hỏi VME là gì: gọi nhạy trong khi thật ra kháng, nguy hiểm nhất vì có thể dùng nhầm thuốc không còn tác dụng.
- Từ nên giải thích khi nói: serovar là dòng họ; AUC là khả năng phân biệt kháng với nhạy; MIC là cách đo chuẩn nhất.
