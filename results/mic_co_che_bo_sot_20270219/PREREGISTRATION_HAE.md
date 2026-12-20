# Chốt trước đợt HAE: ca bị bỏ sót là ca thiếu cơ chế, hay ca có cơ chế mà bị bỏ qua

Viết 15:03 ngày 14/12/2026. Đã chạy phép kiểm khả thi 15:02 **trước** khi đặt ngưỡng. KHÔNG sửa tệp
này sau khi chạy.

## Vì sao đợt này tồn tại, và nó thử một câu em vừa viết vào bản thảo

Lúc 14:55 em thêm mục ví dụ dùng thử vào bản thảo. Trong đó, ca **duy nhất** bị bỏ sót ở ô nalidixic
với Infantis hoá ra **không mang `gyrA`** và **hoang dại ở cả bốn vị trí QRDR**, nên em viết:

> Các thuốc bỏ sót nhiều nhất là các thuốc mà cơ chế kháng hay đi theo đường ma trận gene không mang.

**Đó là khái quát từ một ca.** Và phép kiểm khả thi 15:02 đã cho thấy nó **có thể sai**:
chloramphenicol là thuốc bỏ sót nhiều thứ hai (56,25%) mà **66 trên 66** ca kháng của nó đều mang ít
nhất một trong `floR`, `cat`, `cmlA`. Nếu vậy thì gần như mọi ca bỏ sót của nó đều **có** cơ chế, và
câu em viết là sai.

Đợt này đo thẳng chuyện đó, và nếu sai thì bản thảo phải sửa.

## Đo gì

Dùng bản đồ thuốc với họ gene **đã có sẵn trong dự án**, `FAM_DRUG` trong
`code/seqgraph_pipeline/canon.py`, dựng cho bộ so sánh theo luật từ giai đoạn trước. Em **không** tự
đặt ra bản đồ nào. Giao với ma trận 30 họ cho bảy thuốc có điểm gãy CLSI:

| thuốc | họ gene |
|---|---|
| amoxicillin/clavulanic acid | blaCMY |
| cefoxitin | blaCMY, blaFOX |
| chloramphenicol | floR, cat, cmlA |
| ciprofloxacin | qnr, gyrA, parC, aac6Ib-cr, oqx |
| nalidixic acid | qnr, gyrA, parC, oqx |
| gentamicin | aac, aph |
| sulfisoxazole | sul |

Chạy đường ống khuyến nghị (gộp chéo dòng cộng trọng số, hàm mục tiêu có trọng số lớp) bỏ một serovar,
trên bảy thuốc ấy. Với **mọi ca thật sự kháng**, ghi: có được gọi chắc nhạy không (tức có bị bỏ sót
không), và có mang ít nhất một họ gene của thuốc không.

Phân ca bỏ sót làm hai loại:

- **có cơ chế mà bị bỏ qua**: mang họ gene của thuốc, mà vẫn bị gọi chắc nhạy.
- **thiếu cơ chế**: không mang họ gene nào của thuốc.

## Dự đoán, mỗi cái một độ tin

Buổi này (HR tới HAD) đã chạy 63 phép thử thật, sai 26, dự báo 28,4.

- **HAE1** (tin 75) Trong tổng số ca bị bỏ sót, loại **có cơ chế mà bị bỏ qua** chiếm **trên một
  nửa**. Tức câu em viết vào bản thảo lúc 14:55 là **sai**, và em dự đoán chính mình sai.
- **HAE2** (tin 70) Riêng chloramphenicol, **trên 90 phần trăm** ca bị bỏ sót mang họ gene của thuốc.
- **HAE3** (tin 55) Riêng nalidixic acid, tỉ lệ ca bỏ sót **thiếu cơ chế** cao hơn tỉ lệ ấy ở
  chloramphenicol.
- **HAE4** (tin 60) Ca kháng **mang** cơ chế vẫn bị bỏ sót nhiều hơn ta tưởng: tỉ lệ bỏ sót trong nhóm
  mang cơ chế **từ 0,10 trở lên** khi gộp theo ca trên bảy thuốc.
- **HAE5** (tin 65) Tỉ lệ bỏ sót trong nhóm **thiếu** cơ chế **cao hơn** tỉ lệ bỏ sót trong nhóm mang
  cơ chế.
- **HAE6** (tin 50) Hàm mục tiêu có trọng số lớp hạ tỉ lệ bỏ sót ở nhóm **mang** cơ chế nhiều hơn ở
  nhóm **thiếu** cơ chế, tính theo điểm phần trăm tuyệt đối.

Tổng số lần sai dự báo: **2,25** trên 6.

## Quy tắc rỗng

- Mọi dự đoán cần **từ 20 ca bỏ sót** trở lên trong phạm vi của nó. Dưới đó in "không phải phép thử".
- HAE2 cần chloramphenicol có **từ 10 ca bỏ sót**; HAE3 cần **cả hai** thuốc có từ 10 ca bỏ sót.
- HAE5 và HAE6 cần nhóm **thiếu cơ chế** có **từ 15 ca kháng** trở lên. Dưới đó không phải phép thử.
  (Phép kiểm khả thi đếm được 17 ca ở amox clav, 25 ở gentamicin, 3 ở nalidixic, 1 ở cefoxitin, tức
  **46 ca** trên bảy thuốc, nên bar này khả thi, nhưng nó có thể không rải đều.)
- Thuốc nào không có ca kháng (sulfisoxazole) thì bị loại khỏi mọi phép gộp và phải in ra.

## Quy tắc đọc

- **Nhất quán:** tỉ lệ ca kháng mang cơ chế, gộp trên bảy thuốc, phải nằm trong khoảng **0,85 tới
  0,97**. Ngoài khoảng ấy thì nghi bản đồ thuốc bị ghép sai trước khi tin kết quả nào. (Phép kiểm khả
  thi cho 0,888 tới 1,000 theo từng thuốc.)
- Nếu **HAE1 ĐẠT** thì câu em viết lúc 14:55 **phải sửa trong bản thảo ngay**, và bản tóm tắt phải nói
  rõ nó sai vì sao. Ca trong bảng 2 vẫn đúng, nhưng nó là **loại hiếm**, và phải viết thế.
- Nếu **HAE1 TRƯỢT** thì câu ấy được giữ, nhưng phải kèm con số chứ không để nguyên dạng khái quát.
- Nếu **HAE5 TRƯỢT**, tức thiếu cơ chế **không** làm tăng xác suất bị bỏ sót, thì cả cách phân loại
  này là vô nghĩa và phải nói thẳng như vậy.
- **Chống lỗi người thắng cuộc:** in bảng đầy đủ bảy thuốc với cả bốn ô (mang hay thiếu cơ chế, bị bỏ
  sót hay không), dù dự đoán nào đạt hay trượt.
