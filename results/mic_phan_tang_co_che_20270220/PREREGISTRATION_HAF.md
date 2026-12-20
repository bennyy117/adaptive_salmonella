# Chốt trước đợt HAF: hiệu ứng "thiếu cơ chế thì hay bị bỏ sót" có sống qua phân tầng theo dòng không

Viết 15:41 ngày 14/12/2026. Đã chạy phép kiểm khả thi 15:35, và **lần này đếm đúng đại lượng**: số ca
**bỏ sót** của đúng nhánh sẽ chạy, không phải số ca kháng. Hai thuốc cho 77 ca bỏ sót, nên sáu thuốc
sẽ dư. KHÔNG sửa tệp này sau khi chạy.

## Vì sao đợt này tồn tại

Đợt HAE (mô tả, không chốt trước) cho một hiệu ứng rất mạnh: ca kháng **thiếu** họ gene cơ chế của
thuốc bị bỏ sót nhiều gấp **22,9 lần** ca **mang** cơ chế. Em đã viết chuyện đó vào bản thảo và dựng
hình 6 cho nó.

Rồi lúc 15:38 em kiểm nhóm "thiếu cơ chế" ấy gồm những ai. **Nó không phải mẫu ngẫu nhiên:**

> Saintpaul đóng **29 trên 46** ca thiếu cơ chế, trong khi chỉ chiếm **17,6 phần trăm** tổng số ca
> kháng. Tỉ số chênh **10,5**, Fisher p dưới 10 mũ trừ 12.

Nên hiệu ứng có thể là "thiếu cơ chế", mà cũng có thể chỉ là "Saintpaul". Phân tầng sơ bộ cho thấy
chiều sống ở cả hai tầng nhưng **độ lớn chênh một bậc** (tỉ số 2,8 trong Saintpaul so với 59 ở bảy
dòng kia). Đó là phép đo hậu nghiệm trên 46 ca, quá ít.

Đợt này đo lại trên fold bỏ **hai** serovar, nơi mỗi bộ gene được chấm ở bảy fold thay vì một.

## Đo gì, và đơn vị phân tích là gì

Chạy đường ống khuyến nghị **và** nhánh nền, bỏ hai serovar một lúc, trên sáu thuốc có điểm gãy và có
ca kháng. Với mỗi bộ gene thật sự kháng, ghi ở **mỗi fold** nó có bị gọi chắc nhạy không.

**Đơn vị phân tích là BỘ GENE, không phải bộ-gene-nhân-fold.** Mỗi bộ gene kháng cho một trị duy nhất:
**tỉ lệ fold mà nó bị bỏ sót**. Nếu lấy đơn vị là bộ-gene-nhân-fold thì cùng một bộ gene được đếm bảy
lần và mọi trị p đều vô nghĩa; em nói rõ chuyện này trước khi chạy để khỏi bị cám dỗ về sau.

Phân tầng theo **serovar của bộ gene**.

## Dự đoán, mỗi cái một độ tin

Buổi này (HR tới HAD) đã chạy 63 phép thử thật, sai 26, dự báo 28,4.

- **HAF1** (tin 85) Gộp mọi dòng, tỉ lệ fold bị bỏ sót ở nhóm **thiếu** cơ chế **cao hơn** ở nhóm
  **mang** cơ chế.
- **HAF2** (tin 60) Hiệu ứng ấy **sống trong Saintpaul**, tức tính riêng Saintpaul thì nhóm thiếu vẫn
  cao hơn nhóm mang.
- **HAF3** (tin 80) Hiệu ứng sống ở **bảy dòng kia gộp lại**.
- **HAF4** (tin 65) Hiệu ứng **không đồng nhất** giữa các dòng: Breslow Day cho p **dưới 0,05**.
- **HAF5** (tin 70) Chiều giữ được ở **từ 5 dòng trở lên** trong số các dòng có đủ cả hai nhóm.
- **HAF6** (tin 60) Tỉ số giữa hai nhóm **trong Saintpaul nhỏ hơn** tỉ số ở bảy dòng kia gộp lại.

Tổng số lần sai dự báo: **1,80** trên 6.

## Sửa 15:43, TRƯỚC khi có bất kỳ kết quả nào

Viết xong chốt trước lúc 15:41 và phóng đợt chạy lúc 15:42, em đọc lại và thấy **thiếu một chỗ**:
HAF4 nói dùng Breslow Day, nhưng Breslow Day cần bảng hai nhân hai, còn đơn vị phân tích em đã định
là **tỉ lệ fold bị bỏ sót**, một trị liên tục. Chốt trước không nói nhị phân hoá thế nào.

Em sửa ngay bây giờ. **Tệp kết quả chỉ được ghi khi chạy xong, nên lúc này chưa có một con số nào tồn
tại**, và em không thể biết cách chọn nào có lợi cho dự đoán nào.

> **Nhị phân hoá cho HAF4 và HAF5:** một bộ gene tính là "bị bỏ sót" khi nó bị gọi chắc nhạy ở **quá
> nửa** số fold mà nó được chấm. Kèm theo, phải in thêm bản dùng quy tắc "bị bỏ sót ở **ít nhất một**
> fold" làm phép kiểm độ bền, và nếu hai quy tắc cho hai kết luận khác nhau về HAF4 thì **phải báo cả
> hai và không được chọn một**.

HAF1, HAF2, HAF3 và HAF6 vẫn dùng **trị liên tục** (tỉ lệ fold bị bỏ sót, trung bình theo nhóm), đúng
như đã viết.

## Quy tắc rỗng

- Mọi dự đoán cần **từ 30 bộ gene** ở nhóm thiếu cơ chế. Dưới đó in "không phải phép thử".
- HAF2 cần Saintpaul có **từ 15 bộ gene thiếu** và **từ 15 bộ gene mang**. Dưới đó không phải phép thử.
- HAF4 và HAF5 cần **từ 4 dòng** có đủ cả hai nhóm, mỗi nhóm từ 3 bộ gene. Dưới đó không phải phép thử.
- Dòng nào có một nhóm rỗng thì bị loại khỏi HAF4 và HAF5, và phải in ra tên.
- Nếu nhóm mang cơ chế có tỉ lệ bỏ sót **đúng bằng 0** ở một tầng thì tỉ số không tính được; phải in
  "không tính được" chứ không thay bằng số nào.

## Quy tắc đọc

- **Nhất quán:** tỉ lệ ca kháng mang cơ chế, gộp sáu thuốc, phải nằm trong **0,85 tới 0,97** như đợt
  HAE đo được (0,9271). Ngoài khoảng ấy thì nghi cài đặt.
- Nếu **HAF1 TRƯỢT** thì hình 6 và mọi câu dựa trên nó phải **gỡ khỏi bản thảo**, và bản tóm tắt phải
  nói rõ.
- Nếu **HAF2 TRƯỢT** mà HAF3 đạt thì hiệu ứng chỉ là chuyện của bảy dòng kia, và bản thảo phải viết
  đúng như vậy, kèm con số của Saintpaul.
- Nếu **HAF4 ĐẠT**, tức hiệu ứng không đồng nhất, thì **không được báo một tỉ số gộp duy nhất** trong
  bản thảo; phải báo theo tầng. Hình 6 phải thêm chú thích nói rõ.
- Nếu **HAF5 TRƯỢT**, tức chiều chỉ giữ ở dưới năm dòng, thì khẳng định phải hạ xuống "có ở vài dòng"
  chứ không phải "nhất quán".
- **Chống lỗi người thắng cuộc:** in bảng đầy đủ mọi dòng với cả hai nhóm và cả hai nhánh, dù dự đoán
  nào đạt hay trượt.
- Dù thế nào cũng phải ghi: fold bỏ hai dòng **chồng lấn** fold bỏ một dòng ở tập huấn luyện.
