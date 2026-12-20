# Chốt trước đợt HAD: "dùng nửa trọng số cân bằng" có đứng được trên fold mới không

Viết 14:15 ngày 14/12/2026. Đã chạy phép kiểm khả thi 14:14 **trước** khi đặt ngưỡng: **116 ô** trên
fold bỏ hai serovar, so với 23 ô của phép quét mô tả. KHÔNG sửa tệp này sau khi chạy.

## Vì sao đợt này tồn tại

Lúc 14:06 em chạy một phép quét **mô tả, không chốt trước**, và nó cho một kết quả mạnh:

> Nửa trọng số cân bằng cho **đúng cùng** tỉ lệ bỏ sót với trọng số cân bằng đầy đủ (0,0269 từ nền
> 0,1131), mà nới tập **1,5 phần trăm thay vì 14,3**, và mất **1,1 điểm** lời gọi chắc thay vì 1,7.
> Giá mỗi đơn vị 0,129 so với 0,196.

Em đã viết chuyện đó vào bản thảo **như một khuyến nghị triển khai**. Nhưng nó dựa trên **22 ô, 5
thuốc, một hạt giống chia**, và nó là một cực tiểu tìm được **sau khi** nhìn dữ liệu. Chính thứ mà đợt
HAC vừa dạy em: cực đại hậu nghiệm lùi về trung bình.

**Nên nếu không thử lại trên fold mới thì phải gỡ khuyến nghị ấy khỏi bản thảo.** Đợt này quyết chuyện
đó.

Và phép quét ấy còn cho một khẳng định thứ hai đang nằm trong bản thảo: quan hệ bề rộng với giá đúng
**bên trong** một phép chữa, xếp hạng hoàn hảo (rho 1,000). Cũng phải thử lại.

## Đo gì

Hệ số trọng số `ts` thuộc {0; 0,5; 1,0; 1,5; 2,0}, trọng số là `cân_bằng ** ts` chuẩn lại cho tổng
bằng n. Đường ống chia đôi chuẩn, y hệt phép quét 14:06, nhưng fold là **bỏ HAI serovar một lúc**.

Mỗi ô ghi: bề rộng, độ phủ, tỉ lệ vô dụng, tỉ lệ dám quyết, tỉ lệ bỏ sót. Gộp theo ca (bề rộng, độ
phủ, dám quyết theo cỡ tập test; bỏ sót theo số ca kháng).

## Dự đoán, mỗi cái một độ tin

Buổi này (HR tới HAC) đã chạy 57 phép thử thật, sai 25, dự báo 26,2, nên hiệu chuẩn đang sát.

- **HAD1** (tin 55) Tỉ lệ bỏ sót ở `ts = 0,5` **không cao hơn quá 0,01** so với ở `ts = 1,0`.
- **HAD2** (tin 80) Tỉ số bề rộng ở `ts = 0,5` **thấp hơn** ở `ts = 1,0`.
- **HAD3** (tin 65) Giá mỗi đơn vị ở `ts = 0,5` **thấp hơn** ở `ts = 1,0`.
- **HAD4** (tin 55) Giá mỗi đơn vị **tăng đơn điệu** theo hệ số qua {0,5; 1,0; 1,5; 2,0}.
- **HAD5** (tin 60) Tương quan hạng giữa tỉ số bề rộng và giá, trong bốn hệ số, từ **0,80** trở lên.
- **HAD6** (tin 60) Giá ở `ts = 2,0` **gấp ít nhất năm lần** giá ở `ts = 0,5`.

Tổng số lần sai dự báo: **2,25** trên 6.

## Quy tắc rỗng

- Mọi dự đoán cần **từ 40 ô trở lên** sống sót sau chặn nghiệm. Dưới đó in "không phải phép thử".
- **Chặn nghiệm suy biến:** ô nào mà **một** hệ số bất kỳ cho tập bằng toàn bộ lưới trên hơn 50% quan
  sát thì bỏ **cả ô** khỏi mọi phép gộp, và phải in số ô bị bỏ.
- HAD1, HAD3, HAD4, HAD6 cần tỉ lệ bỏ sót ở `ts = 0` **lớn hơn 0,02**, nếu không thì mẫu số của giá
  gần như bằng không và các dự đoán ấy là "không phải phép thử". Đây chính là cái bẫy mà phép kiểm khả
  thi 13:58 đã bắt được ở thiết kế trước.
- HAD5 cần cả bốn hệ số đều có giá **hữu hạn**; hệ số nào có mẫu số bằng không thì bị loại và nếu còn
  dưới ba điểm thì HAD5 "không phải phép thử".

## Quy tắc đọc

- **Nhất quán:** tỉ lệ bỏ sót ở `ts = 0` trên fold mới phải nằm trong khoảng **0,05 tới 0,25**. Ngoài
  khoảng ấy thì **nghi cài đặt trước khi tin bất kỳ kết quả nào**, và phải truy ra nguyên nhân rồi ghi
  vào bản tóm tắt. (Nền của phép quét bỏ một serovar là 0,1131.)
- Nếu **HAD1 và HAD3 cùng ĐẠT** thì khuyến nghị "dùng nửa trọng số cân bằng" được **giữ** trong bản
  thảo, và được gọi là đã thử lại trên fold mới.
- Nếu **HAD3 TRƯỢT** thì khuyến nghị ấy phải **gỡ khỏi bản thảo ngay**, và bản tóm tắt phải nói rõ nó
  đã bị gỡ vì sao.
- Nếu **HAD1 TRƯỢT** mà HAD3 đạt thì khuyến nghị phải đổi chữ: nửa trọng số **rẻ hơn** nhưng **không**
  cho cùng tỉ lệ bỏ sót, và con số chênh phải viết ra.
- Nếu **HAD5 TRƯỢT** thì câu "quan hệ ấy sạch hơn khi ở trong một phép chữa" phải **làm nhẹ đi**, và
  bảng B của hình 5 phải ghi rõ là nó không lặp lại được.
- **Chống lỗi người thắng cuộc:** in bảng đầy đủ năm hệ số với cả năm đại lượng, dù dự đoán nào đạt
  hay trượt.
- Dù kết quả thế nào cũng phải ghi: đây là fold **chồng lấn** với fold cũ ở tập huấn luyện, nên là
  phép lặp **bán độc lập**, không phải độc lập hoàn toàn.
