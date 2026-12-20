> **Đính chính 19:05 ngày 14/12/2026, đọc trước.** Đợt này dùng bản đồ `FAM_DRUG`, mà dự án đã đính chính
> từ 08/12 (gán `aph` cho gentamicin, bỏ `ant(2'')-Ia`). Làm lại bằng danh mục allele đúng ở đợt HAJ
> (`results/mic_sua_danh_muc_20270221/`): nhóm thiếu cơ chế là **24** ca chứ không phải 46, tỉ số nguy cơ
> là **33,7** chứ không phải 22,9 (nhánh nền **10,8** chứ không phải 6,4), và quy tắc gene đúng có lời gọi
> chắc **0,9286**, bỏ sót **0,0380**. Khẳng định chính về chiều vẫn đúng. Em không sửa số bên dưới.

# Đợt HAE: ca bị bỏ sót là ca thiếu cơ chế hay ca có cơ chế mà bị bỏ qua

Chạy xong 15:12, chấm xong 15:13, viết xong 15:19 ngày 14/12/2026. Chốt trước ở `PREREGISTRATION_HAE.md`, viết 15:03,
không sửa sau khi chạy.

## Câu một dòng

**Cả sáu dự đoán thành "không phải phép thử" vì quy tắc rỗng bắn, và chính việc nó bắn mới là phát
hiện: đường ống khuyến nghị bỏ sót quá ít ca (14 trên 631) để hỏi được chúng thuộc loại nào.** Nhưng
bảng mô tả thì rất rõ, và nó cho câu sắc nhất mà bài có:

> **Trọng số lớp chữa gần hết số ca bỏ sót mà cơ chế nhìn thấy được, và gần như không chữa được ca nào
> mà cơ chế không nhìn thấy.**

## Quy tắc rỗng bắn, và vì sao

Chốt trước đòi **từ 20 ca bỏ sót** trở lên. Đường ống khuyến nghị bỏ sót **14**. Nên cả sáu dự đoán
đều in "không phải phép thử", và **không có dòng nào vào sổ cái**.

Em đặt ngưỡng ấy dựa trên bậc thang ở hình 1, nơi bỏ sót lên tới 100% cho nalidixic và 56,25% cho
chloramphenicol. Nhưng bậc thang ấy đo **nhánh nền**, chưa chữa. Đường ống khuyến nghị đã hạ bỏ sót
xuống 2,2%, nên nó không còn đủ ca để chia loại. **Phép kiểm khả thi 15:02 đếm ca kháng chứ không đếm
ca bỏ sót của nhánh đúng, và đó là chỗ em đếm hụt.**

## Bảng mô tả, hai nhánh, 631 ca thật sự kháng

| | ca kháng | bỏ sót, nhánh nền | bỏ sót, có trọng số |
|---|---|---|---|
| **mang** cơ chế | 585 | 20 (0,0342) | **5 (0,0085)** |
| **thiếu** cơ chế | 46 | 10 (0,2174) | **9 (0,1957)** |
| tỉ số nguy cơ thiếu trên mang | | **6,4 lần** | **22,9 lần** |

**Trọng số lớp cắt 75 phần trăm số ca bỏ sót ở nhóm mang cơ chế (0,0342 xuống 0,0085) và gần như
không chạm nhóm thiếu cơ chế (0,2174 xuống 0,1957).** Nên trong số ca còn bị bỏ sót, tỉ lệ thuộc loại
thiếu cơ chế nhảy từ **33 phần trăm lên 64 phần trăm**.

Nói cách khác: phép chữa làm đúng việc của nó, và việc còn lại **không phải việc của nó**.

## Theo từng thuốc, nhánh nền

| thuốc | thiếu cơ chế | mang cơ chế |
|---|---|---|
| nalidixic acid | 3 trên 3 bỏ sót | 13 trên 20 bỏ sót |
| gentamicin | 4 trên 25 | 5 trên 231 |
| amoxicillin/clavulanic acid | 2 trên 17 | 0 trên 135 |
| cefoxitin | 1 trên 1 | 1 trên 131 |
| chloramphenicol | không có ca nào | 0 trên 66 |
| ciprofloxacin | không có ca nào | 1 trên 2 |

Chloramphenicol đáng chú ý: **cả 66 ca kháng đều mang cơ chế, và đường ống bỏ sót 0 ca**, cả ở nhánh
nền. Bậc thang 56,25% của hình 1 đến từ một đợt khác, dùng cận trên không có gộp chéo dòng. Hai con số
đo hai thứ khác nhau, và bản thảo phải nói rõ chỗ ấy.

## Chuyện này sửa gì trong bản thảo

Lúc 14:55 em viết vào mục 8:

> Các thuốc bỏ sót nhiều nhất là các thuốc mà cơ chế kháng hay đi theo đường ma trận gene không mang.

**Sai cấp độ.** Hiệu ứng nằm ở **từng ca**, không ở **từng thuốc**: trong cùng một thuốc, ca thiếu cơ
chế bị bỏ sót nhiều gấp 23 lần ca mang cơ chế. Nhưng không có thuốc nào "phần lớn kháng bằng đường
ngoài ma trận"; nhóm thiếu cơ chế chỉ chiếm **46 trên 631** ca, tức 7,3 phần trăm. Đã sửa.

Và ca trong bảng 2 không còn là giai thoại: nó là **một trong chín** ca mà đường ống khuyến nghị bỏ
sót vì cơ chế nằm ngoài không gian đặc trưng, trên tổng số 14 ca bỏ sót.

## Cái đợt này KHÔNG nói

Không có phép thử nào được chấm, nên **không có gì vào sổ cái**, và mọi con số trên đây là **mô tả**.
Chúng dựa trên 14 và 30 ca bỏ sót, tức rất ít, và khoảng tin cậy sẽ rộng. Muốn chốt trước thì phải
hoặc nới ngưỡng, hoặc chạy trên fold bỏ hai dòng để có nhiều ô hơn. **Và lần sau, đếm khả thi phải đếm
đúng đại lượng mà dự đoán nói tới, chứ không đếm một đại lượng gần giống.**
