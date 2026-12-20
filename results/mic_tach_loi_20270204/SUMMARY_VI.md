# Đợt HP: đường ống đang phí tín hiệu có sẵn, và một hồi quy logistic thường bắt được hết

Tiền đăng ký `PREREGISTRATION_HP.md` (06:44 ngày 14/12/2026, giờ thật đã chạy `date`). Chấm xong 06:48
cùng ngày. **Sáu dự đoán: hai đạt, bốn trượt.**

## Câu một dòng

Chloramphenicol có `floR` tương quan **0,968** với nhãn kháng, và một hồi quy logistic thường bắt
**100%** ca kháng với AUC **1,000**, trong khi đường ống thứ tự cộng conformal của đợt HO bỏ sót
**56,3%**. Lỗi là **lỗi phương pháp**, không phải lỗi đặc trưng.

## 1. Câu hỏi

Đợt HO cho thấy cận trên bỏ sót ca kháng theo bậc thang: nalidixic acid 100%, chloramphenicol 56,3%,
cefoxitin 2,3%, amox clav 1,4%, gentamicin 1,6%. Hai khả năng khác hẳn nhau: hoặc **đặc trưng** không
mang cơ chế, hoặc **đường ống** phí mất tín hiệu có sẵn.

Cách tách: dựng một bộ phân loại nhị phân **thẳng**, hồi quy logistic có phạt trên đúng ma trận họ gene
ấy, cùng lối chia theo serovar, rồi đo độ nhạy ở độ đặc hiệu 95%.

## 2. Kết quả

| thuốc | số ca kháng | bộ phân loại thẳng: độ nhạy | AUC | họ gene mạnh nhất | đường ống HO bắt được |
|---|---:|---:|---:|---|---:|
| nalidixic acid | 23 | 0,652 | 0,779 | **gyrA +0,858** | **0,000** |
| chloramphenicol | 66 | **1,000** | **1,000** | **floR +0,968** | 0,438 |
| cefoxitin | 132 | 0,765 | 0,919 | +0,924 | 0,977 |
| amoxicillin/clavulanic acid | 152 | 0,914 | 0,971 | +0,926 | 0,986 |
| gentamicin | 256 | 0,750 | 0,907 | +0,823 | 0,984 |
| ceftriaxone | 157 | 0,924 | 0,902 | +0,946 | không tính |
| ampicillin | 463 | 0,981 | 0,987 | +0,769 | không tính |
| tetracycline | 775 | 0,983 | 0,972 | +0,970 | không tính |

## 3. Chấm sáu dự đoán

| mã | dự đoán | tin | kết quả | số thật |
|---|---|---:|---|---|
| HP1 | ba thuốc HO làm tốt, độ nhạy từ 0,80, cả ba | 70 | **TRƯỢT** | 1 trên 3 |
| HP2 | nalidixic, độ nhạy dưới 0,30 | 70 | **TRƯỢT** | **0,652** |
| **HP3** | chloramphenicol, độ nhạy từ 0,60 | 55 | **ĐẠT** | **1,000**, AUC 1,000 |
| HP4 | tương quan hạng với "bắt được" của HO từ 0,7 | 65 | **TRƯỢT** | cộng 0,300 |
| HP5 | nalidixic, không họ gene nào tương quan vượt 0,30 | 60 | **TRƯỢT** | **0,858** |
| HP6 | chloramphenicol, có họ gene vượt 0,30 | 65 | **ĐẠT** | 0,968 |

Sáu phép thử thật, tin đặt trước dự báo 2,25 lần trượt, trượt 4.

## 4. Hai giả định của em bị bác, và cùng một chỗ

Em đã tin rằng nalidixic acid hỏng vì **đặc trưng không mang cơ chế**: kháng quinolone do đột biến QRDR,
mà ma trận là họ gene mắc phải. Em đã viết câu ấy ở đợt HI rồi tự đính chính, và đợt này viết lại nó dưới
dạng HP2 và HP5.

**Cả hai đều trượt, và vì cùng một lý do: `gyrA` CÓ trong ma trận đặc trưng**, tương quan **0,858** với
nhãn kháng. Bộ phân loại thẳng đạt độ nhạy 0,652 và AUC 0,779 trên bốn fold có ca kháng.

Nên ở nalidixic acid, tín hiệu **có thật và mạnh**, mà đường ống bỏ sót **toàn bộ** 23 ca kháng. Đây là
lần thứ ba em đoán sai về thuốc này, và lần này số nói rõ: không phải tại dữ liệu.

## 5. Theo quy tắc đọc đã chốt

Quy tắc chốt trước: "Nếu HP3 đạt thì phải viết rằng đường ống đang phí tín hiệu có sẵn, và việc tiếp theo
là sửa đường ống chứ không phải tìm đặc trưng."

HP3 đạt, và đạt tuyệt đối: AUC 1,000, độ nhạy 1,000 ở cả bốn fold có ca kháng. Nên: **đường ống thứ tự
cộng conformal đang phí tín hiệu có sẵn.**

Cách đọc có lý nhất, ghi rõ là **hậu nghiệm**: mô hình thứ tự tối ưu hợp lý trên **toàn bộ** lưới pha
loãng, nơi đại đa số bộ gen là nhạy, nên hệ số của gene kháng bị co lại; rồi tập conformal lấy theo khối
xác suất nên nó bám vào phần đông. Một bộ phân loại nhị phân thì chỉ phải tách hai lớp, nên `floR` dùng
được trọn vẹn.

## 6. HP1 trượt, và đó là mặt kia của cùng câu chuyện

Ở ba thuốc đường ống làm tốt, bộ phân loại thẳng lại **kém hơn**: gentamicin 0,750 so với 0,984 của
đường ống, cefoxitin 0,765 so với 0,977. Chỉ amox clav là 0,914.

Nên hai cách **bù nhau**, không cái nào trội hẳn: đường ống thắng khi kháng thuốc phổ biến, bộ phân loại
thắng khi nó hiếm. Việc tiếp theo là ghép hai cái, và đó là đợt sau.

## 7. Một lỗi tính của em, đã sửa

Lần tính nhanh đầu tiên em lấy trung bình có trọng số của AUC qua **mọi** fold. Tử số bỏ qua fold không
có ca kháng (AUC là NaN) còn mẫu số thì không, nên AUC bị pha loãng xuống **dưới 0,5**, tức trông như
tệ hơn ngẫu nhiên. Tính đúng trên fold có ca kháng thì chloramphenicol là **1,000** và nalidixic
**0,779**. Bộ chấm `cham_hp.py` ghi rõ chỗ này.

## 8. Không được viết

- Không được nói bộ phân loại nhị phân **tốt hơn** đường ống MIC. HP1 trượt, và nó không cho ra MIC.
- Không được nói nalidixic acid hỏng vì thiếu đặc trưng. HP2 và HP5 đều trượt, `gyrA` có sẵn.
- Không được coi mục 5 là đã chứng minh cơ chế. Nó **hậu nghiệm**.
- Được phép viết: ở chloramphenicol, tín hiệu tách hoàn hảo mà đường ống bỏ sót 56,3% ca kháng.
