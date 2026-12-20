# Tiền đăng ký đợt HI: tập dự đoán có bảo đảm, và chuyện dòng vi khuẩn phá bảo đảm ấy

Viết **04:20 ngày 14/12/2026** (đã chạy `date`). Viết **trước khi chạy bất kỳ mô hình nào**. Dữ liệu là
**Salmonella**, đúng tập của bài.

## Vì sao đợt này

Đợt HF đã cho thấy **độ tin của chính mô hình hỏng**: luật dừng theo xác suất lớn nhất chỉ hơn từ chối
ngẫu nhiên ở 4 trên 9 thuốc, và tệ hơn ngẫu nhiên ở 5 thuốc còn lại. Đợt HD còn cho thấy **độ phủ khoảng
là thước đo gian lận được**: một hằng số bằng âm 30 đạt độ phủ 0,903.

Vậy chỗ còn thiếu là một cách ra **tập dự đoán có bảo đảm**, chứ không phải một con số tin cậy tự mô hình
nghĩ ra. Dự đoán phù hợp (conformal prediction) cho đúng thứ đó: tập mức pha loãng với độ phủ bảo đảm.

**Nhưng bảo đảm ấy đòi tính hoán đổi được, mà chia fold theo serovar thì vi phạm đúng điều kiện đó.** Đợt
này hỏi xem chuyện ấy có thật sự phá bảo đảm không, và phá bao nhiêu. Cả hai kết cục đều đáng viết: nếu
giữ được thì có công cụ dùng được; nếu vỡ thì đo được mức vỡ, mà cả ngành đang chia ngẫu nhiên nên con số
ấy có ích.

## Cách làm, chốt trước

Chia đôi tập huấn luyện: 75% khớp mô hình thứ tự M2, 25% để hiệu chuẩn. Điểm lệch của một quan sát hiệu
chuẩn là **1 trừ khối xác suất mô hình đặt lên khoảng quan sát được**, nên quan sát bị kiểm duyệt vẫn
dùng được. Lấy phân vị `ceil((n+1)(1-alpha))/n` của các điểm lệch, rồi tập dự đoán là mọi mức có xác suất
từ `1 - q` trở lên. Mức danh nghĩa **alpha bằng 0,10**.

**Chấm độ phủ chỉ trên quan sát đo chính xác**, vì ở đó "có chứa mức thật" mới không nhập nhằng. Hiệu
chuẩn cũng chỉ trên quan sát đo chính xác, để tính hoán đổi được không bị hỏng ngay từ cách chấm.

Hai nhánh chia fold: **ngẫu nhiên tám fold** và **bỏ một serovar**. So với nền là tập xác suất cao nhất
0,90 của chính M2, không hiệu chuẩn.

## Số đếm đã xem trước khi viết (chưa chạy mô hình nào)

Mười thuốc đạt quy tắc rỗng, từ nalidixic acid 1.658 quan sát đo chính xác xuống ciprofloxacin 333.
Bốn thuốc bị loại vì quá ít quan sát không bị kiểm duyệt: ampicillin 210 nhưng chỉ 3 serovar đủ,
ceftriaxone 162 với 4 serovar, tetracycline 93, trimethoprim/sulfamethoxazole 68, kanamycin 7.

## Sáu dự đoán

| mã | dự đoán | tin |
|---|---|---:|
| **HI1** | Chia **ngẫu nhiên**, độ phủ thực nằm trong 0,03 quanh 0,90 ở **từ 8 trên 10** thuốc | 80 |
| **HI2** | Chia theo **serovar**, độ phủ tụt xuống dưới 0,87 ở **từ 5 trên 10** thuốc | 65 |
| **HI3** | Độ phủ dưới lối chia serovar **thấp hơn** lối chia ngẫu nhiên ở **từ 8 trên 10** thuốc | 75 |
| **HI4** | Cùng mức danh nghĩa, tập phù hợp **nhỏ hơn** tập 0,90 của chính M2 ở **từ 6 trên 10** thuốc | 55 |
| **HI5** | Dưới lối chia serovar, bề rộng tập **lớn hơn** ở bộ gen có hồ sơ gene chưa từng thấy, ở **từ 7 trên 10** thuốc | 70 |
| **HI6** | Qua 80 ô fold nhân thuốc của lối chia serovar, mức hụt độ phủ tương quan với tỉ lệ bộ gen mang hồ sơ chưa thấy ở mức **từ âm 0,4** | 50 |

**HI3 là câu quan trọng nhất**, vì nó cô lập đúng tác động của dòng vi khuẩn, hai nhánh chỉ khác nhau ở
cách chia.

## Quy tắc rỗng, chốt trước

- Một thuốc chỉ **đạt** nếu có từ **100** quan sát đo chính xác, từ **3** mức khác nhau, và từ **5**
  serovar có từ **20** quan sát đo chính xác.
- Một ô fold nhân thuốc chỉ vào phép tính nếu tập giữ lại có từ **20** quan sát đo chính xác và tập hiệu
  chuẩn có từ **40**.
- Nếu dưới **5** thuốc đạt thì dự đoán ấy **không phải phép thử**.
- HI5 chỉ tính ở thuốc có từ **10** bộ gen mang hồ sơ chưa thấy trong tập giữ lại.

## Quy tắc đọc, chốt trước

- Nếu **HI1 trượt** thì cài đặt sai, vì lý thuyết bảo đảm điều đó khi chia ngẫu nhiên. Phải đi tìm lỗi
  **trước khi** đọc HI2 tới HI6.
- Nếu **HI3 trượt**, tức dòng vi khuẩn không làm tụt độ phủ, thì phải viết rằng **tính hoán đổi được
  không bị serovar phá** trên tập này, và không được tiếp tục nói chia theo dòng là phép thử khó hơn
  theo nghĩa này.
- Nếu HI1 và HI3 cùng đạt thì được viết: bảo đảm giữ khi chia ngẫu nhiên và **vỡ** khi chia theo dòng,
  kèm **con số** mức vỡ. Không được nói quá thành "conformal không dùng được".
- Nếu **HI4 trượt** thì không được quảng cáo tập phù hợp là gọn hơn; chỉ được nói nó **có bảo đảm**,
  còn bề rộng thì không hơn.
- Mọi cách đọc nghĩ ra **sau khi thấy số** phải ghi rõ là **hậu nghiệm**.
