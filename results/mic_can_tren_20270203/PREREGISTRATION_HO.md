# Tiền đăng ký đợt HO: một cận trên có bảo đảm cho MIC, thay vì một vùng hai phía

Viết **06:18 ngày 14/12/2026** (đã chạy `date`). Viết **trước khi chạy bất kỳ mô hình nào**. Dữ liệu là
**Salmonella**.

## Vì sao đợt này

Đợt HN cho thấy thước đo theo khoảng gần như **rỗng**: với quan sát chặn trên, tập thoả tiêu chí một cách
tầm thường ở **96,8%** số ca, vì tập hay chứa mức cao nhất của lưới. Mà lỗi ấy không phải lỗi thước đo,
nó là lỗi **hình dạng của tập**: một vùng xác suất cao hai phía chạm trần lưới thì phủ mọi thứ ở trên.

Đổi hình dạng thì mất luôn chỗ hỏng ấy. Thay vì một vùng, trả về **một cận trên**: mức `U` nhỏ nhất sao
cho mô hình tin rằng MIC vượt `U` với xác suất không quá `alpha`. Cận trên **không thể** thoả tầm thường,
vì nếu nó bằng mức cao nhất thì nó **vô dụng**, và chuyện vô dụng ấy đo đếm được.

Đây cũng đúng thứ lâm sàng cần: nếu cận trên nằm dưới ngưỡng nhạy thì bộ gen **chắc chắn nhạy**, và
không cần biết MIC chính xác là bao nhiêu.

## Cách làm, chốt trước

Điểm lệch của một quan sát ở mức `j` là **khối xác suất mô hình đặt ở mức trên `j`**, tức `1 trừ F(j)`.
Lấy phân vị `q` theo cùng cách conformal chéo theo dòng của đợt HK. Cận trên là mức `U` nhỏ nhất sao cho
`1 trừ F(U)` không quá `q`.

**Phủ** nghĩa là MIC thật không vượt `U`:
- đo chính xác ở `j`: phủ khi `j <= U`.
- chặn dưới (`<= v`) ở `j`: phủ khi `j <= U` (khoảng nằm trọn dưới).
- chặn trên (`> v`) ở `j`: phủ khi `U > j`. **Không** tầm thường, trừ khi `U` là mức cao nhất.

**Vô dụng** nghĩa là `U` bằng mức cao nhất của lưới. Phải báo tỉ lệ vô dụng ở mọi chỗ trích.

Hai nhánh hiệu chuẩn: **chéo theo dòng** và **chuẩn**. Mức danh nghĩa 0,90, chia theo serovar, chấm trên
**mọi** quan sát.

## Sáu dự đoán

| mã | dự đoán | tin |
|---|---|---:|
| **HO1** | Độ phủ của cận trên trong 0,03 quanh 0,90 ở **từ 6 trên 10** thuốc | 60 |
| **HO2** | Tỉ lệ **vô dụng** dưới 0,30 ở **từ 6 trên 10** thuốc | 55 |
| **HO3** | Ở nalidixic acid, độ phủ trên ca **kháng** đạt **từ 0,70** (tập hai phía của HN chỉ 0,278) | 50 |
| **HO4** | Trong nhóm có cận trên **dưới ngưỡng nhạy**, tỉ lệ gọi sai nhạy không quá **0,05**, ở **từ 5 trên 7** thuốc có ngưỡng | 65 |
| **HO5** | Tỉ lệ bộ gen được xếp **chắc nhạy** theo cận trên đạt **từ 0,60**, ở **từ 4 trên 7** thuốc có ngưỡng | 60 |
| **HO6** | Chéo theo dòng hơn conformal chuẩn về độ phủ cận trên, ở **từ 6 trên 10** thuốc | 55 |

**HO1 và HO2 phải cùng đạt** thì phương pháp mới có nghĩa: phủ đúng mà vô dụng thì vô ích, và hữu dụng
mà phủ sai thì nguy hiểm. **HO4 là câu lâm sàng**: nó hỏi thẳng rằng cận trên có đủ an toàn để nói một
bộ gen là nhạy hay không.

## Ghi về hiệu chuẩn tin cậy của chính em

Đêm nay em tự tin quá mức: 56 phép thử, dự báo 20,1 lần trượt, trượt thật **27**. Nặng nhất là HN2 đặt
tin 85 mà trượt vì một lỗi suy luận. Em đã hạ tin của đợt này xuống so với mức định đặt, và không đặt
câu nào trên 65.

## Quy tắc rỗng, chốt trước

- Vẫn mười thuốc của đợt HI. Một ô chỉ vào phép tính nếu tập chấm có từ **20** quan sát.
- HO3 chỉ chấm nếu nalidixic acid có từ **20** ca kháng trong tập chấm.
- HO4 và HO5 chỉ tính ở thuốc có ngưỡng CLSI trong bảng dự án, và nhóm "chắc nhạy" phải có từ **20** bộ
  gen.
- Mỗi thuốc phải có từ **5** ô dùng được ở cả hai nhánh.
- Nếu dưới **5** thuốc đạt cho một dự đoán thì dự đoán ấy **không phải phép thử**.

## Quy tắc đọc, chốt trước

- Nếu **HO2 trượt**, tức cận trên hay bằng mức cao nhất, thì phải viết rằng đổi hình dạng **không chữa
  được** chỗ rỗng của đợt HN, chỉ chuyển nó sang một dạng đo được hơn.
- Nếu HO1 đạt mà **HO4 trượt** thì phải viết rằng cận trên **không đủ an toàn** cho quyết định lâm sàng,
  và nói rõ tỉ lệ gọi sai.
- Nếu **HO3 trượt** thì phải viết rằng nalidixic acid **vẫn hỏng** sau cả hai lần đổi phương pháp, và
  ghi nó là chỗ hỏng còn mở của cả vòng cung.
- Không được báo độ phủ mà không báo tỉ lệ vô dụng kèm theo, ở bất kỳ chỗ nào.
- Mọi cách đọc nghĩ ra sau khi thấy số phải ghi rõ là **hậu nghiệm**.
