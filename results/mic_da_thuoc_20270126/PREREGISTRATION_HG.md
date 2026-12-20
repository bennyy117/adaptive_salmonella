# Tiền đăng ký đợt HG: học chung nhiều thuốc một lúc, bằng một thay đổi kiến trúc nhỏ

Giờ máy khi viết tệp này: **03:41 ngày 14/12/2026** (giờ thật, đã chạy `date` ngay trước khi viết).

## 0. Thay đổi kiến trúc là gì, và vì sao chỗ này

Mọi mô hình MIC trong dự án này, và trong y văn, đều khớp **riêng từng thuốc**. Nhưng:

- Gene kháng đi theo băng, dự án đã đo nhiều lần.
- MIC giữa các thuốc có tương quan, và ở vài cặp là rất chặt.
- Chỗ hỏng đã ghi rõ của mô hình là **họ cơ chế hiếm trong tập huấn luyện**: đợt DE thấy `blaHERA`
  (1 bộ gen huấn luyện) và `blaCTX M` (2 bộ) giải thích 43 trên 44 ca kháng AMP mà mô hình cho điểm
  dưới 0,5.

Học chung nhiều thuốc là phép chữa chuẩn cho đúng chỗ ấy: một họ gene hiếm với ampicillin có thể được
quan sát tốt hơn qua tác dụng của nó lên ceftriaxone hay cefoxitin.

**Thay đổi nhỏ, định nghĩa rõ.** Mô hình thứ tự có kiểm duyệt của đợt HD có một ma trận hệ số 30 họ gene
nhân 14 thuốc, khớp rời từng cột. Đợt này **phân tích ma trận ấy thành hạng thấp**: hệ số bằng `U` nhân
`V`, với `U` cỡ 30 nhân `d` và `V` cỡ `d` nhân 14, còn ngưỡng thì vẫn riêng từng thuốc. Khi `d` bằng 14
thì nó trùng mô hình cũ; `d` nhỏ buộc 14 thuốc chia nhau một không gian cơ chế chung.

## 1. Số đơn vị, đếm trước khi đặt dự đoán

- **Họ gene hiếm là chuyện thường:** **14 trên 30** họ có mặt ở dưới 30 bộ gen. Hiếm nhất:
  `aac6Ib-cr` và `oqx` ở **0** bộ gen của tập này, `blaOXA`, `blaFOX`, `gyrB`, `msr`, `lnu` mỗi họ
  **1** bộ, `blaSHV` và `parC` **2** bộ, `arr` **3** bộ. Hay gặp nhất: `tet` 978, `fosA` 516, `aph` 491.
- **Tương quan MIC giữa 91 cặp thuốc:** trung vị chỉ **0,155**, nhưng **9 cặp từ 0,5** và **6 cặp từ
  0,6**, tất cả nằm trong một khối beta lactam: amoxicillin clavulanate với ampicillin **0,94**,
  ceftiofur với ceftriaxone **0,88**, cefoxitin với ceftiofur **0,83**, cefoxitin với ceftriaxone
  **0,81**, amoxicillin clavulanate với ceftiofur **0,66** và với ceftriaxone **0,64**.
- **1.675 bộ gen có MIC ở từ 10 thuốc**, trung vị 12 thuốc mỗi bộ gen, nên tập học chung đầy đủ.

**Khối beta lactam, chốt ở đây trước khi chạy:** amoxicillin/clavulanic acid, ampicillin, cefoxitin,
ceftiofur, ceftriaxone. Năm thuốc. Chín thuốc còn lại là "ngoài khối".

**Quy tắc rỗng.** Một thuốc chỉ được chấm nếu có từ 300 bộ gen và từ 4 bậc MIC, như các đợt trước; cả 14
đều đạt. Một phép so theo họ hiếm chỉ chạy nếu có từ **20** bộ gen mang họ hiếm trong tập giữ lại của
thuốc đó; dưới mức ấy thì thuốc đó không vào phép so và phải khai ra.

## 2. Hai nhánh

| mã | nhánh |
|---|---|
| **A** | thứ tự có kiểm duyệt, khớp **riêng từng thuốc** (chính là M2 của đợt HD) |
| **B** | thứ tự có kiểm duyệt, hệ số **hạng thấp dùng chung** 14 thuốc, `d` thuộc {1, 2, 3, 5} |

Chia vẫn là bỏ một serovar. `d` và hệ số phạt chọn **bên trong** tập huấn luyện của từng fold. Thước đo:
log hợp lý có kiểm duyệt (thước đo đúng của mô hình này) và EA chặt.

## 3. Dự đoán

| mã | dự đoán | tin |
|---|---|---:|
| HG1 | B hơn A trên log hợp lý ở **từ 8 trên 14** thuốc | 60 |
| HG2 | Mức hơn của B lớn hơn ở **khối beta lactam** so với ngoài khối | 70 |
| HG3 | Trên EA chặt, B **không** hơn A quá **0,01** tính trung bình 14 thuốc | 65 |
| HG4 | Hạng `d` được chọn nhiều nhất qua các fold là **3 hoặc nhỏ hơn** | 55 |
| HG5 | Ở bộ gen mang họ gene thấy dưới 10 lần trong tập huấn luyện, B hơn A trên log hợp lý ở **từ 8 trên 14** thuốc | 55 |
| HG6 | Hiệu giữa B và A trên EA chặt **nhỏ hơn biên độ tám fold** của nhánh A ở **từ 10 trên 14** thuốc | 60 |

## 4. Quy tắc đọc, chốt trước

- **HG5 là câu có nội dung nhất**, vì nó hỏi đúng chỗ dự án đã ghi là hỏng. Nếu HG1 đạt mà HG5 trượt
  thì phải viết: học chung giúp nói chung nhưng **không** giúp ở chỗ nó được dựng ra để giúp.
- **HG6 là cái phanh.** Đêm trước đã cho thấy biên độ tám fold lên tới 0,955 và nó đã lật một kết luận.
  Nếu HG6 đạt, tức hiệu nằm trong biên độ, thì **không được khẳng định B hơn A trên EA theo từng thuốc**,
  dù HG1 có đạt trên log hợp lý.
- Nếu HG2 trượt, không được viết rằng học chung giúp nhờ tương quan: phải đi tìm lời giải khác hoặc
  nhận là chưa biết.
- Không được gọi phân tích hạng thấp là mới: đó là kỹ thuật chuẩn (reduced rank regression). Phần có
  thể mới là áp nó vào mô hình thứ tự **có kiểm duyệt** cho MIC, và đo ở chỗ họ gene hiếm.
- Mọi so sánh phải báo kèm biên độ tám fold, theo đúng bài học đêm trước.

## 5. Phải báo dù kết quả thế nào

Cả hai thước đo cho cả hai nhánh trên 14 thuốc; `d` được chọn ở từng fold; biên độ tám fold của cả hai
nhánh; bảng theo khối beta lactam và ngoài khối; và danh sách thuốc bị loại khỏi phép so họ hiếm.
