# Tiền đăng ký đợt HM: tập dự đoán nói gì về quyết định nhạy hay kháng

Viết **05:47 ngày 14/12/2026** (đã chạy `date`). Viết **trước khi chạy bất kỳ mô hình nào**. Dữ liệu là
**Salmonella**.

## Vì sao đợt này

Ba đợt vừa rồi làm việc trong lòng máy móc thống kê: độ phủ, bề rộng, ngưỡng. Nhưng người dùng cuối không
đọc log hợp lý, họ đọc **nhạy hay kháng**. Nếu một tập dự đoán không nói được gì về quyết định ấy thì nó
chỉ là bài tập thống kê.

May là tập dự đoán có một cách đọc tự nhiên sang quyết định. Với ngưỡng CLSI (S tối đa, R tối thiểu):

- Tập nằm **trọn** dưới ngưỡng nhạy, gọi là **chắc nhạy**.
- Tập nằm **trọn** trên ngưỡng kháng, gọi là **chắc kháng**.
- Tập **vắt qua** ngưỡng, gọi là **không chắc**, và đúng ra nên trả về phòng xét nghiệm.

Đây không phải mô hình mới; đây là cách **đọc** tập có sẵn của đợt HK. Câu hỏi là nó có ích không.

## Cách làm, chốt trước

Nền là nhánh thắng của đợt HK, conformal chéo theo dòng, mức danh nghĩa 0,90, chia theo serovar, chấm
trên quan sát đo chính xác.

So với **nền điểm**: lấy mức nặng nhất của chính mô hình rồi phân loại theo ngưỡng, không có tập, không
có từ chối. Đây là cách làm hiện hành.

Bảy thuốc có ngưỡng trong bảng CLSI của dự án: nalidixic acid, amoxicillin clavulanate, chloramphenicol,
ciprofloxacin, gentamicin, cefoxitin, sulfisoxazole. **Không tự đặt ngưỡng mới** cho azithromycin,
streptomycin, ceftiofur, nên ba thuốc ấy ra khỏi đợt này và phải nói rõ là đã bỏ.

## Sáu dự đoán

| mã | dự đoán | tin |
|---|---|---:|
| **HM1** | Trong nhóm **chắc**, tỉ lệ sai nhạy kháng thấp hơn nền điểm, ở **từ 6 trên 7** thuốc | 75 |
| **HM2** | Tỉ lệ bộ gen được xếp **chắc** đạt **từ 0,70** ở **từ 5 trên 7** thuốc | 55 |
| **HM3** | Sai nghiêm trọng (kháng bị gọi là nhạy) trong nhóm chắc **không quá một nửa** nền điểm, ở **từ 4 trên 7** thuốc có từ 20 ca kháng | 60 |
| **HM4** | Nhóm **không chắc** giàu bộ gen có MIC thật **sát ngưỡng** (trong một bậc) gấp **từ 2 lần** nhóm chắc, ở **từ 5 trên 7** thuốc | 70 |
| **HM5** | Tỉ lệ sai trong nhóm chắc của conformal **chéo theo dòng** thấp hơn của conformal **chuẩn**, ở **từ 4 trên 7** thuốc | 55 |
| **HM6** | Ở nalidixic acid, nơi chỉ 1,4% kháng, tỉ lệ xếp **chắc** đạt **từ 0,95** | 65 |

**HM1 là câu chính**, và nó phải đúng thì cả hướng mới có nghĩa. **HM2 là câu canh chừng**: nếu phương
pháp chỉ dám quyết ở một phần nhỏ bộ gen thì nó vô dụng dù sai ít.

## Quy tắc rỗng, chốt trước

- Một thuốc chỉ **đạt** nếu có từ **200** quan sát đo chính xác và có **cả hai** lớp nhạy và kháng, mỗi
  lớp từ **10** ca.
- HM3 chỉ tính ở thuốc có từ **20** ca kháng thật trong tập chấm.
- HM4 chỉ tính ở thuốc có từ **10** bộ gen trong nhóm không chắc.
- Nếu dưới **4** thuốc đạt thì dự đoán ấy **không phải phép thử**.

## Quy tắc đọc, chốt trước

- Nếu **HM1 trượt** thì phải viết rằng **tập dự đoán không giúp gì cho quyết định lâm sàng**, và cả hướng
  conformal này chỉ còn giá trị thống kê, không có giá trị dùng được. Không được giấu câu đó.
- Nếu HM1 đạt mà **HM2 trượt** thì phải viết rõ: nó sai ít **vì nó né nhiều**, và phải báo con số né.
- Nếu **HM4 trượt**, tức nhóm không chắc không giàu ca sát ngưỡng, thì không được nói phương pháp "biết
  nó không biết ở đúng chỗ khó"; phải đi tìm xem nó né cái gì.
- Nếu **HM5 trượt** thì phải viết rằng ở tầng quyết định, chéo theo dòng **không hơn** conformal chuẩn,
  dù ở tầng độ phủ thì có.
- Mọi cách đọc nghĩ ra sau khi thấy số phải ghi rõ là **hậu nghiệm**.

## Bổ sung lúc 05:48, vẫn trước khi chạy: xử lý vùng trung gian

Cách đọc tập chỉ trả về **nhạy**, **kháng** hoặc **không chắc**; nó không bao giờ trả về **trung gian**.
Nên nếu để bộ gen có MIC thật rơi vào vùng trung gian ở trong mẫu số thì chúng **luôn luôn** bị tính là
sai, cho cả nhánh tập lẫn nền điểm, và con số mất nghĩa.

Chốt trước: **tỉ lệ sai tính trên bộ gen có nhãn thật là nhạy hoặc kháng, loại vùng trung gian**. Áp
dụng y hệt cho cả hai nhánh. Số bộ gen trung gian bị loại phải báo theo từng thuốc.

Đây là cách ngành vẫn làm khi báo sai nghiêm trọng và sai lớn, và sổ bẫy của dự án đã ghi vùng trung gian
là chỗ dễ sai.
