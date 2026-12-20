# Chốt trước đợt HAP: thay phần tuyến tính bằng mạng một lớp ẩn trong đường ống khuyến nghị, kiểm xác nhận trên mười serovar mới

Viết 21:07 ngày 14/12/2026 (giờ máy, lệnh `date` chạy riêng ngay trước). Đêm 91. **Không sửa tệp này
sau khi chạy.** Chưa có con số nào của mạng một lớp ẩn trên serovar mới, và chưa có con số nào của nhánh
tuyến tính dưới nhãn đúng trên serovar mới (đợt HAL của phiên khác đang chạy cái sau; em không đọc kết
quả của nó trước khi chấm đợt này).

## Vì sao

Đợt HAI thử bốn biểu diễn học trong cùng hàm hợp lý có kiểm duyệt. Mạng đồ thị thua. Mạng một lớp ẩn
(`mlp`, 16 đơn vị tanh, độ phạt 3 chọn trên bốn thuốc ngoài nghiên cứu) không đạt quy tắc "mô hình mạnh
hơn" về log hợp lý, nhưng bỏ sót ít hơn tuyến tính dưới cả hai nhãn và cả hai cách hiệu chuẩn (nhãn
đúng, cách khuyến nghị: 0,0224 so với 0,0274), lại gọi chắc nhiều hơn chút. Nó là **một trong bốn nhánh**,
nên đó là manh mối chứ chưa phải kết quả. Đợt này là phép xác nhận: **một** thay đổi kiến trúc, chọn trên
cohort, kiểm trên dữ liệu chưa ai dùng để chọn, là mười serovar mới của đợt HAG.

## Thiết kế

- **Hai nhánh, chỉ khác phần dự báo eta(x)**: `lin` là đúng `BoDuDoanMIC` (hợp lý cân bằng lớp qua
  `mo_hinh_thu_tu_w.fit_w`, gộp điểm lệch chéo dòng, hiệu chuẩn lại bằng tỉ số mật độ, alpha 0,10);
  `mlp` thay eta tuyến tính bằng eta = w2 · tanh(W1'x + b1) của `hai_mo_hinh`, 16 đơn vị, độ phạt
  lam = 3 (tệp `hai_lam_chot.json`), **cùng trọng số cân bằng lớp nhân vào log hợp lý từng quan sát**,
  L-BFGS tối đa 1.500 bước như HAI, hạt giống khởi tạo từ MD5 của (thuốc, "HAP", tên lần khớp). Mọi thứ
  khác (lưới mức, điểm lệch, tỉ số mật độ tính trên 30 cột đặc trưng, ngưỡng) dùng chung một mã.
- **Cổng G0**: nhánh `lin` của mã mới phải cho cận trên **trùng từng bộ gen** với `BoDuDoanMIC` trên một
  thuốc (chloramphenicol, khung HAG). Với trọng số toàn 1, hàm khớp mlp có trọng số phải cho cùng giá trị
  mục tiêu với `hai_mo_hinh.fit_hoc` tới 1e-8. Trượt cổng thì sửa mã, không chấm.
- **Khung chính (xác nhận)**: khung HAG nguyên vẹn. Huấn luyện trên tám serovar cohort, đặc trưng sp_gene
  cách P1a, chín thuốc trong `hag_thuoc_giu.csv`; áp cho mười serovar mới, mỗi serovar một lô. **Nhãn
  kháng đúng** (`hah_kha_thi.nhan_khang(..., "kiem_duyet")`), cho cả trọng số lớp lẫn phép chấm.
- **Khung phụ (mô tả)**: bỏ một serovar trên cohort, ma trận X, bảy thuốc có ngưỡng, nhãn đúng, như đợt
  HAO. Không chấm; dùng để đặt cạnh con số 0,0219 và 0,7593 của bài.

Đếm khả thi (chạy trước khi viết tệp này, nhãn đúng, mười serovar mới, bảy thuốc có ngưỡng): **2.172**
quan sát kháng, 1.508 của Typhimurium, 664 ngoài Typhimurium; sulfisoxazole 1.088, amoxicillin
clavulanic 435, cefoxitin 370, gentamicin 199, chloramphenicol 69, nalidixic 10, ciprofloxacin 1.

## Đại lượng

- **Bỏ sót**: số quan sát kháng được gọi chắc nhạy (cận trên một phía tại hoặc dưới ngưỡng S), chia số
  quan sát kháng, gộp trên bảy thuốc và mười serovar, **mọi** quan sát (cả kiểm duyệt).
- **Dám quyết**: tỉ lệ quan sát được gọi chắc nhạy, gộp như trên.
- **Độ phủ**: trung bình theo ô của độ phủ hai phía trên quan sát đo chính xác, ô có từ 20 quan sát chính
  xác, như HAG.

## Dự đoán

| mã | tin | điều đoán |
|---|---|---|
| HAP1 | 55 | `mlp` bỏ sót **ít hơn** `lin`, gộp, mười serovar mới |
| HAP2 | 70 | dám quyết của `mlp` không thấp hơn `lin` quá 0,02 |
| HAP3 | 75 | độ phủ theo ô của `mlp` cách `lin` không quá 0,02 |
| HAP4 | 50 | ngoài Typhimurium, `mlp` bỏ sót ít hơn `lin` |
| HAP5 | 40 | `mlp` bỏ sót ít hơn `lin` ít nhất **20 phần trăm** tương đối, gộp |

## Quy tắc đọc, viết trước

- Bản thảo chỉ được viết "thay phần tuyến tính bằng mạng một lớp ẩn làm tốt hơn trên serovar mới" nếu
  **HAP1, HAP2 và HAP5 cùng đạt**. Nếu HAP1 đạt mà HAP5 trượt thì viết "không có khác biệt đáng kể",
  không viết "tốt hơn".
- Nếu `mlp` bỏ sót **nhiều hơn** `lin` thì manh mối của HAI coi như không xác nhận, và bản thảo nói thế.
- Nếu kết luận của HAP1 đổi chiều khi bỏ sulfisoxazole (thuốc chiếm một nửa số ca kháng) thì phải nói.
- Không có quy tắc rỗng nào chặn: số ca kháng đã đếm ở trên.
