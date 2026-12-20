# Soát độc lập bản thảo đợt HC, HD, HE (14/12/2026)

Một agent độc lập được giao bản thảo tiếng Anh cùng các tệp nguồn, với lệnh đi tìm chỗ **sai**, không
tóm tắt. Nó trả về **mười bảy vấn đề**. Em kiểm chín vấn đề nặng nhất bằng phép tính lại của chính mình;
**chín trên chín đều đúng**. Dưới đây là từng vấn đề, phép kiểm, và chỗ đã sửa.

## 1. Nặng nhất: con số −15,38 là của hằng số B0, không phải của hồi quy M1

Tổng kết mục 5 và 9.3, và bản thảo mục 3.6, đều viết rằng **M1** ở ceftriaxone cho μ bằng **âm 15,38**.
**Sai.** Con số ấy đến từ `H.fit_const`, tức phép khớp **hằng số**, tức nhánh **B0**.

Kiểm lại từ `hd_du_doan.csv`, cột dự đoán từng bộ gen:

| ceftriaxone, sàn panel âm 2,00 | trung bình | nhỏ nhất | lớn nhất | cách sàn |
|---|---:|---:|---:|---:|
| **B0 hằng số** | **âm 15,41** | âm 17,37 | âm 14,36 | **13,41 bậc dưới sàn** |
| **M1 hồi quy** | **âm 5,14** | âm 8,31 | 7,04 | 3,14 bậc dưới sàn |

Trên **mọi** thuốc, dự đoán nhỏ nhất của M1 là âm 12,04, nên M1 **chưa bao giờ** xuống âm 15,38.

**Hệ quả.** Mục 3.6 của bản thảo dùng con số ấy để biện minh cho việc bỏ Gauss có kiểm duyệt ở dạng
**hồi quy**, trong khi chỗ sụp đo được là ở dạng **hằng số**. Câu đúng, và em đã viết lại theo nó:
**91,2 phần trăm dự đoán ceftriaxone của M1 nằm dưới sàn panel**, và đó mới là lý do EA chặt của nó
bằng 0,056. Hiệu ứng có thật nhưng nhẹ hơn hẳn điều em đã viết.

## 2. "Đúng 0,000 khi kiểm duyệt dưới 0,3" là trung vị, không phải phổ quát

Trong 15 cặp kiểm duyệt dưới 0,3 của đợt HE, chỉ **5 cặp** có chênh lệch đúng bằng 0; **10 cặp khác
không**, lớn nhất **0,2520**. Và hai cặp có kiểm duyệt **đúng bằng 0** vẫn chênh **0,0983** và âm 0,0044.

Nên câu "đúng 0,000 khi không có kiểm duyệt" ở mục 10 của tổng kết **sai**, và đã sửa thành trung vị.
Lưu ý câu "đúng bằng không" ở mục 9.1 (Salmonella, EA chặt so với EA khoan dung) thì **đúng thật** cho
cả bảy thuốc; hai phép so ấy khác nhau và bản thảo đã gộp nhầm chúng.

## 3. Mười bốn dự đoán được đăng ký, không phải mười ba, và HC6 chưa chấm

`PREREGISTRATION_HC.md` đăng ký HC1 tới HC7, `PREREGISTRATION_HD.md` đăng ký HD1 tới HD7. Tổng **14**.
Tổng kết chỉ chấm 13: **HC6 không xuất hiện ở đâu cả**.

Tệ hơn, HC6 (bỏ một serovar thì mọi nhánh có đặc trưng mất EA nhiều hơn sàn) **không chấm được từ tệp đã
lưu**: `hc_fold.csv` chỉ có `n_te, n_tr, lam_B2, lam_M1`, không có EA theo từng fold. Cả hai tiền đăng ký
đều bắt phải báo biên độ qua tám lần bỏ serovar, và em **chưa báo**.

## 4. HC7 chỉ đạt nếu thay nhánh đã đăng ký bằng nhánh hậu nghiệm

HC7 viết: có ít nhất một thuốc mà B3 thua **sàn hằng số B0**. Với B0 đúng định nghĩa ở mục 2 của tiền
đăng ký (hằng số khớp bằng hợp lý có kiểm duyệt), **B3 thắng B0 ở 14 trên 14 thuốc**, nên HC7 **trượt**.
Nó chỉ đạt khi thay bằng B0m, hằng số theo giá trị hay gặp, mà B0m là nhánh **hậu nghiệm**.

**Chấm lại cho đúng: 14 dự đoán, 8 đạt, 5 trượt, 1 chưa chấm được.**

| | đạt | trượt | chưa chấm |
|---|---|---|---|
| HC | HC1, HC2, HC4, HC5 | HC3, **HC7** | **HC6** |
| HD | HD2, HD4, HD5, HD7 | HD1, HD3, HD6 | |

## 5. Tiêu đề và tóm tắt mạnh hơn quy tắc đọc cho phép

HD1 **trượt** ở 1 trên 14, và quy tắc đọc đã chốt viết rõ: được phép nói quy ước đổi **con số** rất
nhiều, **không** được nói quy ước đổi **kết luận so sánh**. Tiêu đề bản thảo và câu tóm tắt đọc ra đúng
cái bị cấm, và mục 3.3 không hề nói rằng quy ước **giữ nguyên** thứ hạng B2 với M1 ở **13 trên 14**
thuốc. Đã thêm câu ấy và đổi tiêu đề.

## 6. Tetracycline: 52,2 cộng 41,9 bằng 94,1, không bằng 94,6

Số đúng, đếm lại trên 1.717 bộ gen: **trái 53,5 phần trăm, phải 41,1**, tổng 94,6. Con số cũ sai cả hai
vế và tự mâu thuẫn ngay trong câu.

## 7. Ngưỡng 37 phần trăm sai

Bảy thuốc có swing đúng bằng 0, và thuốc kiểm duyệt cao nhất trong số đó là **gentamicin ở 0,3739**,
tức **trên** 37 phần trăm. Chỉ có sáu thuốc ở mức từ 0,37 trở xuống. Đã sửa thành 37,4.

## 8. "Kiểm duyệt một mình không phá định danh" nói quá

`doi_chung_dinh_danh.csv` cho thấy μ vẫn khớp đúng ở 95,4 phần trăm kiểm duyệt (lệch 0,15), **nhưng** độ
cong của log hợp lý sập từ **5,2759 xuống 0,5994**, tức mất 89 phần trăm, chỉ do kiểm duyệt. Đối chứng
hai đỉnh sập từ 2,2847 xuống 0,3100. So 0,5994 với 0,3100 là chênh 1,9 lần, không phải tương phản về
chất như em đã viết. Hai phép sinh còn xuất phát từ hai mốc khác nhau. Đã viết lại.

## 9. Những chỗ còn lại, đã sửa hoặc đã ghi rõ

- **VME có trong bảng cho 9 thuốc**, gồm cả ciprofloxacin và nalidixic, trong khi bản thảo nói chỉ tính
  cho 7 và nói ciprofloxacin "không mang được VME". Và bản thảo **bỏ nalidixic** khỏi danh sách loại
  trừ, trong khi tổng kết loại cả ba.
- **M2 trộn hai cách đọc.** "Hơn M1 ở 13 trên 14" đúng cho cách đọc **kỳ vọng**; theo cách đọc **bậc lớn
  nhất**, thứ mà phần Bàn luận khuyên dùng, là **12 trên 14**. Và "đọc bậc tốt hơn ở 13 trên 14" đúng cho
  **trúng khoảng**, còn trên EA chặt thì bậc chỉ hơn ở 3 và kém ở 8.
- **HD3 trượt (1 trên 14) không được báo trong bản thảo.** Tiền đăng ký buộc, khi HD3 trượt, phải nghi
  phép cài trước và chạy đối chứng trên dữ liệu sinh từ chính mô hình thứ tự; đối chứng ấy **có** trong
  `verify.py` nhưng bản thảo không nhắc.
- **Không có VME cho M2 ở bất kỳ tệp nào**, nên câu "nhánh duy nhất tốt trên thước đo lâm sàng" không
  kiểm được. Và B0m, một hằng số, đạt EA 0,9777 với trúng khoảng 0,9406 ở trimethoprim.
- **Hằng số âm 30 so hai mẫu số khác nhau**: 0,901 và 0,941 tính trên cohort điều tra, còn 0,930 và
  0,943 của M1 tính trên cohort mô hình. Trên cùng cohort mô hình, hằng số âm 30 cho 0,9027 và 0,9406.
- **Cohort không phải 2.518 bộ gen** mà 2.675 bản ghi, trong đó 1.718 có MIC đo thật.
- **Đợt HE không có tiền đăng ký** và bản thảo không nói, trong khi tổng kết có khai.
- **HC1 không phải phát hiện** (tiền đăng ký ghi rõ), mà tóm tắt lại dẫn nó như kết quả đầu.
- **Ngưỡng "quá nửa" ở phần Bàn luận** không đỡ được bởi đợt lặp lại: ở đó chênh lệch là 0,098 ngay tại
  kiểm duyệt bằng 0.

## 10. Bài học

Đây là lần đầu dự án cho agent soát một bản thảo **ngay trong đêm viết nó**, và nó tìm ra mười bảy vấn
đề trong đó **một chỗ quy sai nhánh** làm hỏng lập luận trung tâm của một mục. Hai điều đáng nhớ:

1. **Khi một con số sinh ra từ một hàm dùng chung, phải truy xem hàm ấy đang chạy cho nhánh nào.** Em
   gọi `fit_const` trong một đoạn dò nhanh rồi gán kết quả cho M1 vì đang nghĩ về M1.
2. **Một câu "đúng bằng không" phải kiểm là phổ quát hay trung vị** trước khi viết, và phải nói rõ nó
   thuộc phép so nào.
