# Bổ sung hậu nghiệm, viết sau khi đã xem E, F, G, H

## Đã thấy
- E3: mô hình học hơn luật phá hoà ngẫu nhiên nhiều nhất ở **AXO (+0,0996, khoảng loại trừ 0)**, và
  luật AXO có **25 ô báo nhầm** trong khi mọi thuốc khác chỉ 4 tới 10.
- H2: 23 trong 27 ô báo nhầm AXO của luật là do `blaHERA`, họ gene gây kháng AMP (17 trên 17) mà
  **không** gây kháng AXO (0 trên 17).

Hai điều đó cùng chỉ một chỗ: phần hơn của mô hình học ở AXO có thể chỉ là nó học được rằng
`blaHERA` không gây kháng cephalosporin, tức sửa một lỗi của catalog chứ không phải tìm ra cơ chế.

## I1 (hậu nghiệm). Chạy lại E2 và E3 với luật đã bỏ `blaHERA` khỏi AXO
Không đổi gì khác: cùng ô, cùng mô hình, cùng mốc phá hoà ngẫu nhiên.
- Đọc: nếu phần hơn của mô hình ở AXO tụt về mức không phân định thì câu phải viết là *mô hình học
  không hơn một catalog đúng*, và phần hơn đo được ở E3 là **giá của một lỗi catalog**.
- Em không đặt ngưỡng vì đây là hậu nghiệm; chỉ báo khoảng tin cậy trước và sau.

## I2 (hậu nghiệm). Cột dự đoán chính thức của NARMS là gì
G cho thấy cột `Predictive Resistance Pattern` trùng **từng ô** với luật tra gene của em ở
streptomycin. Kiểm tiếp cho cả 7 thuốc có MIC: nếu trùng khắp thì cột đó không phải nguồn độc lập,
và mọi phép so "luật so với dự đoán của NARMS" trong dự án là so một thứ với chính nó.

## I3 (hậu nghiệm). F1 trượt, vì sao
Em đoán mọi mô hình bỏ sót nhiều hơn ở 2015 và 2016; thực tế trung bình **ngược chiều** (−0,022), và
kiến trúc tập gene bỏ sót 0,090 ở 2015 tới 2016 so với 0,215 ở 2017 tới 2022. Tập test chỉ có 98 bộ
gen của thời kỳ đầu và **4** trong 20 bộ gen kháng trống, nên nó không đo được điều em định đo. Phép
đo đúng phải dùng toàn cohort, mà muốn vậy thì phải huấn luyện lại, tức ra ngoài phạm vi "chỉ dùng
dự đoán đã lưu". Em ghi F1 là **trượt** và nêu lý do, không chạy thêm để cứu nó.
