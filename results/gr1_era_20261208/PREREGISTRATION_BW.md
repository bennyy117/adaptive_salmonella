# Chốt trước, đợt BW: thứ tự của GCN đến từ đâu (08/12/2026, đêm thứ mười sáu)

## Chuyện gì đang treo

Đợt BV cho thấy GCN của bài báo, kể cả khi được trao đúng ngân sách gọi kháng của luật, vẫn bỏ sót 59 trên
103 ô kháng, so với 5 của luật. Nhưng diện tích ROC của nó vẫn 0,65 tới 0,85, nghĩa là nó xếp hạng tốt hơn
tung đồng xu. Câu hỏi: **thông tin ấy đến từ đâu**, khi đầu vào của nó không chứa gene kháng nào.

## Những gì em đã biết trước khi chạy

- Mỗi nút của đồ thị GCN chỉ mang ba số: bậc trong đồ thị của bộ gen, điểm STRING trung bình của các cạnh kề,
  độ dài protein. Không có định danh protein (đã ghi trong `results/gr1_gcn/BO_SUNG_FEATURE_KIEN_TRUC_DOI_CHIEU_VI.md`).
- **Đêm nay em đếm, và đó là một sự thật tra được chứ không phải dự đoán:** chỉ 812 trên 18.125 cột accessory
  ánh xạ được sang protein STRING và trở thành nút. Trong 35 cột mang tên gene kháng, chỉ ba cột là nút
  (`aphA`, `aadA`, `aac(6')`), và cả ba có mặt ở 1.154 tới 1.165 trên 1.167 bộ gen, tức bản tương đồng trên
  nhiễm sắc thể, không phân biệt được ai. Mọi gene thu nhận (`tet(A)`, `tet(B)`, `sul1`, `sul2`, `floR`,
  `aadA1`, `blaTEM` và các gene khác) **không** nằm trong đồ thị. Các cột đánh dấu của đợt BT cũng không.
- Diện tích ROC đã công bố trên 234 bộ gen tập kiểm: AMP 0,789, AUG 0,835, AXO 0,669, CHL 0,848, FOX 0,649,
  trung bình 0,758.
- Em **chưa** tính diện tích ROC của bất cứ mô hình đơn giản nào trên đúng phép chia ấy.

## Định nghĩa, chốt trước khi chạy

- **Phép chia và nhãn:** đúng phép chia đã công bố (`data/gr1_gcn/splits.json`), học trên tập huấn luyện cộng
  tập kiểm tra của GCN (933 bộ gen), chấm diện tích ROC trên 234 bộ gen tập kiểm. Nhãn là nhãn của GCN
  (`graphs.npz`), để so được với con số đã công bố.
- **Năm đối chứng:**
  - (i) **S1:** chỉ số nút của đồ thị, chiều lấy theo dấu tương quan trên tập học.
  - (ii) **S5:** hồi quy logistic L2 trên năm con số tóm tắt mỗi bộ gen (số nút, số cạnh, bậc trung bình, điểm
    STRING trung bình, độ dài protein trung bình), chuẩn hóa trên tập học.
  - (iii) **Dòng:** chỉ cụm dòng `k300`; điểm là tỉ lệ kháng của cụm ấy trên tập học, kéo về tỉ lệ chung với
    một quan sát giả; cụm không có trong tập học lấy tỉ lệ chung.
  - (iv) **Nút có định danh:** L1 trên sự hiện diện của 812 protein nút (gộp theo protein như lúc dựng đồ thị).
  - (v) **Accessory:** L1 trên 4.073 cột accessory như mọi đợt khác.
  - C của (ii), (iv), (v) chọn bằng CV 5 phần trong tập học theo diện tích ROC, lưới 0,01 tới 10.

## Dự đoán, viết trước khi chạy

**BW1.** S5 đạt diện tích ROC trung bình năm thuốc **ít nhất 0,708**, tức trong vòng 0,05 của GCN. Tin chừng 50
phần trăm.

**BW2.** Đối chứng dòng **hơn GCN** ở **ít nhất 3 trên 5** thuốc. Tin chừng 55 phần trăm.

**BW3.** Đối chứng nút có định danh **hơn GCN** ở **ít nhất 4 trên 5** thuốc. Tin chừng 75 phần trăm.

**BW4.** Đối chứng accessory hơn đối chứng nút có định danh **ít nhất 0,05** diện tích ROC trung bình. Tin chừng
85 phần trăm.

## Luật đọc kết quả, chốt trước

- BW1 hoặc BW2 đạt: thứ tự của GCN tái tạo được bằng cỡ đồ thị hoặc bằng dòng, tức nó đang nhận ra **bộ gen
  thuộc dòng nào**, không phải gene kháng nào.
- BW3 đạt: chính tập protein GCN được cho đã chứa nhiều thông tin hơn GCN rút ra, nên chỗ yếu là **bỏ định danh
  nút**, không chỉ là thiếu gene.
- BW4 đạt: phần còn thiếu nằm ở các gene không ánh xạ được, tức chỗ yếu thứ hai là **đầu vào**.

## Phải báo dù kết quả thế nào

- Diện tích ROC theo từng thuốc của GCN và năm đối chứng; C đã chọn; tương quan của số nút với nhãn.

## Không được nói

- Một phép chia ngẫu nhiên đã công bố, 234 bộ gen; mỗi thuốc chỉ vài chục ca kháng.
- Đối chứng học trên 933 bộ gen trong khi GCN học trên 816 và dùng 117 để chọn epoch.
