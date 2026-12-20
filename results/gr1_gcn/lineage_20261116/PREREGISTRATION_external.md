# Chốt trước: kiểm giả thuyết AmpC trên cohort ngoài

Viết **trước khi nhìn bất kỳ nhãn nào** của cohort ngoài, ngày 16/11/2026.

Tới thời điểm viết file này, thứ duy nhất em đã xem của
`results/seqgraph_data/external_*.csv` là **dòng tiêu đề**: cột thuốc và tên các
họ determinant. Em chưa đọc một giá trị nhãn nào, chưa đếm, chưa chạy gì.

---

## 1. Vì sao cần kiểm

Ở cohort Typhimurium 1.167 bộ gen, phân tích hậu nghiệm tìm ra một nguyên tố di
động có mặt ở 65 bộ gen, gồm bốn cột `FKE51_24750`, `EEK86_04735`, `group_8256`,
`group_2239` mà không bộ gen nào mang lẻ một cột. Ai mang nó thì **kháng cả bốn
beta lactam, không trừ một mẫu nào**: AMP, AUG, AXO, FOX đều 1,00 trong khi nền
chung chỉ 0,06 đến 0,17.

Đó là chữ ký kinh điển của một **AmpC trên plasmid**, họ blaCMY. Nhưng bốn cột
đó không có trình tự trong catalog nên chưa định danh được, và quan trọng hơn,
**phát hiện là hậu nghiệm**: em tìm ra nó sau khi đã xem kết quả.

Cohort ngoài cho một phép kiểm độc lập thật sự: 2.675 bộ gen, 8 serovar **khác**
Typhimurium, nguồn BV-BRC chứ không phải NARMS, và nó có sẵn một cột determinant
tên **`CMY`** cùng nhãn của đúng năm thuốc đang xét.

---

## 2. Giả thuyết, phát biểu dưới dạng cơ chế

AmpC trên plasmid thủy phân cephamycin. Vì vậy:

- **H1.** Mang `CMY` thì kháng **FOX** (cefoxitin). Đây là dự đoán sắc nhất, vì
  trong Salmonella, AmpC gần như là cơ chế phổ biến duy nhất gây kháng cefoxitin.
  Nên `CMY` phải vừa **chính xác cao** vừa **độ nhạy cao** với FOX.
- **H2.** Mang `CMY` thì kháng **AXO** (ceftriaxone) với **chính xác cao** nhưng
  **độ nhạy thấp hơn H1**, vì ở serovar khác còn ESBL kiểu CTX-M cũng gây kháng
  ceftriaxone mà **không** gây kháng cefoxitin. Cohort ngoài có sẵn cột `CTX-M`.
- **H3.** Mang `CMY` thì kháng **AMP** và **AUG** với chính xác cao, nhưng độ
  nhạy thấp, vì AMP và AUG còn nhiều cơ chế khác, trong đó có `TEM`.
- **H4.** Mang `FloR` thì kháng **CHL**, chính xác cao.

---

## 3. Con số cam kết trước

Em cam kết các ngưỡng sau. Nếu kết quả không đạt thì phải ghi là giả thuyết
không được xác nhận, không được nới ngưỡng sau khi nhìn số.

| Mã | Phát biểu | Ngưỡng cam kết |
|---|---|---|
| H1a | Precision của `CMY` với FOX | ≥ 0,85 |
| H1b | Recall của `CMY` với FOX | ≥ 0,60 |
| H2a | Precision của `CMY` với AXO | ≥ 0,85 |
| H2b | Recall AXO **thấp hơn** recall FOX | recall(AXO) < recall(FOX) |
| H3a | Precision của `CMY` với AMP và AUG | ≥ 0,85 cả hai |
| H3b | Recall AMP và AUG **thấp hơn** recall FOX | cả hai < recall(FOX) |
| H4 | Precision của `FloR` với CHL | ≥ 0,85 |
| H5 | `CTX-M` kháng AXO nhưng **không** kháng FOX | precision(CTX-M, AXO) ≥ 0,85 và tỉ lệ kháng FOX trong nhóm mang CTX-M mà không mang CMY **thấp hơn** 0,50 |

H5 là phép kiểm nghiêm nhất, vì nó đòi hai determinant phải tách ra đúng theo cơ
chế dược lý, chứ không chỉ cùng tương quan với "mẫu này kháng nhiều thứ".

---

## 4. Cách tính

Luật không có tham số nào: dự đoán kháng khi và chỉ khi cột determinant tương
ứng bằng 1. Tính precision, recall, F1 trên toàn bộ bộ gen ngoài có nhãn cho
thuốc đó, bỏ qua bộ gen thiếu nhãn. Báo cáo kèm tỉ lệ kháng nền của từng thuốc,
vì precision phải được đọc so với nền.

Báo cáo thêm theo từng serovar, để thấy kết luận có đứng ở mọi serovar không hay
chỉ do một serovar chi phối.

Không tinh chỉnh gì. Không chọn ngưỡng. Không bỏ serovar nào sau khi nhìn số.

---

## 5. Giới hạn đã biết trước

- Cột `CMY` của cohort ngoài là chú giải determinant của pipeline cũ, **không
  phải** cùng một cột với bốn cột Roary ở cohort Typhimurium. Nên đây là phép
  kiểm **giả thuyết cơ chế**, không phải phép kiểm chính bốn cột đó.
- Nhãn của hai cohort đến từ hai nguồn khác nhau, NARMS và BV-BRC, nên ngưỡng
  diễn giải kháng sinh đồ có thể không trùng khít.
- Kết quả dương không chứng minh bốn cột Roary kia **là** blaCMY. Nó chỉ chứng
  minh cơ chế mà em suy ra từ kiểu hình là đúng và chuyển được sang serovar khác.
