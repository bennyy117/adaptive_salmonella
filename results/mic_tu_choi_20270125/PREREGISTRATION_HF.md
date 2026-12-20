# Tiền đăng ký đợt HF: mô hình MIC biết lúc nào nó không biết

Giờ máy khi viết tệp này: **02:47 ngày 14/12/2026** (giờ thật, đã chạy `date` ngay trước khi viết).

## 0. Vì sao hướng này

Kết luận sâu nhất của cả dự án, qua hơn sáu mươi đêm, là **phần dư không rút được bằng đầu vào hiện có**:
bảng tra gene là trần cho phân loại kháng, và phần lớn ô sai còn lại là lỗi nhãn hoặc lỗi bản ghi chứ
không phải sinh học chưa biết. Khi phần dư không rút được, câu trả lời thực dụng **không** phải một dự
đoán điểm tốt hơn, mà là một mô hình **nói được chỗ nào nó không đáng tin**.

Đêm trước vừa dựng được thứ cho phép làm điều đó: mô hình thứ tự có kiểm duyệt M2 cho hẳn một **phân bố**
trên lưới pha loãng, thứ mà mọi mô hình điểm trong y văn MIC không có. Đợt này hỏi: **phân bố ấy có chỉ
đúng chỗ mô hình sẽ sai không?**

Đây là đóng góp thuật toán, không phải mô hình lớn hơn: thêm một phép đọc độ tin từ phân bố đã có, rồi
cho mô hình quyền **từ chối trả lời**.

## 1. Món nợ của đợt trước, trả trong đợt này

Phép soát độc lập chỉ ra rằng **HC6 chưa chấm được** vì `hc_fold.csv` không lưu EA theo từng fold, và
rằng **biên độ qua tám lần bỏ serovar** mà cả hai tiền đăng ký bắt phải báo thì chưa báo. Đợt này lưu đủ
chỉ số theo fold cho mọi nhánh và **chấm HC6**, báo kèm biên độ. Đó là trả nợ, không phải phép thử mới.

## 2. Số đơn vị, đếm trước khi đặt dự đoán

Trên 14 thuốc, M2 (đọc theo kỳ vọng, như `hd_du_doan.csv` đã lưu) sai **1.069 ô trên 21.843**:

| thuốc | n | tỉ lệ sai EA chặt | số ô sai |
|---|---:|---:|---:|
| streptomycin | 998 | 0,1824 | **182** |
| ciprofloxacin | 1.677 | 0,1604 | **269** |
| ampicillin | 1.677 | 0,0644 | **108** |
| sulfisoxazole | 1.564 | 0,0499 | 78 |
| cefoxitin | 1.676 | 0,0495 | 83 |
| amoxicillin/clavulanic acid | 1.615 | 0,0471 | 76 |
| ceftriaxone | 1.675 | 0,0448 | 75 |
| gentamicin | 1.677 | 0,0364 | 61 |
| nalidixic acid | 1.677 | 0,0221 | 37 |
| tetracycline | 1.677 | 0,0167 | 28 |
| trimethoprim/sulfamethoxazole | 1.615 | 0,0149 | 24 |
| chloramphenicol | 1.677 | 0,0119 | 20 |
| ceftiofur | 1.675 | 0,0107 | 18 |
| azithromycin | 963 | 0,0104 | 10 |

**Quy tắc rỗng, chốt ở đây.** Một thuốc chỉ được chấm trên đường từ chối nếu có **từ 30 ô sai**; dưới mức
đó, đường cong chỉ là nhiễu và chỉ được trình bày mô tả. Theo bảng trên, **9 trên 14 thuốc** đạt
(streptomycin tới nalidixic acid). Năm thuốc còn lại báo mô tả.

Bộ gen mỗi serovar, trung vị qua các thuốc: Heidelberg 342, Saintpaul 338, Enteritidis 245, Kentucky 245,
Anatum 178, Infantis 127, Montevideo 121, Newport 79. Một fold chỉ tính nếu tập giữ lại có từ **20** bộ gen.

## 3. Thiết kế

**Độ tin, đọc từ chính phân bố của M2** (ba cách, đều không thêm tham số nào):

| mã | cách đọc |
|---|---|
| C1 | xác suất lớn nhất trên lưới |
| C2 | âm entropy của phân bố |
| C3 | bề rộng tập bậc liền nhau nhỏ nhất phủ 0,8 khối lượng |

**Mốc để so, tức các cách từ chối không dùng mô hình:**

| mã | cách từ chối |
|---|---|
| R | ngẫu nhiên |
| G | theo số họ gene mà bộ gen mang (dự án đã thấy điểm tụt khi mang nhiều gene) |
| N | theo việc hồ sơ họ gene của bộ gen **chưa từng có** trong tập huấn luyện (dự án đã thấy báo nhầm dồn vào kiểu gen chưa từng thấy) |

**Phép đo:** tỉ lệ sai EA chặt trong số ô **giữ lại**, tại các mức giữ lại 100, 90, 80, 70, 60, 50 phần
trăm; cộng diện tích dưới đường rủi ro theo độ phủ. Chia vẫn là bỏ một serovar, và độ tin được tính
**chỉ từ tập huấn luyện của fold đó**.

## 4. Dự đoán

| mã | dự đoán | tin |
|---|---|---:|
| HF1 | Ở mức giữ lại 80 phần trăm, C1 cho tỉ lệ sai thấp hơn R ở **từ 7 trên 9** thuốc đủ đơn vị | 75 |
| HF2 | Ba cách đọc độ tin C1, C2, C3 chênh nhau **dưới 0,01** về tỉ lệ sai ở mức 80, tính trung bình | 60 |
| HF3 | Mốc N (hồ sơ chưa từng thấy) tốt hơn R ở **từ 5 trên 9** thuốc | 60 |
| HF4 | Ở mức 80, C1 cắt tỉ lệ sai **từ 30 phần trăm tương đối** so với mức giữ toàn bộ, trung bình 9 thuốc | 55 |
| HF5 | Mức cắt được tương quan dương với tỉ lệ sai ban đầu của thuốc, **r từ 0,5** | 65 |
| HF6 | Ô bị từ chối giàu hồ sơ chưa từng thấy hơn ô giữ lại, **tỉ số chênh từ 2** | 65 |
| HF7 | Không thuốc nào trong 9 thuốc đạt tỉ lệ sai **dưới 0,005** ở mức giữ lại 50 phần trăm | 50 |

## 5. Quy tắc đọc, chốt trước

- **HF1 là câu chính.** Nếu nó trượt thì kết luận là phân bố của M2 **không** biết chỗ nó sai, và đó là
  một kết quả âm phải viết thẳng, vì nó bác chính lý do dựng mô hình phân bố.
- Nếu HF1 đạt mà **HF4 trượt**, câu phải viết là độ tin xếp hạng đúng nhưng mức lợi quá nhỏ để đáng
  dùng, và phải nêu con số cắt được thay vì nói chung chung.
- Nếu **HF3 đạt** thì không được trình C1 như cách duy nhất: một quy tắc không cần mô hình cũng làm
  được, và phải so trực tiếp hai bên.
- Nếu **HF2 trượt**, phải nói rõ cách đọc nào thắng và vì sao, chứ không được chọn cách tốt nhất rồi
  báo như thể đã chốt trước.
- Mọi con số của đợt này đo trên dự đoán **đọc theo kỳ vọng** đã lưu ở `hd_du_doan.csv`. Đêm trước đã
  cho thấy cách đọc ra điểm đổi kết quả rất nhiều, nên nếu báo cách đọc khác thì phải nói rõ.
- Không được viết rằng đây là phép hiệu chuẩn (calibration): đợt này chỉ đo **xếp hạng**, không đo xác
  suất có khớp tần suất thật hay không.

## 6. Phải báo dù kết quả thế nào

Đường rủi ro theo độ phủ đầy đủ cho cả 9 thuốc và cả sáu cách từ chối; biên độ qua tám lần bỏ serovar;
chấm HC6 kèm bảng EA theo fold cho mọi nhánh; và danh sách năm thuốc bị quy tắc rỗng loại.
