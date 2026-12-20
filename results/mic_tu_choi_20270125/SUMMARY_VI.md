# Đợt HF: mô hình MIC có biết lúc nào nó không biết không? Phần lớn là không

Tiền đăng ký `PREREGISTRATION_HF.md` (02:47 ngày 14/12/2026, giờ thật đã chạy `date`). Chấm xong cùng
ngày. **Bảy dự đoán, bốn đạt ba trượt**, và dự đoán **chính thì trượt**.

## Câu một dòng

Phân bố mà mô hình thứ tự sinh ra **không** chỉ được chỗ nó sắp sai, trừ ở vài thuốc vốn đã ít lỗi; và
một quy tắc **không cần mô hình** (hồ sơ họ gene này chưa từng có trong tập huấn luyện) làm tốt hơn
chính hậu nghiệm của mô hình.

## 1. Chấm bảy dự đoán

| mã | dự đoán | tin | kết quả | số thật |
|---|---|---:|---|---|
| **HF1** | ở độ phủ 80, C1 hơn ngẫu nhiên ở từ 7 trên 9 thuốc | 75 | **TRƯỢT** | **4 trên 9** |
| HF2 | ba cách đọc độ tin chênh nhau dưới 0,01 | 60 | ĐẠT | 0,0068 |
| HF3 | mốc N hơn ngẫu nhiên ở từ 5 trên 9 | 60 | ĐẠT | **7 trên 9** |
| **HF4** | C1 cắt từ 30 phần trăm tương đối ở độ phủ 80 | 55 | **TRƯỢT** | 0,193 |
| **HF5** | mức cắt tương quan dương với tỉ lệ sai ban đầu, r từ 0,5 | 65 | **TRƯỢT** | **r = âm 0,530** |
| HF6 | ô bị từ chối giàu hồ sơ chưa từng thấy, tỉ số chênh từ 2 | 65 | ĐẠT | 2,46 |
| HF7 | không thuốc nào xuống dưới 0,005 ở độ phủ 50 | 50 | ĐẠT | 0 thuốc |

Tin đặt trước dự báo 2,70 lần trượt, trượt 3. Hiệu chuẩn sát, như đêm trước.

## 2. HF1 trượt, và chỗ trượt có cấu trúc

Số thuốc mà mỗi cách từ chối **tốt hơn ngẫu nhiên**, trên 9 thuốc đủ đơn vị:

| độ phủ | C1 xác suất lớn nhất | C2 entropy | C3 bề rộng 0,8 | G số họ gene | N hồ sơ chưa thấy |
|---|---:|---:|---:|---:|---:|
| 0,9 | 4 | 6 | 6 | 5 | **7** |
| 0,8 | 4 | 5 | 5 | **7** | **7** |
| 0,7 | 4 | 4 | 5 | **7** | 6 |
| 0,6 | 4 | 6 | 5 | **7** | 6 |
| 0,5 | 4 | 6 | 5 | **7** | 6 |

**C1 dừng ở đúng 4 trên 9 ở mọi độ phủ**, và ở 5 thuốc còn lại nó **tệ hơn ngẫu nhiên**: ampicillin,
cefoxitin, ciprofloxacin, streptomycin, sulfisoxazole. Tức hậu nghiệm của mô hình không chỉ vô dụng mà
còn **ngược dấu** ở một nửa số thuốc.

Cách từ chối tốt nhất ở từng thuốc, tính theo diện tích dưới đường rủi ro: **N thắng 3 thuốc, C1 thắng
2, G thắng 2, C3 thắng 1**, và ở ciprofloxacin thì **ngẫu nhiên thắng**, tức không gì dùng được.

## 3. HF5 trượt theo chiều ngược, và đó là phần đáng đọc nhất

Em đoán mức cắt được sẽ **tương quan dương** với tỉ lệ sai ban đầu: thuốc càng nhiều lỗi thì càng có gì
để cắt. Thực tế **r bằng âm 0,530**, tức ngược hẳn.

| thuốc | tỉ lệ sai ban đầu | mức cắt của C1 ở độ phủ 80 |
|---|---:|---:|
| ceftriaxone | 0,0448 | **+0,867** |
| amoxicillin/clavulanic acid | 0,0471 | **+0,737** |
| nalidixic acid | 0,0221 | +0,325 |
| gentamicin | 0,0364 | +0,283 |
| sulfisoxazole | 0,0499 | âm 0,035 |
| cefoxitin | 0,0495 | âm 0,060 |
| ampicillin | 0,0644 | âm 0,099 |
| streptomycin | 0,1824 | âm 0,099 |
| ciprofloxacin | 0,1604 | âm 0,179 |

Đọc ra: độ tin của mô hình **chỉ chỉ được lỗi ở nơi lỗi là vài ca lẻ nhận ra được**; ở nơi lỗi tràn lan
(streptomycin 18,2 phần trăm, ciprofloxacin 16,0) nó **không biết gì**. Đó đúng là chỗ người ta cần nó
nhất.

## 4. Hậu nghiệm: một phần chỗ trượt là do em chấm lệch cách đọc

Độ tin C1 là xác suất của **bậc lớn nhất**, nhưng tiền đăng ký chốt chấm sai số trên dự đoán **kỳ vọng**.
Hai thứ nói về hai đại lượng khác nhau. Chấm lại trên cách đọc bậc lớn nhất (**hậu nghiệm**, không tính
vào sổ), vẫn giữ nguyên 9 thuốc:

| cách | theo kỳ vọng, như đã chốt | theo bậc lớn nhất, hậu nghiệm |
|---|---:|---:|
| C1 | 4 trên 9 | **6 trên 9** |
| C3 | 5 trên 9 | **7 trên 9** |
| G | 7 trên 9 | 7 trên 9 |
| N | 7 trên 9 | 7 trên 9 |

Nên một phần chỗ trượt là lỗi thiết kế của em. **Nhưng kết luận không đổi:** ngay cả sau khi sửa, C1 vẫn
**dưới** mức 7 đã đăng ký, và vẫn **không hơn** hai quy tắc không cần mô hình. Ba thuốc nhiều lỗi nhất
vẫn không có cách nào thắng ngẫu nhiên.

Bài học thiết kế, đã ghi vào sổ phương pháp: **đại lượng dùng làm độ tin và đại lượng bị chấm phải nói
về cùng một thứ.**

## 5. Phần dương của đợt này

HF3 và HF6 đều đạt, và chúng nói cùng một chuyện: **thứ dự báo được lỗi không nằm trong mô hình mà nằm
trong dữ liệu**. Quy tắc "hồ sơ họ gene của bộ gen này chưa từng có trong tập huấn luyện" hơn ngẫu nhiên
ở 6 tới 7 trên 9 thuốc tuỳ độ phủ, và ô bị mô hình từ chối giàu hồ sơ chưa từng thấy gấp **2,46** lần.

Điều này khớp với kết luận đã có của dự án từ đêm 31: **84,5 phần trăm ô báo nhầm nằm trên kiểu gen mà
serovar và tập allele của nó chưa từng có trong kho.** Đợt này đo lại điều ấy ở một bài toán khác, bằng
một đường khác, và nó vẫn đứng.

## 6. Không được viết

- Không được viết rằng mô hình phân bố cho một phép từ chối dùng được: HF1 trượt, và trượt ở đúng các
  thuốc nhiều lỗi.
- Không được trích con số hậu nghiệm ở mục 4 như thể đã chốt trước.
- Không được gọi đây là phép hiệu chuẩn: đợt này chỉ đo **xếp hạng**, không đo xác suất có khớp tần
  suất thật không.
- Không được viết rằng quy tắc N là phát hiện mới của đợt này: đêm 31 đã có, đây là một phép lặp lại ở
  bài toán khác.

---

## 7. Trả món nợ của đêm trước: HC6, và biên độ qua tám fold

### 7.1. HC6 chấm được, và **trượt**

HC6 viết: "khi bỏ một serovar thì **mọi** nhánh có đặc trưng mất EA nhiều hơn sàn B0 mất". Câu ấy cần
một mốc **không** bỏ serovar để so, mà đợt HC chỉ chạy phép chia theo serovar nên không chấm được. Đợt
này chạy lại các nhánh ấy trên tám fold **ngẫu nhiên** cùng cỡ.

Đúng ở **8 trên 14** thuốc. Tiền đăng ký viết "mọi nhánh", nên cần 14 trên 14: **HC6 TRƯỢT.**

Chỗ phá là **M1**: ở ampicillin nó *tốt hơn* khi bỏ serovar (âm 0,100), và tương tự ở ciprofloxacin (âm
0,072), azithromycin, sulfisoxazole. Đó không phải chuyển giao tốt mà là dấu hiệu M1 không ổn định.
Nhánh mất nhiều nhất là **B1 bảng tra** (cộng 0,016 tới cộng 0,268), đúng như phải thế: tra theo hồ sơ
họ gene là nhánh phụ thuộc dòng nhất.

### 7.2. Biên độ qua tám lần bỏ serovar, con số mà cả hai tiền đăng ký bắt phải báo

Biên độ EA chặt (lớn nhất trừ nhỏ nhất qua 8 fold), trung bình 14 thuốc:

| nhánh | biên độ trung bình |
|---|---:|
| B3 mô hình đã triển khai | 0,103 |
| B2 ngây thơ | 0,156 |
| M2 thứ tự | 0,179 |
| M1 Gauss có kiểm duyệt | 0,323 |
| B0 hằng số hợp lý | 0,390 |
| B1 bảng tra | 0,393 |
| B0m hằng số hay gặp | 0,394 |

Lớn nhất là tetracycline, nhánh B0, biên độ **0,955**, tức gần trọn thang đo.

### 7.3. Và nó siết kết luận của đêm trước

Đo hiệu EA chặt giữa B2 và M1 **trong từng fold** thay vì gộp:

- Hiệu trung bình dương ở **14 trên 14** thuốc, tức chiều thì nhất quán.
- Nhưng nó **đổi dấu giữa các fold ở 8 trên 14** thuốc.
- Chỉ **5 thuốc** giữ cùng dấu ở **cả tám fold**: ceftriaxone, ciprofloxacin, streptomycin,
  tetracycline, trimethoprim/sulfamethoxazole.

Bốn trong năm thuốc ấy là các thuốc **kiểm duyệt nặng nhất** (0,80 tới 0,96). Nên câu đúng cho bản thảo
là: **hình phạt EA mà một phép khớp đúng phải chịu là bền ở đúng nơi kiểm duyệt nặng, còn ở thuốc kiểm
duyệt nhẹ thì nó nằm trong dao động của phép chia và không được khẳng định theo từng thuốc.**

Đây là ràng buộc theo đúng lệ của dự án: không được khẳng định một hiệu ứng nhỏ hơn biên độ phép chia.
Em đã thêm câu này vào bản thảo tiếng Anh.
