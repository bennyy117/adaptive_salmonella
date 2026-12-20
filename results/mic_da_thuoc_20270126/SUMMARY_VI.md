# Đợt HG: bắt mười bốn thuốc chia nhau một không gian cơ chế, và nó làm mọi thứ tệ đi

Tiền đăng ký `PREREGISTRATION_HG.md` (03:41 ngày 14/12/2026, giờ thật đã chạy `date`). Chấm xong 03:56
cùng ngày. **Sáu dự đoán: ba đạt, hai trượt, một không phải phép thử.**

## Câu một dòng

Học chung bằng hệ số hạng thấp **thua khớp riêng ở 12 trên 14 thuốc**, và nó thua **nặng nhất đúng ở
khối beta lactam**, tức ngược hẳn cơ chế em đề xuất.

## 1. Thay đổi kiến trúc là gì

Mô hình thứ tự có kiểm duyệt của đợt HD có ma trận hệ số 30 họ gene nhân 14 thuốc, khớp rời từng cột.
Đợt này buộc nó thành hạng thấp: hệ số bằng `U` nhân `V` với `U` cỡ 30 nhân `d`, `V` cỡ `d` nhân 14,
ngưỡng vẫn riêng từng thuốc. Đó là thay đổi duy nhất.

Cài đặt đã kiểm trên dữ liệu sinh từ một mô hình hạng thấp đã biết: ở đúng hạng thật, hệ số khôi phục
với tương quan **0,996** và log hợp lý bằng khớp riêng. Nên chỗ thua dưới đây không phải lỗi cài đặt.

## 2. Kết quả, theo từng thuốc

Hiệu là nhánh học chung trừ nhánh khớp riêng; âm nghĩa là học chung **tệ hơn**.

| thuốc | trong khối | hơn về log hợp lý | hơn về EA chặt | biên độ tám fold |
|---|---|---:|---:|---:|
| nalidixic acid | không | **+0,119** | +0,004 | 0,078 |
| azithromycin | không | **+0,080** | 0,000 | 0,037 |
| ciprofloxacin | không | âm 0,048 | +0,001 | 0,584 |
| trimethoprim/sulfamethoxazole | không | âm 0,067 | âm 0,013 | 0,030 |
| ceftriaxone | **có** | âm 0,076 | âm 0,033 | 0,418 |
| chloramphenicol | không | âm 0,125 | âm 0,035 | 0,057 |
| ceftiofur | **có** | âm 0,149 | âm 0,081 | 0,047 |
| streptomycin | không | âm 0,178 | âm 0,239 | 0,564 |
| cefoxitin | **có** | âm 0,188 | âm 0,082 | 0,106 |
| sulfisoxazole | không | âm 0,232 | âm 0,065 | 0,106 |
| gentamicin | không | âm 0,241 | âm 0,146 | 0,157 |
| tetracycline | không | âm 0,251 | âm 0,101 | 0,029 |
| ampicillin | **có** | âm 0,293 | âm 0,248 | 0,438 |
| amoxicillin/clavulanic acid | **có** | âm 0,319 | âm 0,184 | 0,151 |

## 3. Chấm sáu dự đoán

| mã | dự đoán | tin | kết quả | số thật |
|---|---|---:|---|---|
| **HG1** | B hơn A trên log hợp lý ở từ 8 trên 14 | 60 | **TRƯỢT** | **2 trên 14** |
| **HG2** | mức hơn lớn hơn ở khối beta lactam | 70 | **TRƯỢT** | khối âm 0,205 so với ngoài khối âm 0,105 |
| HG3 | B không hơn A trên EA quá 0,01 | 65 | ĐẠT | âm 0,087 |
| HG4 | hạng d hay chọn nhất từ 3 trở xuống | 55 | ĐẠT | d bằng 3, mọi fold từ 1 tới 3 |
| HG5 | ở bộ gen mang họ hiếm, B hơn A ở từ 8 trên 14 | 55 | **không phải phép thử** | 0 trên 112 fold đủ 20 bộ gen |
| HG6 | hiệu EA nhỏ hơn biên độ tám fold | 60 | ĐẠT | 11 trên 14 |

Năm phép thử thật, tin đặt trước dự báo 1,90 lần trượt, trượt 2. Hiệu chuẩn sát, như ba đợt trước.

## 4. HG2 trượt theo chiều ngược, và đó là chỗ đáng đọc

Em đoán học chung sẽ giúp **nhiều nhất** ở khối beta lactam, vì tương quan MIC trong khối rất chặt
(amoxicillin clavulanate với ampicillin 0,94; ceftiofur với ceftriaxone 0,88) trong khi tương quan
trung vị của 91 cặp chỉ 0,155.

Thực tế ngược hẳn: **khối beta lactam mất 0,205, ngoài khối chỉ mất 0,105.** Bốn trong năm thuốc mất
nhiều nhất là thuốc trong khối.

Cách đọc có lý nhất, và em ghi là **hậu nghiệm**: khối beta lactam là nơi có **nhiều cấu trúc riêng để
học nhất** (`blaCMY` đẩy ceftriaxone và cefoxitin, `blaTEM` đẩy ampicillin), nên ép chúng qua một nút
cổ chai ba chiều dùng chung với chín thuốc không liên quan thì **phá đúng cái đáng giá**. Các thuốc
ngoài khối mất ít hơn vì chúng vốn có ít thứ để mất.

Tức tương quan giữa các đích **không** bảo đảm rằng một biểu diễn dùng chung sẽ giúp; nó có thể chỉ nói
rằng các đích ấy cùng chịu tác động của một ít gene, mà hệ số thì vẫn cần riêng.

## 5. HG5 không phải phép thử, và đó là chỗ đau nhất

HG5 là câu **có nội dung nhất** của đợt, vì nó hỏi đúng chỗ dự án đã ghi là mô hình hỏng: họ cơ chế
hiếm. Quy tắc rỗng chốt trước đòi **từ 20** bộ gen mang họ hiếm trong tập giữ lại của một thuốc.

Thực tế: fold nhiều nhất chỉ có **15** bộ gen như vậy, và **0 trên 112** fold đạt ngưỡng. Nên HG5 không
chấm được, đúng như quy tắc đã chốt.

**Mô tả hậu nghiệm, không tính điểm:** gộp tất cả 447 bộ gen mang họ hiếm qua mọi fold và mọi thuốc, log
hợp lý của khớp riêng là âm 1,8837 còn của học chung là âm 1,9783, tức học chung **vẫn tệ hơn 0,095**.
Nên ngay cả ở chỗ nó được dựng ra để giúp, nó cũng không giúp — nhưng câu ấy là mô tả, không phải phép
thử, và không được trích như một kết quả.

## 6. HG4 đạt, và nó không mâu thuẫn với phần còn lại

Hạng được chọn bên trong tập huấn luyện là 1 tới 3 ở cả tám fold, phần lớn là 3. Nghĩa là **trong họ mô
hình học chung** thì hạng thấp thắng hạng cao. Nhưng cả họ ấy thua khớp riêng. Hai câu không mâu thuẫn:
cấu trúc dùng chung có tồn tại và đủ thấp chiều, nó chỉ không đáng để đánh đổi lấy hệ số riêng.

## 7. HG6 đạt, nên không được khẳng định theo từng thuốc

Hiệu EA giữa hai nhánh nhỏ hơn biên độ tám fold của chính nhánh khớp riêng ở **11 trên 14** thuốc. Theo
quy tắc đọc đã chốt, **không được khẳng định B khác A trên EA theo từng thuốc**. Kết luận chỉ được phát
biểu trên log hợp lý, nơi hiệu lớn và nhất quán về dấu ở 12 trên 14.

## 8. Không được viết

- Không được viết rằng học chung giúp: nó thua 12 trên 14 trên thước đo đúng của mô hình.
- Không được viết rằng nó giúp ở họ gene hiếm: HG5 **không phải phép thử**, và mô tả hậu nghiệm còn cho
  thấy ngược lại.
- Không được viết rằng phân tích hạng thấp là mới: đó là kỹ thuật chuẩn. Phần mới là áp nó vào mô hình
  thứ tự **có kiểm duyệt** cho MIC, và kết quả là âm.
- Không được khẳng định hiệu EA theo từng thuốc: HG6 đạt, hiệu nằm trong biên độ phép chia.
- Cách đọc ở mục 4 là **hậu nghiệm**, phải ghi rõ khi trích.
