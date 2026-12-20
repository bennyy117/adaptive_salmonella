# Đính chính, viết 11:21 ngày 14/12/2026, sau đợt HS

Bản dưới viết: "**chỉ khi** tách phép quyết định ra khỏi phép ước lượng MIC, như nhánh C làm, tín
hiệu mới dùng được". Chữ **chỉ khi** ấy **sai**.

Đợt HS (`results/mic_doi_muc_tieu_20270207/`) nhân hàm hợp lý có kiểm duyệt với **trọng số cân bằng
lớp** và đưa tỉ lệ bỏ sót từ 0,323 xuống **0,039**, tức hơn hẳn chốt chặn ở tầng quyết định (0,085),
**và rẻ hơn**: dám quyết 0,878 so với 0,858. Tín hiệu dùng được ngay **trong** phép ước lượng, chỉ là
phải đổi hàm mục tiêu chứ không phải đổi đặc trưng.

Phần còn lại của suy luận ở bản dưới thì **đúng và được củng cố**: vấn đề nằm ở hàm mục tiêu chứ
không ở đặc trưng đầu vào. Đợt HS đo thẳng điều đó và còn chỉ ra cơ chế: trọng số nới rộng hệ số
**dốc** (floR của chloramphenicol từ 4,897 lên 6,206) mà gần như không dịch hệ số **chặn** (+0,0016),
nên lớp conformal không nuốt được nó.

Và chốt chặn vẫn có giá trị: cộng cả hai (nhánh E của HS) cho 0,0297, thấp hơn mỗi cách một mình.

---

# Đợt HQ: chốt chặn ở tầng quyết định chữa được chỗ hỏng, còn thêm đặc trưng thì không

Tiền đăng ký `PREREGISTRATION_HQ.md` (06:49 ngày 14/12/2026, giờ thật đã chạy `date`). Chấm xong 07:00
cùng ngày. **Sáu dự đoán: ba đạt, ba trượt.**

## Câu một dòng

Một chốt chặn ở tầng quyết định đưa tỉ lệ ca kháng bị bỏ sót từ **32,3% xuống 8,5%** trung bình, với
chloramphenicol từ 56,3% xuống **đúng 0,0%** và nalidixic acid từ 100% xuống 38,9%, mà giá chỉ là **2,9
điểm phần trăm** số ca dám quyết.

## 1. Hai cách ghép, hai kết cục khác hẳn

Đợt HP đo được rằng đường ống phí tín hiệu có sẵn. Có hai chỗ để sửa, và đợt này thử cả hai:

- **B, sửa mô hình**: đưa điểm bộ phân loại nhị phân vào mô hình thứ tự như một cột đặc trưng nữa, tính
  ngoài fold.
- **C, sửa cách đọc**: giữ nguyên mô hình và cận trên, nhưng nếu bộ phân loại báo điểm vượt ngưỡng đạt
  độ đặc hiệu 95% trên tập huấn luyện thì **không được** xếp bộ gen ấy là chắc nhạy.

**C thắng rõ, B gần như không làm gì.**

## 2. Kết quả

| thuốc | số ca kháng | bỏ sót, nền A | bỏ sót, **C** | bỏ sót, B | chắc nhạy A | chắc nhạy **C** |
|---|---:|---:|---:|---:|---:|---:|
| nalidixic acid | 23 | **1,000** | **0,389** | 0,944 | 1,000 | 0,974 |
| chloramphenicol | 66 | **0,563** | **0,000** | 0,047 | 0,982 | 0,911 |
| cefoxitin | 132 | 0,023 | 0,008 | 0,023 | 0,913 | 0,887 |
| amoxicillin/clavulanic acid | 152 | 0,014 | 0,014 | 0,014 | 0,729 | 0,727 |
| gentamicin | 256 | 0,016 | 0,016 | 0,016 | 0,810 | 0,788 |
| **trung bình** | | **0,323** | **0,085** | 0,209 | 0,887 | 0,858 |

## 3. Chấm sáu dự đoán

| mã | dự đoán | tin | kết quả | số thật |
|---|---|---:|---|---|
| **HQ1** | chloramphenicol, bỏ sót xuống không quá 0,20 | 65 | **ĐẠT** | **0,000** (nền 0,563) |
| HQ2 | C giảm bỏ sót ở từ 4 trên 5 thuốc | 60 | **TRƯỢT** | 3 trên 5 |
| **HQ3** | chắc nhạy của C vẫn từ 0,60, từ 4 trên 5 | 55 | **ĐẠT** | **5 trên 5** |
| HQ4 | B nâng độ phủ trên ca kháng, từ 3 trên 5 | 50 | **TRƯỢT** | 2 trên 5 |
| **HQ5** | nalidixic, bỏ sót xuống không quá 0,50 | 55 | **ĐẠT** | **0,389** (nền 1,000) |
| HQ6 | B không làm hỏng độ phủ chung, từ 5 trên 10 | 55 | **TRƯỢT** | 2 trên 5 |

Sáu phép thử thật, tin đặt trước dự báo 2,60 lần trượt, trượt 3. Hiệu chuẩn sát.

## 4. HQ2 trượt vì hết chỗ để cải thiện, không phải vì phương pháp hỏng

C cải thiện ở ba thuốc, và hai thuốc còn lại **đứng yên đúng từng chữ số**: amoxicillin clavulanate
0,0139 trước và sau, gentamicin 0,0157 trước và sau. Hai thuốc ấy nền đã bỏ sót dưới 2%, tức bộ phân
loại không tìm thêm được ca nào mà cận trên chưa bắt.

Nên con số đáng đọc không phải "3 trên 5" mà là mức giảm trung bình: **0,323 xuống 0,085**, tức giảm gần
**bốn lần**. Em vẫn chấm HQ2 là trượt vì ngưỡng đã chốt trước là 4 trên 5.

## 5. HQ3 đạt, nên cái giá là thật và nhỏ

Quy tắc đọc chốt trước đòi báo cả hai con số cạnh nhau, vì chốt chặn nào cũng giảm bỏ sót được nếu nó
chặn tất cả. Cái giá đo được: tỉ lệ dám quyết từ **0,887 xuống 0,858**, tức mất **2,9 điểm phần trăm**.
Chỗ mất nhiều nhất là chloramphenicol, 0,982 xuống 0,911, và đổi lại nó đi từ bỏ sót 56,3% xuống không.

## 6. HQ4 và HQ6 trượt, và chúng nói một điều rõ

Thêm điểm bộ phân loại vào mô hình thứ tự như một cột đặc trưng **không giúp**: nâng độ phủ ca kháng chỉ
ở 2 trên 5 thuốc, và còn **làm hỏng** độ phủ chung, chỉ 2 trên 5 thuốc còn đúng danh nghĩa.

Theo quy tắc đọc đã chốt: **vấn đề không nằm ở đặc trưng đầu vào của mô hình thứ tự mà ở hàm mục tiêu của
nó.** Mô hình tối ưu hợp lý trên toàn lưới pha loãng, nơi đại đa số là nhạy, nên dù có thêm một cột mang
đúng tín hiệu thì nó vẫn co hệ số ấy lại. Chỉ khi tách phép quyết định ra khỏi phép ước lượng MIC, như
nhánh C làm, tín hiệu mới dùng được.

## 7. Không được viết

- Không được báo mức giảm bỏ sót mà không báo tỉ lệ dám quyết kèm theo.
- Không được nói C chữa hết: nalidixic acid vẫn bỏ sót **38,9%** ca kháng.
- Không được đề xuất cách thêm cột đặc trưng (nhánh B): HQ4 và HQ6 đều trượt.
- HQ2 vẫn là **trượt**, dù lý do là hết chỗ cải thiện. Ngưỡng đã chốt trước.
- Mục 6 là cách đọc **hậu nghiệm**, dù dựa trên hai phép thử trượt.
