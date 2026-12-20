# Tiền đăng ký đợt HQ: ghép hai cách bù nhau

Viết **06:49 ngày 14/12/2026** (đã chạy `date`). Viết **trước khi chạy bất kỳ mô hình nào**. Dữ liệu là
**Salmonella**.

## Vì sao đợt này

Đợt HP đo được hai chuyện cùng lúc:

- Đường ống thứ tự cộng conformal **phí tín hiệu có sẵn** khi kháng thuốc hiếm. Chloramphenicol có `floR`
  tương quan 0,968, bộ phân loại thẳng bắt **100%** ca kháng, mà đường ống bỏ sót **56,3%**.
- Nhưng bộ phân loại thẳng lại **kém hơn** khi kháng thuốc phổ biến: gentamicin 0,750 so với 0,984 của
  đường ống.

Hai cách **bù nhau**. Đợt này ghép.

## Ba nhánh, chốt trước

Nền là cận trên một phía của đợt HO, conformal chéo theo dòng, mức danh nghĩa 0,90, chia theo serovar.

- **A, nền**: đúng đợt HO, không đổi gì.
- **B, thêm đặc trưng**: đưa điểm của bộ phân loại nhị phân vào mô hình thứ tự như **một cột đặc trưng
  nữa**. Điểm ấy phải tính **ngoài fold**: trong tập huấn luyện, dùng chính lối bỏ một serovar để sinh
  điểm, rồi khớp bộ phân loại trên toàn tập huấn luyện để chấm điểm cho tập giữ lại.
- **C, chốt chặn ở tầng quyết định**: giữ nguyên cận trên, nhưng nếu bộ phân loại báo điểm vượt ngưỡng
  đạt độ đặc hiệu 95% trên tập huấn luyện thì **không được** xếp bộ gen ấy là chắc nhạy, dù cận trên
  nói gì.

B đổi **mô hình**, C chỉ đổi **cách đọc**. Hai cái trả lời hai câu khác nhau, nên chạy cả hai.

## Sáu dự đoán

| mã | dự đoán | tin |
|---|---|---:|
| **HQ1** | Ở chloramphenicol, nhánh C đưa tỉ lệ ca kháng bỏ sót từ 0,563 xuống **không quá 0,20** | 65 |
| **HQ2** | Nhánh C giảm tỉ lệ bỏ sót ở **từ 4 trên 5** thuốc có từ 20 ca kháng | 60 |
| **HQ3** | Cái giá: tỉ lệ xếp chắc nhạy của C vẫn **từ 0,60** ở **từ 4 trên 5** thuốc | 55 |
| **HQ4** | Nhánh B nâng độ phủ cận trên trên bộ gen **kháng** ở **từ 3 trên 5** thuốc | 50 |
| **HQ5** | Ở nalidixic acid, nhánh C đưa tỉ lệ bỏ sót từ 1,000 xuống **không quá 0,50** | 55 |
| **HQ6** | Nhánh B **không** làm hỏng độ phủ chung: trong 0,03 quanh 0,90 ở **từ 5 trên 10** thuốc | 55 |

**HQ2 là câu chính.** **HQ3 là câu canh chừng**: chốt chặn nào cũng giảm bỏ sót được nếu nó chặn tất cả,
nên phải đo luôn cái giá.

## Quy tắc rỗng, chốt trước

- Vẫn mười thuốc của đợt HI cho HQ6; năm thuốc có từ 20 ca kháng cho HQ1 tới HQ5.
- Một ô chỉ vào phép tính nếu tập chấm có từ **20** quan sát, và với HQ2 tới HQ5 thì fold phải có từ
  **5** ca kháng.
- Nếu dưới **4** thuốc đạt cho một dự đoán thì dự đoán ấy **không phải phép thử**.

## Quy tắc đọc, chốt trước

- Nếu **HQ2 đạt mà HQ3 trượt** thì phải viết rằng chốt chặn chỉ **đổi lỗi bỏ sót lấy lỗi né**, và báo cả
  hai con số cạnh nhau. Không được khoe một nửa.
- Nếu **HQ1 trượt** trong khi đợt HP cho thấy bộ phân loại bắt 100% ca kháng chloramphenicol thì phải
  nghi ngờ cài đặt chốt chặn trước khi kết luận.
- Nếu **HQ4 trượt**, tức thêm đặc trưng không giúp, thì phải viết rằng vấn đề **không nằm ở đặc trưng
  đầu vào** của mô hình thứ tự mà ở hàm mục tiêu của nó, và không được đề xuất cách thêm cột này.
- Không được báo tỉ lệ bỏ sót mà không báo tỉ lệ xếp chắc nhạy kèm theo, ở bất kỳ chỗ nào.
- Mọi cách đọc nghĩ ra sau khi thấy số phải ghi rõ là **hậu nghiệm**.
