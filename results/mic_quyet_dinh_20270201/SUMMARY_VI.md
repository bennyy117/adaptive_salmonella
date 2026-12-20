# Đợt HM: quy tắc rỗng nổ, và nó chỉ ra một giới hạn của cả vòng cung

Tiền đăng ký `PREREGISTRATION_HM.md` (05:47 ngày 14/12/2026, bổ sung cách xử lý vùng trung gian 05:48,
giờ thật đã chạy `date`). Chấm xong 05:53 cùng ngày.

**Sáu dự đoán, cả sáu đều KHÔNG PHẢI PHÉP THỬ.** Quy tắc rỗng chốt trước đòi từ **4** thuốc đạt; chỉ có
**3** thuốc đạt.

## 1. Vì sao rỗng, và vì sao đó là phát hiện

Quy tắc rỗng đòi mỗi thuốc có từ 10 ca kháng và 10 ca nhạy trong tập chấm. Kết quả:

| thuốc | quan sát đo chính xác | ca kháng | ca nhạy | đạt |
|---|---:|---:|---:|---|
| cefoxitin | 1.582 | 49 | 1.521 | có |
| gentamicin | 1.050 | 77 | 937 | có |
| amoxicillin/clavulanic acid | 378 | 32 | 254 | có |
| chloramphenicol | 1.599 | **2** | 1.576 | không |
| ciprofloxacin | 317 | **2** | 283 | không |
| nalidixic acid | 1.658 | **4** | 1.654 | không |
| sulfisoxazole | 1.089 | **0** | 1.089 | không |

Lý do không phải ngẫu nhiên. **Bộ gen kháng thì MIC hay bị kiểm duyệt trên**, tức phòng xét nghiệm chỉ
ghi "lớn hơn giá trị cao nhất của panel". Mà cả vòng cung HI tới HM chỉ chấm trên quan sát **đo chính
xác**. Nên phép chấm tự động loại mất phần lớn ca kháng.

**Đo trên mười thuốc có ngưỡng CLSI: 2.026 ca kháng, chỉ 416 ca đo chính xác, tức 79,5% biến mất.**
Ampicillin 463 ca kháng chỉ còn **2**. Sulfisoxazole 0 trên 0.

Đây là **giới hạn của cả vòng cung**, đã gắn vào đầu bốn bản tóm tắt HI, HJ, HK, HL. Nó **không** làm sai
các phép so giữa các nhánh, vì mọi nhánh chấm trên cùng tập; nhưng nó thu hẹp tầm kết luận rất nhiều.

## 2. Mô tả trên ba thuốc đạt, KHÔNG tính điểm

Ghi rõ: ba thuốc thì dưới ngưỡng đã chốt, nên các con số dưới đây là **mô tả**, không được trích như kết
quả hay như dự đoán đạt.

| thuốc | sai, nền điểm | sai, nhóm chắc | tỉ lệ được xếp chắc | sai nghiêm trọng, nền | sai nghiêm trọng, chắc |
|---|---:|---:|---:|---:|---:|
| amoxicillin/clavulanic acid | 0,0571 | 0,0197 | **0,201** | 0,627 | **0,040** |
| gentamicin | 0,0261 | 0,0192 | 0,893 | 0,071 | 0,017 |
| cefoxitin | 0,0082 | 0,0038 | 0,992 | 0,342 | 0,206 |

Hướng thì đều thuận: sai giảm ở 3 trên 3, sai nghiêm trọng giảm trung bình từ 0,347 xuống 0,088, và nhóm
**không chắc** giàu ca sát ngưỡng hơn hẳn, 0,924 so với 0,216 ở nhóm chắc. Nhưng amoxicillin clavulanate
chỉ dám quyết ở **20,1%** bộ gen, tức nó sai ít phần nhiều vì **né nhiều**, đúng chỗ câu canh chừng HM2
nhắm tới.

Và conformal chéo theo dòng **không** hơn conformal chuẩn ở tầng quyết định: 0 trên 3 thuốc, hai thuốc
bằng nhau đúng từng chữ số. Nên lợi thế của đợt HK nằm ở tầng độ phủ, chưa thấy ở tầng quyết định.

## 3. Không được viết

- **Không được chấm HM1 tới HM6 là đạt hay trượt.** Quy tắc rỗng đã nổ, và nổ là một kết quả.
- Không được trích ba con số ở mục 2 như bằng chứng rằng tập dự đoán giúp quyết định lâm sàng. Ba thuốc,
  và một trong ba chỉ quyết ở một phần năm số bộ gen.
- Không được bỏ qua giới hạn ở mục 1 khi trích bất kỳ kết quả nào của HI, HJ, HK, HL.
- Việc cần làm tiếp là chấm lại độ phủ **có tính cả quan sát bị kiểm duyệt**, để ca kháng quay lại phép
  thử. Đó là đợt sau.
