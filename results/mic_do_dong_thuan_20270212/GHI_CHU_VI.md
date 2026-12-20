# Phần thêm 13:37 ngày 14/12/2026: truy ra con số 0,0032 của ciprofloxacin

Trước nay ghi chú này chỉ nói ciprofloxacin thấp **vì** mẫu con đo chính xác không đại diện. Đúng,
nhưng chưa đủ. Hôm nay đo thêm, cùng giao thức bỏ một serovar, và ra được cơ chế chính xác:

- Mô hình đoán **0,0078 mg/L** (đáy bảng) cho **308 trên 317** bộ gene được chấm, và 0,0312 cho 9.
- Quan sát đo chính xác nằm ở **0,0312 mg/L** cho **283 trên 317**.
- Chênh đúng **hai bậc pha loãng**. Đồng thuận thiết yếu chỉ cho **một**. Nên gần như mọi bản ghi
  trượt, và trượt **vừa đúng một bước**.
- Nới dung sai lên hai bậc: **0,003 thành 0,8991**. Lên ba bậc: **0,9369**.
- Sai lệch tuyệt đối trung bình **2,22** bậc, trung vị **đúng 2**.

Tức đây **không** phải mô hình sụp. Đây là một **độ lệch hệ thống**, và lệch vì 80,1% bản ghi của
thuốc này chỉ nói "ở hoặc dưới đáy bảng" trong khi mẫu con đo chính xác nằm hai bước trên đáy. Mô
hình học từ quần thể thứ nhất rồi bị chấm trên quần thể thứ hai.

**Cách viết đúng vào bản thảo:** không viết "ciprofloxacin hỏng". Viết "ciprofloxacin lệch đúng một
bậc quá tay", kèm con số 0,8991. Đã sửa trong `KET_QUA_GON_EN.md`.

Và một phép kiểm khả thi cùng lúc đã giết một đợt dự tính: thêm đột biến điểm QRDR làm đặc trưng.
Cơ chế có thật và rất mạnh (bộ mang đột biến cao hơn **2,43** bậc ở cip, p 2,6e-29; **14 trên 16**
tràn phải ở nalidixic so với **2 trên 1.487** ở hoang dại, tỉ số chênh 5.198, p 4,4e-30) nhưng chỉ
**16 trên 1.503** bộ gene mang đột biến, tức **1,06%**, nên cột đặc trưng gần như hằng số và không
thể nâng kết quả gộp. **Lần thứ năm trong buổi phép đếm khả thi thay cho một đợt đầy đủ.**

---

# Mô hình nền có đủ tốt không, và ciprofloxacin có chuyện

Đo 11:42 ngày 14/12/2026. Đây là **phép kiểm sức khoẻ**, không phải một đợt có chốt trước, và không
chấm dự đoán nào. Lý do đo: cả bản thảo thứ hai nói về chuyện hiệu chuẩn một mô hình dự đoán MIC, nên
phải biết mô hình ấy có nằm trong tầm mà ngành báo cáo hay không, kẻo hoá ra cả bài chỉ đang hiệu
chuẩn một mô hình tồi.

## Độ đồng thuận thiết yếu, chia theo serovar giữ lại

Độ đồng thuận thiết yếu là tỉ lệ bộ gen có đỉnh dự đoán nằm trong vòng **một bậc pha loãng** quanh
giá trị thật. Ngành báo chừng 95% cho Salmonella.

| thuốc | số quan sát | đúng hệt | trong vòng một bậc |
|---|---|---|---|
| chloramphenicol | 1.599 | 0,666 | 0,9975 |
| ceftiofur | 1.527 | 0,722 | 0,9935 |
| azithromycin | 960 | 0,708 | 0,9917 |
| nalidixic acid | 1.658 | 0,648 | 0,9879 |
| sulfisoxazole | 1.089 | 0,492 | 0,9770 |
| cefoxitin | 1.582 | 0,472 | 0,9475 |
| gentamicin | 1.050 | 0,705 | 0,9410 |
| amox clav | 378 | 0,471 | 0,9101 |
| streptomycin | 540 | 0,633 | 0,9074 |
| **ciprofloxacin** | **317** | **0,000** | **0,0032** |

Gộp theo ca trên cả mười thuốc: **0,9428**. Bỏ ciprofloxacin ra thì trung bình theo thuốc là
**0,9615**.

**Kết luận: mô hình nền nằm đúng tầm ngành báo.** Bài không phải là chuyện hiệu chuẩn một mô hình tồi.

## Nhưng ciprofloxacin thì phải nói rõ

Không phải mô hình hỏng. Là dữ liệu.

| dấu | số quan sát |
|---|---|
| nhỏ hơn hoặc bằng | **1.343** |
| đúng bằng | 333 |
| nhỏ hơn | 1 |

Và trong 333 quan sát đo chính xác, **296** nằm ở đúng một mức, âm 5. Còn khối chặn trái thì nằm ở
âm 7 (577 quan sát) và âm 6 (766 quan sát).

Nên hàm hợp lý đặt đỉnh ở chỗ khối kiểm duyệt nằm, tức âm 7 hoặc âm 6, trong khi mẫu con đo chính xác
lại dồn ở âm 5. Đỉnh lệch một tới hai bậc khỏi mẫu con ấy, và độ đồng thuận thiết yếu tính **trên
mẫu con ấy** rơi về không. Mô hình đang làm đúng việc của nó; thước đo mới là cái không áp được.

**Đây lại đúng là phát hiện M5 của bài**, hiện ra ở một chỗ thứ hai: với ciprofloxacin, mẫu con đo
chính xác là **20%** dữ liệu và nó **không đại diện**, vì 89% của mẫu con ấy nằm ở một mức duy nhất.

## Phải làm gì với chuyện này trong bản thảo

1. Ghi độ đồng thuận thiết yếu vào phần Kết quả như một phép kiểm sức khoẻ, kèm con số gộp 0,9428 và
   con số bỏ ciprofloxacin 0,9615.
2. Ghi rõ **mọi con số của ciprofloxacin tính trên quan sát đo chính xác đều dựa trên một mẫu con
   không đại diện**, và điều đó giải thích vì sao ciprofloxacin cư xử lạ ở nhiều đợt: nhóm suy biến ở
   đợt HU (5 nhóm), tập rộng 3,86 mức ở nhánh gộp chéo dòng của đợt HT.
3. Không loại ciprofloxacin khỏi bảng nào. Giữ nó và chú thích, vì chính nó là ví dụ sống của M5.
