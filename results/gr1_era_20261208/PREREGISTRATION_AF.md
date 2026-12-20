# Chốt trước, đợt AF: hai khuyến nghị cộng lại có đổi kết luận trung tâm không (08/12/2026)

## Chuyện gì đang treo

Đêm nay sinh ra hai khuyến nghị, điều số 2 và số 3 trong `DEM_20261208_VI.md`: đổi hồi quy
logistic trên accessory từ L2 sang L1 ở C bằng 1, và thôi cắt ở 0,5 mà cắt ở phân vị ứng với tỉ
lệ kháng của nơi triển khai. Mỗi khuyến nghị đã đo riêng. **Chưa đo cộng lại.**

Đợt AB kết luận kết luận trung tâm của dự án vẫn đứng, nhưng nó so bằng **L2**. Nếu L1 cộng chỗ
cắt đúng vượt được luật tra gene thì kết luận trung tâm đổ, và đó là tin lớn nhất của cả hai đêm.
Phải đo trước khi viết bất cứ câu nào.

Và một ý chưa ai thử đêm nay: dự án luôn hỏi "mô hình **thay** luật" mà chưa hỏi "mô hình **cộng**
luật". Luật bỏ sót 29 ô ở thời kỳ cũ, phần lớn là 18 bộ gen kháng mà trong gene không thấy gì. Nếu
mô hình, với một ngân sách gọi thêm nhỏ, vớt được một phần số ô ấy, thì thứ dùng được là hợp của
hai bên, không phải bên nào thay bên nào.

## Định nghĩa, chốt trước khi chạy

- **Cohort nội bộ** 1.167 bộ gen Typhimurium, ma trận accessory 4.073 cột, bảy thuốc chính, chia
  theo thời kỳ hai chiều. Nhãn và danh mục đúng của đợt P.
- **L1** là `penalty="l1", C=1.0, solver="liblinear", random_state=0`. **L2** là
  `penalty="l2", C=1.0, max_iter=3000, random_state=0`.
- **Khớp ngân sách** = đặt ngưỡng sao cho mô hình gọi kháng đúng bằng số ô luật gọi kháng, hàm
  `match_rule` của đợt AB, không dùng nhãn nào.
- **Cắt ở phân vị** = gọi kháng đúng p phần trăm điểm cao nhất, với p là tỉ lệ kháng thật của thời
  kỳ kiểm. Dùng nhãn **chỉ để lấy một con số tỉ lệ**, đúng như đợt AA; trong thực tế con số ấy
  phải lấy từ giám sát dịch tễ.
- **Hợp luật và mô hình**, ngân sách gọi thêm k: giữ nguyên mọi ô luật gọi kháng, rồi thêm k ô có
  điểm mô hình cao nhất **trong số ô luật gọi nhạy**. Chốt trước k bằng số ô luật báo nhầm ở thời
  kỳ ấy (4 ô ở thời kỳ cũ, 7 ô ở thời kỳ mới), và thêm một mức k gấp năm lần để xem đường đổi.
- **Gộp** = cộng ô trên bảy thuốc rồi chia.

## Dự đoán, viết trước khi chạy

**AF1.** L1 khớp ngân sách của luật vẫn bỏ sót nhiều ô hơn luật, ở cả hai chiều thời kỳ.
Tin chừng 85 phần trăm. *Tức kết luận trung tâm của dự án đứng với cả mô hình tốt nhất đã biết.*

**AF2.** Cắt L1 ở phân vị ứng với tỉ lệ kháng thật của thời kỳ cũ cho tỉ lệ bỏ sót cách tỉ lệ bỏ
sót của chính nó trên chia ngẫu nhiên ở ngưỡng 0,5 (0,1041) không quá 0,02, tức mức phạt thời kỳ
cũng biến mất với L1. Tin chừng 65 phần trăm.

**AF3.** Hợp luật và mô hình, với ngân sách gọi thêm bằng số ô luật báo nhầm (4 ô ở thời kỳ cũ),
vớt được dưới một phần tư số ô luật bỏ sót ở thời kỳ cũ, tức dưới 8 trên 29 ô. Tin chừng 50
phần trăm. *Tôi đoán là vớt được rất ít, vì các ô ấy là ô không có cơ chế nào để thấy.*

**AF4.** Trong 42 ô kháng của 18 bộ gen "kháng mà trong gene không thấy gì" ở thời kỳ cũ, hợp
luật và mô hình ở ngân sách gấp năm vớt được dưới một nửa. Tin chừng 60 phần trăm.

**AF5.** Trên cohort ngoài, 30 cột họ gene, L1 và L2 khớp ngân sách lệch nhau dưới 5 ô bỏ sót,
tức khuyến nghị L1 là chuyện của ma trận nhiều cột, không phải của ma trận họ gene.
Tin chừng 75 phần trăm.

## Cái gì làm tôi sai

- Nếu AF1 trượt thì kết luận trung tâm của dự án phải sửa, và trước khi viết tôi sẽ tính lại bằng
  một đường khác trong `verify.py` và kiểm riêng từng thuốc, vì đó là khẳng định nặng nhất mà đêm
  nay có thể sinh ra.
- Nếu AF3 hoặc AF4 trượt theo hướng vớt được nhiều thì có một sản phẩm dùng được thật: luật cộng
  mô hình. Lúc ấy phải nêu rõ giá bằng số ô báo nhầm, và phải kiểm trên cohort ngoài trước khi
  khuyến nghị.
- Nếu AF2 trượt thì khuyến nghị số 3 chỉ đúng cho L2, và phải viết hẹp lại như thế.
