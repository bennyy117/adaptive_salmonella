# Chốt trước, đợt AE: nửa còn lại của chỗ hơn ở sulfisoxazole (08/12/2026)

## Chuyện gì đang treo

Điều treo số 6 trong `DEM_20261208_VI.md`. Sau khi sửa danh mục và đẩy lên mức allele,
sulfisoxazole là chỗ duy nhất trong mười thuốc mà mô hình học thật sự xếp hạng tốt hơn luật tra
gene: +0,0365 AP so với luật nhị phân, trên 6 ô giữ lại một serovar của cohort ngoài. Đợt V đóng
được 51 phần trăm bằng một thang đếm không mang tri thức (bậc hai là số họ gene **khác** mà bộ gen
mang theo), còn lại **+0,0177, khoảng +0,0033 tới +0,0357**, chưa giải thích được.

Luật FIS chỉ có một họ, `sul`, và họ ấy gộp ba allele: `sul1`, `sul2`, `sul3`. Giả thuyết đơn giản
nhất chưa thử: chỗ hơn ấy là **số bản sao sul**, tức một thứ tri thức mịn hơn họ nhưng vẫn lấy
được từ cùng bản chú giải, không cần nhãn nào. Nếu đúng thì khuyến nghị là luật phải **đếm** sul
chứ không chỉ hỏi có hay không, giống như bốn dòng danh mục của đợt J tới N.

## Định nghĩa, chốt trước khi chạy

- **Ô** = một cặp (thuốc, serovar giữ lại) trên cohort ngoài, đúng như đợt V: huấn luyện trên bảy
  serovar còn lại, đo trên serovar giữ lại, chỉ lấy ô có từ 10 ca kháng và từ 10 ca nhạy. Ở FIS
  có 6 ô.
- **Luật nhị phân** = bản danh mục sửa 08/12, AP tính bằng `K.ap_tiebreak` (200 lần phá hoà, hạt
  20261208), đúng hàm của đợt V.
- **Năm thang không dùng nhãn**, mọi thang đều lấy "có họ gene của thuốc" làm bậc nhất rồi cộng
  một lượng dưới 0,5 làm bậc hai, nên không thang nào đổi được thứ tự giữa nhóm có gene và nhóm
  không:
  1. `dem_ho_khac`: số họ gene **khác** bộ gen mang theo, chia cho lớn nhất rồi nhân 0,5. Thang
     của đợt V, chép lại để so.
  2. `dem_sul`: số allele sul riêng biệt mang theo, chia 3 rồi nhân 0,5.
  3. `dem_tat_ca`: tổng số họ gene mang theo, kể cả họ của thuốc.
  4. `sul_roi_khac`: 0,3 nhân số allele sul chia 3, cộng 0,2 nhân số họ khác chia lớn nhất.
  5. `dem_allele`: tổng số allele mang theo, bất kể họ.
- **Mô hình học** = hồi quy logistic L2 C bằng 1 trên 30 cột họ, `random_state=0`.
- **Khoảng** = bootstrap 2.000 lần trên các ô, đúng hàm `boot` của đợt V, hạt 20261208.
- **Cohort nội bộ** = 1.167 bộ gen Typhimurium, 5 lớp ngẫu nhiên, hạt 20261208.

## Dự đoán, viết trước khi chạy

**AE1.** Tỉ lệ kháng sulfisoxazole tăng theo số allele sul mang theo: bộ gen mang hai allele kháng
nhiều hơn bộ gen mang một allele từ 5 điểm phần trăm. Tin chừng 55 phần trăm.
*Đây là điều kiện cần của giả thuyết chính: nếu không có hiệu ứng liều thì đếm sul không cứu được gì.*

**AE2.** Thang `dem_sul` đóng được từ một nửa phần dư +0,0177, tức hiệu AP của mô hình trừ thang
ấy không quá +0,009 ở FIS. Tin chừng 40 phần trăm.

**AE3.** Trong nhóm bộ gen **không** mang sul, AUC của mô hình ở FIS dưới 0,70, tức nó không tìm
ra cơ chế thứ hai nào. Tin chừng 70 phần trăm. *Mục 5 của bản tổng kết đã đo AUC trong nhóm có
sul là 0,559; đây là nửa còn lại của phép chẩn đoán đó.*

**AE4.** Bỏ ô serovar có lợi nhất cho mô hình thì chỗ hơn ở FIS vẫn dương. Tin chừng 60 phần trăm.
*Ở gentamicin, 4 trên 6 ô dương là do một serovar (Infantis); phải kiểm chuyện ấy ở FIS.*

**AE5.** Trên cohort nội bộ Typhimurium với 5 lớp ngẫu nhiên, chỗ hơn của mô hình ở FIS so với
luật nhị phân dưới +0,02, tức nhỏ hơn hẳn +0,0365 của cohort ngoài. Tin chừng 50 phần trăm.
*Nếu đúng thì chuyện FIS là chuyện của cohort ngoài, không phải một tính chất chung.*

**AE6.** Thang tốt nhất trong năm thang đóng được từ 60 phần trăm chỗ hơn đầy đủ +0,0365.
Tin chừng 65 phần trăm.

## Cái gì làm tôi sai

- Nếu AE1 trượt thì giả thuyết chính chết ngay, và tôi phải ghi rằng đã thử đếm sul và không được,
  chứ không đi tìm một thang khác rồi kể như đó là ý ban đầu.
- Nếu AE3 trượt, tức AUC trong nhóm không mang sul cao, thì có một cơ chế thứ hai cho
  sulfisoxazole mà danh mục chưa có, và đó là việc đáng làm tiếp. Phải nêu tên các họ gene mang
  trọng số lớn nhất.
- Nếu AE2 và AE6 đều trượt thì phần dư không phải chuyện thang đo lẫn chuyện đếm; lúc ấy câu đúng
  vẫn là "chưa giải thích được", và tôi để nguyên điều treo số 6 thay vì viết một lời giải nghe
  hợp lý mà chưa đo.
