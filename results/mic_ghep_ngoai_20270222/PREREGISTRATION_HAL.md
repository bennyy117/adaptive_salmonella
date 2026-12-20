# Chốt trước đợt HAL: nhãn kháng đúng CLSI và phép ghép quy tắc với đường ống trên serovar mới

Viết 21:05 ngày 14/12/2026 (giờ lấy từ `date`), sau phép đếm khả thi (`hal_dem.txt`, 21:0x) và sau khi chọn
biến thể gán allele theo quy tắc viết trước (`QUY_TAC_ALLELE_HAL.md` 20:59, `hal_allele.txt`). **Chưa khớp mô
hình nào của đợt này, chưa nhìn lời gọi nào của đường ống dưới nhãn mới, chưa giao tập bỏ sót nào với tập
mang allele.** Không sửa tệp này sau khi `hal_theo_bo_gen.csv` tồn tại; lỗ hổng tìm ra trước đó thì ghi bổ
sung ở cuối, kèm giờ và lý do.

## Câu hỏi

Đợt HAG cho thấy đường ống khuyến nghị giữ độ phủ trên mười nhóm serovar ngoài tám serovar của cohort, với
nhãn kháng cũ `t >= log2(R)`. Từ đó có hai thay đổi: nhãn kháng đúng CLSI (đợt HAH) và cấu hình khuyến nghị
mới là **phép ghép** (đợt HAK): gọi chắc nhạy khi và chỉ khi (a) bộ gen không mang allele nào mà danh mục máy
mức allele gán cho thuốc, **và** (b) cận trên một phía của đường ống ở hoặc dưới ngưỡng nhạy CLSI. Trong
cohort, phép ghép bỏ sót 8 trên 631 ca kháng (nhãn cũ) so với 14 của đường ống, mất 17 lời gọi chắc trên
9.999. Đợt này hỏi: **phép ghép có chuyển sang serovar mới không**, dưới nhãn đúng.

## Thiết kế, cố định

- **Dữ liệu test**: đúng như HAG, `hag_mic_sach.csv`, bỏ bộ gen trong cohort gốc và bộ gen trùng biosample;
  mười nhóm mới (Typhimurium, Hadar, Reading, Schwarzengrund, Derby, I 4,[5],12:i:-, Agona, Senftenberg,
  IIIa 18:z4,z23:-, Muenchen) và ba nhóm đối chứng (Kentucky, Heidelberg, Enteritidis).
- **Thuốc**: bảy thuốc nghiên cứu có điểm gãy CLSI, giao `chay_hc.CLSI` với tập nghiên cứu: amoxicillin/
  clavulanic acid, chloramphenicol, sulfisoxazole, cefoxitin, ciprofloxacin, nalidixic acid, gentamicin.
  Điểm gãy lấy nguyên `chay_hc.CLSI` (ciprofloxacin S lưu 0,06, như mọi đợt trước).
- **Nhãn kháng**: `hah_kha_thi.nhan_khang(t, kind, rmin, "kiem_duyet")`, dùng cho cả huấn luyện (trọng số
  lớp) lẫn chấm.
- **Mang allele**: biến thể B của `QUY_TAC_ALLELE_HAL.md`, chọn theo quy tắc viết trước: B đạt kappa từ 0,80
  ở **cả bảy** thuốc (AUG, FOX, GEN 1,0000; CHL 1,0000; FIS 0,9912; CIP, NAL 0,8871), A chỉ năm (CIP, NAL
  0,4151 vì BV-BRC ghi `gyrA` mà không ghi đột biến). Không loại thuốc nào. Biến thể A để lại **7.952** bản ghi
  không gán được (3 ký hiệu, `gyrA`, `gyrB`, `parC`, 81 bản ghi; 7.871 bản ghi không ký hiệu); B để lại **123**
  bản ghi, không ký hiệu nào, trong đó 4 bản ghi ("Subclass B3 beta-lactamase" 3, "BlaEC family" 1) có thể
  chạm AUG, FOX.
- **Bốn nhánh**, cùng đặc trưng P1a của HAG, cùng tám serovar huấn luyện:
  1. **Đường ống (R)**: `BoDuDoanMIC(alpha=0.10, can_bang=True, cheo_dong=True, trong_so=True)`, khớp lại với
     nhãn đúng; lời gọi chắc nhạy khi `muc[U] <= log2(S)`.
  2. **Quy tắc một mình**: gọi chắc nhạy khi không mang allele của thuốc.
  3. **Phép ghép**: (a) và (b) như trên.
  4. **Chia đôi chuẩn (S)**: như HAG (MD5 của "thuoc|HAG", không trọng số); không dùng nhãn khi khớp, nên lời
     gọi phải trùng HAG từng bộ gen.
- **Đại lượng**: bỏ sót = số ca kháng bị gọi chắc nhạy chia số ca kháng; dám quyết = số lời gọi chắc nhạy chia
  số quan sát; tính trên mọi quan sát (cả kiểm duyệt). **Mất chắc** = dám quyết của đường ống trừ của phép
  ghép (trên mọi quan sát, như HAK). **Giá** = số lời gọi chắc mất chia số ca kháng bắt thêm (như HAK2).
  **Giá trên ca nhạy** = số quan sát nhạy thật mất lời gọi chắc, chia số quan sát của tầng.

## Đã biết từ phép đếm, nên KHÔNG phải phép thử

| | serovar mới | đối chứng |
|---|---|---|
| quan sát, bảy thuốc | 14.683 | 6.001 |
| ca kháng, nhãn đúng (nhãn cũ) | **2.172** (1.065) | **502** (384) |
| trong đó sulfisoxazole | 1.088 (0) | 110 (0) |
| ca kháng không mang allele | 49 | 27 |
| **quy tắc một mình: bỏ sót** | **49/2.172 = 0,0226** | **27/502 = 0,0538** |
| **quy tắc một mình: dám quyết** | **12.416/14.683 = 0,8456** | **5.502/6.001 = 0,9168** |

Hệ quả tất yếu: bỏ sót của phép ghép ≤ 49 (mới) và ≤ 27 (đối chứng); dám quyết của phép ghép ≤ của cả hai thành
phần; bỏ sót của phép ghép ≤ của đường ống.

**Đã biết một phần từ HAG.** Nhãn huấn luyện chỉ đổi ở sulfisoxazole (0 thành 227 ca kháng) và cefoxitin (132
thành 142); nhãn test chỉ đổi ở sulfisoxazole (+1.088) và cefoxitin (+19). Với năm thuốc còn lại, đường ống
khớp lại phải cho **đúng** lời gọi của HAG (kiểm ở dưới), nên bỏ sót của nó đã biết: amox clav 7, chloramphenicol
8, ciprofloxacin 0, gentamicin 23, nalidixic acid 1, cộng **39**. Cùng phép đếm cho cận dưới số ca phép ghép bắt
thêm: gentamicin ít nhất 23 − 6 = 17, chloramphenicol ít nhất 8 − 2 = 6, nalidixic acid 1, cộng **ít nhất 24**.
Phép đếm cũng cho thấy 19 ca gentamicin kháng của Senftenberg và 2 của Muenchen mang `grdA`, allele mà danh
mục gán cho gentamicin nhưng không nằm trong 30 họ đặc trưng của đường ống; mọi bộ gen mang `grdA` trong các
quan sát gentamicin của serovar mới đều kháng.

## Kiểm cài đặt, trước khi chấm

- K1: lời gọi nhánh S trùng `hag_theo_bo_gen.csv` (`muc_tren_S`) từng bộ gen, cả bảy thuốc.
- K2: lời gọi nhánh R trùng `muc_tren_R` của HAG ở năm thuốc nhãn huấn luyện không đổi.
- K3: nhánh R báo `da_can_bang = True` ở sulfisoxazole.
Hỏng kiểm nào thì ghi, tìm nguyên nhân, và vẫn chấm bằng lần chạy HAL.

## Dự đoán (tin là xác suất đạt, phần trăm)

Tầng chính là **serovar mới gộp**, bảy thuốc, nhãn đúng.

- **HAL1** (tin 80) Đường ống bỏ sót **≤ 0,05**.
- **HAL2** (tin 75) Đường ống bỏ sót ở **sulfisoxazole** ≤ 0,05 (1.088 ca kháng mới).
- **HAL3** (tin 70) Đường ống một mình bỏ sót **nhiều hơn 49 ca**, tức nhiều hơn quy tắc một mình.
- **HAL4** (tin 65) Phép ghép bỏ sót **≤ 0,0150** (≤ 32 ca).
- **HAL5** (tin 80) Mất chắc của phép ghép so với đường ống **≤ 0,02**.
- **HAL6** (tin 70) Giá **≤ 10** lời gọi chắc mỗi ca kháng bắt thêm.
- **HAL7** (tin 70) Theo **thuốc**: ở **cả bảy** thuốc, phép ghép bỏ sót không hơn đường ống (tất yếu) và giá
  trên ca nhạy ≤ 0,02.
- **HAL8** (tin 65) Theo **serovar**: ở **cả mười** nhóm mới, cùng điều kiện như HAL7.
- **HAL9** (tin 85) Phép ghép bỏ sót **ít hơn** chia đôi chuẩn S.
- **HAL10** (tin 60) Đối chứng: phép ghép bỏ sót **≤ 0,03** (≤ 15 trên 502).
- **HAL11** (tin 70) Chia đôi chuẩn S bỏ sót ≤ 0,05 dưới nhãn đúng.

Tổng số lần sai dự báo: 3,10 trên 11.

## Quy tắc trống

- HAL6: nếu phép ghép không bắt thêm ca nào thì giá không xác định; khi ấy HAL6 trượt nếu mất chắc > 0, và
  không phải phép thử nếu mất chắc bằng 0.
- HAL7, HAL8: thuốc hay nhóm không có ca kháng nào vẫn tính phần giá; mọi thuốc và nhóm đều có quan sát.
- Hỏng K1 hay K2 không làm phép thử nào thành trống.

## Quy tắc đọc, viết trước

- **Phép ghép chuyển được** nếu HAL4, HAL5, HAL6 và HAL7 cùng đạt: bỏ sót thấp, gần như không mất gì, ở mọi
  thuốc, như trong cohort.
- **Chuyển được một phần** nếu HAL5 và HAL6 đạt nhưng HAL4 hoặc HAL7 trượt: phép ghép vẫn là cải tiến rẻ so
  với đường ống, nhưng con số của cohort không mang sang; bản thảo phải in con số serovar mới.
- **Không chuyển được** nếu HAL5 hoặc HAL6 trượt: ngoài cohort, phép ghép mất nhiều lời gọi chắc hơn hẳn, và
  bản thảo không được gọi nó là "gần như miễn phí".
- Nếu hơn một nửa số ca bắt thêm đến từ **một** thuốc, phải nói lợi ích tập trung ở thuốc ấy.
- Nếu HAL3 đạt: ngoài cohort, đường ống một mình kém an toàn hơn quy tắc một mình; phải ghi điều này cạnh
  câu của bản thảo nói đường ống bỏ sót ít hơn quy tắc (câu ấy đúng trong cohort).
- Số của quy tắc một mình và cận dưới 24 ca bắt thêm là **đã biết**, chỉ được báo như dữ kiện.
- So với cohort chỉ để mô tả: 8 trên 631 của HAK dùng nhãn cũ và bộ allele của AMRFinderPlus.

## Bổ sung 21:06, trước mọi kết quả

Dòng đầu ghi giờ phép đếm là "21:0x". Giờ đúng theo giờ tệp: `hal_dem.txt` ghi lúc 21:02:00,
`hal_allele.txt` lúc 21:00:53, `QUY_TAC_ALLELE_HAL.md` lúc 20:59:19. Không đổi gì khác.
