# Đợt HAL: phép ghép quy tắc allele với đường ống, trên serovar mới, với nhãn kháng đúng CLSI

Chấm xong 21:10 ngày 14/12/2026. Chốt trước ở `PREREGISTRATION_HAL.md` (21:05, bổ sung giờ lúc 21:06, trước
mọi kết quả); quy tắc gán allele ở `QUY_TAC_ALLELE_HAL.md` (20:59, trước khi đo đồng thuận). Chạy một lần,
21:07 đến 21:10. `verify_hal.py` tính lại từ CSV mọi con số của đợt này dưới đây; số của cohort (đợt HAJ,
HAK), các vạch chốt trước và độ tin được liệt kê riêng trong `so_cau_truc.json`.

## Câu một dòng

**Phép ghép chuyển được một phần.** Trên mười nhóm serovar mới nó vẫn gần như miễn phí: so với đường ống một
mình, nó bắt thêm **29** ca kháng và mất **32** lời gọi chắc trên 14.683 quan sát (chỉ **3** trong số ấy là ca
nhạy thật), và không thua đường ống ở thuốc nào hay nhóm nào. Nhưng nó vẫn bỏ sót **41 trên 2.172** ca kháng
(0,0189), trên vạch 0,0150 em đặt. Lý do: mọi ca còn sót là ca kháng **không mang allele nào** của thuốc, và
ngoài cohort đường ống chỉ bắt được **8 trên 49** ca như vậy.

## Đã làm gì

- **Nhãn kháng**: đúng `hah_kha_thi.nhan_khang(..., "kiem_duyet")`, dùng cả khi khớp (trọng số lớp) lẫn khi
  chấm. Trên serovar mới, số ca kháng từ 1.065 lên **2.172**: sulfisoxazole thêm 1.088 (trước là 0), cefoxitin
  thêm 19. Đối chứng: 384 lên 502, sulfisoxazole 110.
- **Gán allele cho bộ gen BV-BRC**. Lời dặn là khớp ký hiệu NDARO của `sp_gene` với cột `allele` của danh
  mục. Nhưng **36.809 trên 39.397** bản ghi để trống trường `gene`, chỉ có 27 ký hiệu. Em lấy ký hiệu qua mã
  protein tham chiếu (`source_id`): đó chính là cột `Closest reference accession` trong ba tệp AMRFinderPlus
  cục bộ mà `part_av.py` đọc. Cách này cho ký hiệu của 30.617 bản ghi (113 trên 179 mã). Có hai biến thể, viết
  trước khi đo:
  - **A**, đúng chữ lời dặn: không gán được **7.952** bản ghi. Trong đó 81 bản ghi mang 3 ký hiệu (`gyrA`,
    `gyrB`, `parC`), còn 7.871 bản ghi không có ký hiệu nào.
  - **B**, A cộng hai mở rộng (gene QRDR không ghi đột biến, đọc văn bản sản phẩm theo một bảng cố định):
    còn **123** bản ghi không gán được, không ký hiệu nào trong số ấy; 4 bản ghi ("Subclass B3
    beta-lactamase", "BlaEC family") có thể chạm amox clav và cefoxitin.
  - Đo trên 1.677 bộ gen huấn luyện của cohort, so với allele AMRFinderPlus: B đạt kappa từ 0,80 ở **cả bảy**
    thuốc, A chỉ **5**, vì ở ciprofloxacin và nalidixic acid kappa của A là 0,4151 so với 0,8871 của B
    (BV-BRC ghi `gyrA` mà không ghi đột biến). Theo quy tắc viết trước, **chọn B**, không loại thuốc nào.
    Sulfisoxazole 0,9912.
- **Bốn nhánh**, bảy thuốc có điểm gãy CLSI, cùng đặc trưng P1a và cùng tám serovar huấn luyện như HAG:
  đường ống khớp lại với nhãn đúng; quy tắc một mình; phép ghép; chia đôi chuẩn. Lời gọi theo từng bộ gen ở
  `hal_theo_bo_gen.csv`.
- **Kiểm cài đặt**, trước khi chấm: nhánh chia đôi trùng HAG ở cả 20.684 dòng; đường ống trùng HAG ở cả 14.896
  dòng của năm thuốc có nhãn huấn luyện không đổi. Khớp lại đổi cận trên ở 44 dòng cefoxitin và 19 dòng
  sulfisoxazole (serovar mới và đối chứng gộp), nhưng lời gọi chắc của đường ống trên serovar mới vẫn là 10.022 như HAG.

## Kết quả chính, serovar mới gộp, nhãn đúng

| nhánh | bỏ sót | lời gọi chắc |
|---|---|---|
| đường ống một mình | 70/2.172 = 0,0322 | 10.022/14.683 = 0,6826 |
| quy tắc một mình (đã biết trước khi chạy) | 49/2.172 = 0,0226 | 12.416/14.683 = 0,8456 |
| **phép ghép** | **41/2.172 = 0,0189** | **9.990/14.683 = 0,6804** |
| chia đôi chuẩn | 81/2.172 = 0,0373 | 12.197/14.683 = 0,8307 |

Đối chứng (Kentucky, Heidelberg, Enteritidis ngoài cohort): đường ống 25/502 = 0,0498, quy tắc 27/502 =
0,0538, **phép ghép 24/502 = 0,0478**, chia đôi 30/502 = 0,0598. Ở đây phép ghép chỉ bắt thêm **1** ca.

## Dự đoán

| | tin | kết quả | đo được |
|---|---|---|---|
| HAL1 đường ống bỏ sót ≤ 0,05 | 80 | đạt | 0,0322 |
| HAL2 đường ống, sulfisoxazole ≤ 0,05 | 75 | đạt | 21/1.088 = 0,0193 |
| HAL3 đường ống bỏ sót hơn 49 ca | 70 | đạt | 70 |
| HAL4 phép ghép bỏ sót ≤ 0,0150 | 65 | **trượt** | 0,0189 |
| HAL5 mất chắc ≤ 0,02 | 80 | đạt | 32/14.683 = 0,0022 |
| HAL6 giá ≤ 10 lời gọi mỗi ca bắt thêm | 70 | đạt | 32/29 = 1,10 |
| HAL7 không thua ở cả bảy thuốc | 70 | đạt | 7/7, giá trên ca nhạy lớn nhất 0,0014 |
| HAL8 không thua ở cả mười nhóm | 65 | đạt | 10/10, lớn nhất 0,0015 (Senftenberg) |
| HAL9 phép ghép bỏ sót ít hơn chia đôi | 85 | đạt | 41 so với 81 |
| HAL10 đối chứng, phép ghép ≤ 0,03 | 60 | **trượt** | 24/502 = 0,0478 |
| HAL11 chia đôi bỏ sót ≤ 0,05 | 70 | đạt | 0,0373 |

Chín đạt, hai trượt, không có dòng nào không phải phép thử. Dự báo sai 3,10.

## Bốn điều mới

**1. Ngoài cohort, đường ống một mình kém an toàn hơn quy tắc một mình.** Đường ống sót 70 ca, quy tắc sót 49.
Trong cohort thì ngược lại. Điều bản thảo nói, rằng đường ống bỏ sót ít hơn quy tắc gene, chỉ đúng trong
cohort; theo quy tắc đọc đã chốt, phải ghi điều này ngay cạnh chỗ bản thảo nói vậy.

**2. Lợi ích của phép ghép tập trung ở gentamicin, và nó sửa một câu của chính em ở đợt HAG.** Trong 29 ca bắt
thêm, 18 là gentamicin (Senftenberg 15). Theo chẩn đoán sau khi chấm, 17 ca mang `grdA` và 1 ca mang `armA`.
Cả hai là allele gentamicin trong danh mục, nhưng **không nằm trong 30 họ đặc trưng** của đường ống, nên đường
ống không thể thấy chúng. Đợt HAG viết rằng 23 ca gentamicin bị sót "không mang aac lẫn ant". Câu ấy đúng chữ
nhưng dẫn sai: 18 trong 23 ca có cơ chế đã biết. Đó là lỗ của bộ đặc trưng, không phải kháng không rõ nguyên
nhân. Mười một ca bắt thêm còn lại: chloramphenicol 6 (`cmlA1` 4, `catA2` 2), sulfisoxazole 4 (`sul3`, đều ở
Senftenberg), nalidixic acid 1 (`qnrB`).

**3. Ca còn sót là ca kháng không mang allele nào, và ngoài cohort đường ống hiếm khi bắt được chúng.** Theo
cấu tạo, ca phép ghép sót phải nằm trong 49 ca kháng không mang allele. Đường ống chỉ bắt 8 trong số ấy (7 là amox
clav); ở đối chứng nó bắt 3 trên 27. Trong cohort, đợt HAJ đếm được đường ống bắt 16 trên 24 ca như vậy (nhãn
cũ, allele AMRFinderPlus). Em đặt vạch HAL4 theo con số cohort ấy, nên trượt. Trong 41 ca còn sót, 26 ca đọc
đúng ở điểm gãy R hoặc "> R/2" (chẩn đoán sau khi chấm). Cả 17 ca sulfisoxazole còn sót đều đọc "> 256": nhãn
đúng gọi chúng là kháng, nhưng bộ gen không mang `sul` nào. Đó có thể là cơ chế chưa có trong danh mục, hoặc
lỗi đọc ở ô cao nhất của bảng pha loãng; đợt này không phân biệt được.

**4. Ở đối chứng, phép ghép gần như không thêm gì.** Đối chứng gồm ba serovar của cohort nhưng là bộ gen ngoài
cohort. Phép ghép sót 24 ca so với 25 của đường ống. Cả 24 ca đều không mang allele; 10 trong số ấy là
sulfisoxazole "> 256". HAL10 trượt.

## Kết luận theo quy tắc đọc đã chốt

**Chuyển được một phần.** HAL5 và HAL6 đạt, HAL4 trượt. Phép ghép vẫn là cải tiến rẻ so với đường ống, ở mọi
thuốc và mọi nhóm, nhưng con số 8 trên 631 của cohort không mang sang. Bản thảo phải in con số serovar mới:
**41/2.172 = 0,0189** trên serovar mới và **24/502 = 0,0478** ở đối chứng, kèm câu rằng hơn một nửa lợi ích
ngoài cohort đến từ gentamicin (`grdA`).

## Phụ, không chốt trước

Độ phủ hai phía của đường ống khớp lại, trên 62 ô có ít nhất 20 quan sát đo chính xác của bảy thuốc: trung bình
0,9344, so với 0,8785 của chia đôi.

## Cái đợt này không nói

- Vẫn là cùng một cơ sở dữ liệu BV-BRC; đây không phải kiểm định độc lập.
- Allele của bộ gen mới đến từ BV-BRC (biến thể B), còn trong cohort chúng đến từ AMRFinderPlus. Kappa trên
  cohort cao, nhưng kappa đo ở serovar cohort, không ở serovar mới.
- So sánh với cohort chỉ là mô tả: HAK dùng nhãn cũ, sáu thuốc (không có sulfisoxazole) và allele AMRFinderPlus.
- Ciprofloxacin giữ điểm gãy nhạy lưu là 0,06 như mọi đợt trước.

## Chỗ em sai

- HAL4: em tưởng đường ống ngoài cohort bắt ca thiếu cơ chế tốt như trong cohort. Nó bắt 8 trên 49.
- HAL10: phép đếm đã cho thấy 27 ca không mang allele ở đối chứng, tức bỏ sót có thể lên tới 0,0538. Em vẫn
  đặt vạch 0,03 vì cho rằng đường ống sẽ bắt khoảng một nửa số ca ấy. Nó bắt 3.
- Câu về 23 ca gentamicin trong tóm tắt HAG (xem điều 2).
- Dòng đầu của chốt trước ghi giờ phép đếm là "21:0x"; đã bổ sung giờ đúng lúc 21:06, trước khi chạy.
- `QUY_TAC_ALLELE_HAL.md` ghi 28 ký hiệu khác nhau trong trường `gene`; đúng là 27, vì em đếm cả giá trị
  trống. `verify_hal.py` bắt được. Em không sửa tệp quy tắc vì đợt đã có kết quả; con số ấy không đổi gì.

## Sổ cái

`ledger_rows.csv`: 11 dòng, đợt HAL, đêm 91. Chín đạt, hai trượt, dự báo sai 3,10.
