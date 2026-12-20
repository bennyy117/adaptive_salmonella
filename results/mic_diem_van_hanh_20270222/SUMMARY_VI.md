# Đợt HAQ: đường cong điểm vận hành của phép ghép quy tắc gene với đường ống

Chốt trước 21:20 ngày 14/12/2026 (`PREREGISTRATION_HAQ.md`), chạy 21:21 tới 21:24, chấm 21:24. Đêm 91.
**Ba đạt, một trượt.** Hình 8 mới của bản thảo.

## Câu một dòng

**Ghép với quy tắc gene cho phép nới alpha mà không trả bằng bỏ sót.** Ở alpha 0,20 phép ghép gọi chắc
**0,8595** và bỏ sót **16 trên 868**, trội đường ống khuyến nghị ở alpha 0,10 (0,7593 và 19). Ở alpha 0,40
nó gọi chắc **0,8947**, tức **97 phần trăm** số lời gọi của quy tắc gene (0,9183), mà bỏ sót **17** so với
**30** của quy tắc, ít hơn 43 phần trăm. Đường ống một mình ở alpha 0,40 bỏ sót **62**.

## Bảng (cohort, bỏ một serovar, bảy thuốc, nhãn đúng)

| alpha | đường ống: gọi chắc | đường ống: bỏ sót | ghép: gọi chắc | ghép: bỏ sót |
|---|---|---|---|---|
| 0,05 | 0,6308 | 15 | 0,6305 | 12 |
| 0,10 | 0,7593 | 19 | 0,7578 | 13 |
| 0,20 | 0,8610 | 22 | 0,8595 | 16 |
| 0,30 | 0,8882 | 52 | 0,8839 | 16 |
| 0,40 | 0,8998 | 62 | 0,8947 | 17 |
| quy tắc gene | 0,9183 | 30 | | |

**Cổng qua**: ở alpha 0,10, lời gọi chắc trùng đợt HAO ở cả 11.563 quan sát.

## Chấm

| mã | tin | điều đoán | đo được | kết cục |
|---|---|---|---|---|
| HAQ1 | 65 | ghép mất không quá 0,02 lời gọi so với đường ống cùng alpha | lớn nhất 0,0051 | đạt |
| HAQ2 | 55 | có alpha mà ghép bỏ sót dưới 30 và gọi chắc từ 0,85 | 0,20; 0,30; 0,40 | đạt |
| HAQ3 | 50 | ở alpha 0,05 ghép bỏ sót không quá 10 | 12 | **trượt** |
| HAQ4 | 55 | ghép ở 0,20 trội đường ống ở 0,10 | 16 và 0,8595 so với 19 và 0,7593 | đạt |

Sai thật 1, dự kiến sai 1,75.

## Đọc thế nào

- **Hai thứ đỡ nhau theo hai chiều.** Đường ống một mình gãy giữa 0,20 và 0,30 (22 lên 52 ca bỏ sót):
  nới ngưỡng thì nó gọi nhạy cả những ca **mang** allele kháng. Quy tắc gene chặn đúng những ca ấy. Ngược
  lại, quy tắc bỏ sót 30 ca kháng **không mang** allele nào; đường ống vẫn giữ lại 13 trong 30 ca ấy kể
  cả ở alpha 0,40, nên phép ghép bỏ sót 17 chứ không phải 30.
- **Theo thuốc**, ghép ở 0,20 trội đường ống ở 0,10 ở 6 trên 7 thuốc; sulfisoxazole bỏ sót 6 so với 5.
  Amoxicillin clavulanic được lợi nhất: gọi chắc 0,739 so với 0,599, cùng 2 ca bỏ sót. Ciprofloxacin
  0,808 so với 0,432.
- **Theo dòng**, chỉ 5 trên 8: Heidelberg bỏ sót 4 so với 2, Saintpaul 4 so với 3, Anatum mất 1,1 điểm
  lời gọi dù bỏ sót 0 so với 3. Ưu thế gộp là thật nhưng không đều theo dòng.
- **Cái giá phải nói rõ**: ở alpha 0,40, cận trên một phía chỉ bảo đảm độ phủ danh nghĩa 0,60. Bảo đảm
  conformal của phép ghép vẫn đúng như phát biểu, nhưng yếu đi theo alpha; thứ giữ bỏ sót thấp ở đó là
  danh mục allele, đo được trên dữ liệu chứ không được bảo đảm.

## Bản thảo được nói gì

Theo quy tắc đã chốt: "ở alpha 0,40, phép ghép vừa bỏ sót ít hơn quy tắc gene (17 so với 30) vừa giữ được
97 phần trăm lời gọi chắc của nó; ở alpha 0,20 nó trội đường ống khuyến nghị." Cấu hình khuyến nghị
**không đổi** theo kết quả này; điểm vận hành là lựa chọn của phòng xét nghiệm, và Hình 8 cho đủ đường cong.

## Sổ cái

Bốn phép thử thật, sai một.
