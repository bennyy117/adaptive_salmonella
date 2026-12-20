# Đợt HAR: đường cong điểm vận hành của phép ghép, trên mười serovar mới

Chốt trước 21:33 ngày 14/12/2026 (`PREREGISTRATION_HAR.md`), chạy và chấm 21:34 tới 21:36. Đêm 91.
**Ba đạt, một trượt.** Cổng qua: ở alpha 0,10 lời gọi chắc trùng `chac_R` của HAL ở cả 20.684 dòng.

## Câu một dòng

**Thông điệp của Hình 8 giữ chiều ngoài cohort, và đường ống một mình thì sụp.** Trên mười serovar mới, phép
ghép ở alpha 0,20 bỏ sót **42 trên 2.172** và gọi chắc **0,758**, trội đường ống ở 0,10 (70 và 0,683). Ở alpha
0,40 phép ghép bỏ sót **43**, ít hơn quy tắc gene (49), gọi chắc 0,797, tức 94 phần trăm lời gọi của quy tắc.
Đường ống một mình ở alpha 0,40 bỏ sót **629**, gần ba phần mười số ca kháng.

## Bảng, mười serovar mới, nhãn đúng

| alpha | đường ống: gọi chắc | đường ống: bỏ sót | ghép: gọi chắc | ghép: bỏ sót |
|---|---|---|---|---|
| 0,05 | 0,5675 | 66 | 0,5656 | 39 |
| 0,10 | 0,6826 | 70 | 0,6804 | 41 |
| 0,20 | 0,7611 | 73 | 0,7584 | 42 |
| 0,30 | 0,7949 | 158 | 0,7865 | 43 |
| 0,40 | 0,8376 | 629 | 0,7969 | 43 |
| quy tắc gene | 0,8456 | 49 | | |

Đối chứng (bộ gen ngoài cohort của ba serovar cohort, 502 ca kháng): phép ghép bỏ sót 22 tới 25 ở mọi alpha,
quy tắc 27; ở 0,40 phép ghép gọi chắc 0,900 so với 0,917 của quy tắc.

## Chấm

| mã | tin | điều đoán | đo được | kết cục |
|---|---|---|---|---|
| HAR1 | 75 | ghép ở 0,20 gọi chắc từ 0,6826 | 0,7584 | đạt |
| HAR2 | 50 | ghép ở 0,20 bỏ sót không quá 45 | 42 | đạt |
| HAR3 | 55 | ghép ở 0,40 gọi chắc từ 0,80 | 0,7969 | **trượt**, sát nút |
| HAR4 | 60 | ghép ở 0,40 bỏ sót ít hơn 49 | 43 | đạt |

Sai thật 1, dự kiến sai 1,60.

## Đọc thế nào

- **Ngoài cohort, nới alpha mà không có quy tắc là nguy hiểm.** Đường ống một mình gãy mạnh hơn hẳn trong
  cohort: 73 lên 158 lên 629 ca bỏ sót. Phép ghép đi ngang ở 39 tới 43. Quy tắc gene là thứ giữ phép ghép
  khi ngưỡng lỏng.
- **Lợi của phép ghép so với quy tắc nhỏ hơn trong cohort.** Ở alpha 0,40: cohort 17 so với 30 (ít hơn 43%),
  serovar mới 43 so với 49 (ít hơn 12%). Vì ngoài cohort đường ống hiếm khi bắt được ca kháng không mang
  allele (đợt HAL: 8 trên 49 ở alpha 0,10).
- **Theo quy tắc đọc** (HAR1 và HAR4 đạt): bản thảo được nói thông điệp của Hình 8 giữ chiều trên serovar
  mới, kèm con số, và phải nói lợi so với quy tắc co lại.

## Sổ cái

Bốn phép thử thật, sai một. Sổ cái sau đợt này: **955 phép thử thật, 308 sai**.
