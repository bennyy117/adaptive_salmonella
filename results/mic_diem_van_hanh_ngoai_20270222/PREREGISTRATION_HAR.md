# Chốt trước đợt HAR: đường cong điểm vận hành của phép ghép, trên mười serovar mới

Viết 21:33 ngày 14/12/2026 (giờ máy, lệnh `date` chạy riêng ngay trước). Đêm 91. **Không sửa tệp này sau
khi chạy.** Chưa có con số nào của đường ống ở alpha khác 0,10 trên serovar mới.

## Vì sao

Đợt HAQ (cohort) cho thấy phép ghép cho phép nới alpha: ở 0,20 nó trội đường ống ở 0,10, ở 0,40 nó giữ
97 phần trăm lời gọi của quy tắc gene mà bỏ sót ít hơn 43 phần trăm. Đợt HAL cho thấy ngoài cohort thứ tự
giữa đường ống và quy tắc **đảo chiều** (bỏ sót 70 so với 49 trên 2.172), và đường ống chỉ bắt được 8 trên
49 ca kháng không mang allele. Vậy thông điệp của Hình 8 có thể chỉ đúng trong cohort.

## Đã biết trước khi chạy (không phải phép thử)

- Phép ghép bỏ sót không bao giờ nhiều hơn quy tắc (49) hay đường ống cùng alpha, vì ca nó bỏ sót là giao
  của hai bên. Nên mọi dự đoán dạng "phép ghép bỏ sót không quá 49" đều không phải phép thử.
- Ở alpha 0,10: đường ống 70 bỏ sót, gọi chắc 0,6826; phép ghép 41 và 0,6804; quy tắc 49 và 0,8456.

## Thiết kế

Khung HAG/HAL/HAP: đặc trưng sp_gene P1a, tám serovar cohort để khớp, mười serovar mới để thử, bảy thuốc có
ngưỡng, nhãn đúng. `DuongOng("lin")` của `hap_mlp.py`, **một** lần khớp mỗi thuốc, ngưỡng ở alpha 0,05;
0,10; 0,20; 0,30; 0,40. Cờ allele: cột `mang_allele` của `hal_theo_bo_gen.csv` (biến thể B của HAL).
**Cổng**: ở alpha 0,10 lời gọi chắc phải trùng `chac_R` của HAL ở mọi dòng. Trượt thì sửa, không chấm.

## Dự đoán (mười serovar mới, gộp)

| mã | tin | điều đoán |
|---|---|---|
| HAR1 | 75 | phép ghép ở alpha 0,20 gọi chắc **từ 0,6826** (tức trội đường ống ở 0,10, vì bỏ sót của nó đã không quá 49) |
| HAR2 | 50 | phép ghép ở alpha 0,20 bỏ sót **không quá 45** |
| HAR3 | 55 | phép ghép ở alpha 0,40 gọi chắc **từ 0,80** |
| HAR4 | 60 | phép ghép ở alpha 0,40 bỏ sót **ít hơn 49** (ít hơn hẳn quy tắc) |

## Quy tắc đọc

- Nếu HAR1 và HAR4 cùng đạt: bản thảo được nói thông điệp của Hình 8 giữ **chiều** trên serovar mới, kèm
  con số. Nếu HAR4 trượt: bản thảo phải nói rằng ngoài cohort, nới alpha làm phép ghép tiến về chính quy
  tắc gene, và lợi bỏ sót của nó so với quy tắc gần như biến mất.
- Hình 8 giữ là hình của cohort; con số serovar mới vào lời văn và chú thích.
