# Đợt HAO: quy tắc gene, đường ống và phép ghép trên bảy thuốc với nhãn kháng đúng

Chấm xong 20:57 ngày 14/12/2026. Chốt trước ở `PREREGISTRATION_HAO.md` (20:54). **Đúng cả năm.**

## Vì sao

Đợt HAH tìm ra một lỗi nhãn của toàn dự án: số đo chặn phải `> v` có MIC thật ít nhất 2v, nên khi 2v bằng
ngưỡng kháng R thì ca ấy **kháng** theo CLSI, mà quy ước `t >= log2(R)` gọi là không kháng. Sulfisoxazole
có **227** ca kháng chứ không phải 0; cefoxitin 142 chứ không phải 132; tổng **868** chứ không phải 631.

## Kết quả, bảy thuốc, 11.563 cặp bộ gene với thuốc

| | lời gọi chắc | bỏ sót | số ca bỏ sót |
|---|---|---|---|
| quy tắc gene, danh mục allele | 0,9183 | 0,0346 | 30 |
| đường ống, hàm mục tiêu nền | 0,7620 | 0,0403 | 35 |
| đường ống, có trọng số lớp | 0,7593 | 0,0219 | 19 |
| ghép, hàm mục tiêu nền | 0,7591 | 0,0161 | 14 |
| **ghép, có trọng số lớp** | **0,7578** | **0,0150** | **13** |

- **Phép ghép trội đường ống một mình ở cả bảy thuốc**, mất 17 lời gọi chắc để bắt thêm 6 ca, tức 2,8
  xét nghiệm mỗi ca. Trên sulfisoxazole hai thứ bỏ sót **cùng năm ca**, vì cả năm đều không mang `sul`.
- **Đường ống một mình so với quy tắc**: 1.838 lời gọi chắc đổi lấy 11 ca, **167 xét nghiệm mỗi ca**.
- **Cơ chế**: nhóm mang 838 ca bị bỏ sót 0,0072, nhóm thiếu 30 ca bị bỏ sót 0,4333, tỉ số **60,5**. Nhánh
  nền 0,0251 so với 0,4667. Trọng số lớp cắt **71%** ở nhóm mang và **7%** ở nhóm thiếu.

**Nhất quán**: trên năm thuốc nhãn không đổi, đường ống bỏ sót 12 và phép ghép 7, khít với đợt HAJ, HAK.

## Cái thay đổi so với con số sáu thuốc nhãn cũ

Mọi kết luận giữ chiều. Độ lớn đổi: phép ghép giảm bỏ sót **32%** (19 xuống 13) chứ không phải 43%, vì cả
năm ca bỏ sót của sulfisoxazole đều thiếu cơ chế nên phép ghép không cứu được. Bản thảo phải thay mọi con
số sáu thuốc bằng con số bảy thuốc.

## Sổ cái

Năm phép thử thật, sai không, dự báo sai 1,65.
