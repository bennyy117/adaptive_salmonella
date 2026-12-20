# Đợt HAP: mạng một lớp ẩn thay phần tuyến tính trong đường ống khuyến nghị, kiểm xác nhận trên mười serovar mới

Chốt trước 21:07 ngày 14/12/2026 (`PREREGISTRATION_HAP.md`), chạy 21:11 tới 21:18, chấm 21:16 (khung
chính) và 21:19 (khung phụ). Đêm 91. Bốn đạt, một trượt.

## Câu một dòng

**Mạng một lớp ẩn không bắt thêm ca kháng nào đáng kể trên dòng mới, nhưng quyết đoán hơn.** Trên mười
serovar mới, nhãn đúng: bỏ sót **69** so với **70** trên 2.172 ca kháng, nhưng gọi chắc nhạy **0,7115** so
với **0,6826**, tập hẹp hơn (2,613 so với 2,701 mức), độ phủ theo ô gần như giữ (0,9204 so với 0,9275).
Theo quy tắc đọc đã chốt, bản thảo **không** được viết "tốt hơn" về bỏ sót: HAP5 trượt, và khi bỏ
sulfisoxazole thì chiều đảo (51 so với 49).

## Chấm

| mã | tin | điều đoán | đo được | kết cục |
|---|---|---|---|---|
| HAP1 | 55 | mạng bỏ sót ít hơn tuyến tính, gộp | 69 so với 70 | đạt, hơn đúng một ca |
| HAP2 | 70 | gọi chắc không thấp hơn quá 0,02 | 0,7115 so với 0,6826 | đạt |
| HAP3 | 75 | độ phủ theo ô cách nhau không quá 0,02 | 0,9204 so với 0,9275 | đạt |
| HAP4 | 50 | ngoài Typhimurium bỏ sót ít hơn | 46 so với 48 | đạt |
| HAP5 | 40 | giảm bỏ sót ít nhất 20% tương đối | 1,4% | **trượt** |

Sai thật 1, dự kiến sai 2,10. Đạt HAP1 và HAP4 là nhờ một, hai ca, nên em không coi chúng là bằng chứng.

## Chi tiết

- **Cổng G0 qua**: nhánh tuyến tính của mã mới trùng `BoDuDoanMIC` ở cả 867 cận trên và toàn bộ tập dự
  đoán; hàm khớp mạng có trọng số, với trọng số toàn 1, cho đúng giá trị mục tiêu của `fit_hoc`, lệch 0.
- **Nhánh tuyến tính tái lập HAG**: ở năm thuốc nhãn không đổi, mọi cận trên trùng HAG; ở cefoxitin và
  sulfisoxazole, trọng số lớp mới đổi 2,0% và 0,25% cận trên nhưng không đổi lời gọi chắc nào. Vì thế
  tuyến tính dưới nhãn đúng trên serovar mới là: bỏ sót **70 trên 2.172 (0,0322)**, ngoài Typhimurium
  **48 trên 664 (0,0723)**, gọi chắc 0,6826.
- **Theo thuốc** (bỏ sót tuyến tính / mạng; gọi chắc tuyến tính / mạng): amox clav 7 / 8, 0,471 / 0,570;
  cefoxitin 10 / 10, 0,797 / 0,798; chloramphenicol 8 / 8, 0,874 / 0,933; gentamicin 23 / 24, 0,864 /
  0,829; nalidixic 1 / 1; ciprofloxacin 0 / 0; sulfisoxazole 21 / 18, 0,463 / 0,462.
- **Theo serovar**: mạng gọi chắc nhiều hơn ở 7 trên 10, ít hơn ở 2 (Derby, Reading), bằng ở 1 (kiểm dấu
  p 0,18, nên chưa chắc là thật); bỏ sót bằng nhau ở 7, ít hơn ở 1 (Senftenberg, 22 xuống 19), nhiều hơn
  ở 2 (Hadar và Typhimurium, mỗi nơi thêm 1).
- **Hội tụ**: 3 trên 80 lần khớp mạng chạm trần 1.500 bước (nalidixic, azithromycin, chloramphenicol mỗi
  thuốc một lần); trung bình 314 tới 1.003 bước tuỳ thuốc.

## Khung phụ, cohort, bỏ một serovar, bảy thuốc, nhãn đúng (mô tả, không chấm)

**Nhánh tuyến tính trùng đợt HAO ở cả 11.563 lời gọi chắc**, tức con số bảy thuốc đã ghép từ ba nguồn ở
HAO được tái lập nguyên vẹn bằng một lần chạy mới.

| | bỏ sót | gọi chắc | ghép với quy tắc: bỏ sót | ghép: gọi chắc | độ phủ theo ô (51 ô) | bề rộng |
|---|---|---|---|---|---|---|
| tuyến tính | 19 / 868 | 0,7593 | 13 | 0,7578 | 0,9234 | 3,069 |
| mạng một lớp ẩn | 18 / 868 | 0,7679 | 14 | 0,7670 | 0,9280 | 2,976 |

Cùng một mẫu hình: hẹp hơn, quyết đoán hơn chừng một điểm, bỏ sót xê dịch một ca theo cả hai chiều.

## Bản thảo được nói gì

Theo quy tắc đã chốt: "thay phần tuyến tính bằng mạng một lớp ẩn **không** làm giảm bỏ sót trên dòng mới;
manh mối của mục 12 không được xác nhận theo nghĩa ấy." Được nói thêm, như một quan sát không chốt trước
về độ trội: mạng cho tập hẹp hơn và gọi chắc nhiều hơn mà không bỏ sót thêm, 2,9 điểm trên serovar mới và
0,9 điểm trên cohort, ở 7 trên 10 serovar mới. Cấu hình khuyến nghị **không đổi**: mô hình tuyến tính,
ghép với quy tắc danh mục allele. Mạng là một lựa chọn cho phòng xét nghiệm muốn quyết đoán hơn, không
phải một cải tiến về an toàn.

## Thêm sau khi đợt HAL xong (21:37, mô tả)

Ghép với quy tắc allele của HAL trên serovar mới: tuyến tính bỏ sót **41**, gọi chắc 0,6804; mạng bỏ sót
**43**, gọi chắc 0,7095. Có quy tắc trong vòng thì mạng kém hai ca mà quyết đoán hơn 2,9 điểm, gần đúng cái
phép ghép tuyến tính mua được bằng cách nới alpha (đợt HAR). Kết luận không đổi: quyết đoán hơn, không an
toàn hơn.

## Sổ cái

Năm phép thử thật, sai một.
