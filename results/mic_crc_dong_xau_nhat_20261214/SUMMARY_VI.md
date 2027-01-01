# Pilot WL: CRC theo dòng xấu nhất — kết quả (23:35 ngày 14/12/2026)

Mã `code/gr2_mic/wl_crc.py`, console `wl_console.txt`, theo ô `wl_theo_o.csv`. Chốt trước `PREREGISTRATION_WL.md` (viết trước khi chạy). Dùng lại dự đoán thô của HAH, 46–48 ô, 6 thuốc, nhãn đúng CLSI. **Đã có verify độc lập** (27/12/2026): toàn bộ `wl_theo_o.csv` và các con số tóm tắt ở mức a=0,05 và a=0,10 được tính lại độc lập từ tệp thô của HAH trong `results/mic_nhan_dung_con_lai_20270223/verify_has.py` (2.180 phép kiểm, 0 lệch, `TAT CA KHOP`).

## Một dòng
Lấy lambda theo dòng xấu nhất **giảm** VME của CRC gộp khoảng 31% (0,1285 → 0,0884 ở a=0,05; 0,1651 → 0,1074 ở a=0,10) và tốn 2,8 điểm lời gọi chắc, nhưng **vẫn không giữ được mức đặt** và vẫn kém xa đường ống khuyến nghị (VME 0,020).

| a=0,05, 46 ô | bỏ sót/ca kháng | VME | gọi chắc |
|---|---|---|---|
| CRC gộp (P) | 109/848 | 0,1285 | 0,7824 |
| dòng xấu nhất (WL) | 75/848 | 0,0884 | 0,7541 |
| WL ∨ P | 75/848 | 0,0884 | 0,7283 |
| đường ống khuyến nghị | 17/848 | 0,0200 | 0,8086 |

Lợi của WL dồn ở gentamicin (0,125 → 0,016) và cefoxitin (0,239 → 0,204); cefoxitin/Heidelberg vẫn bỏ sót 27/35. Sulfisoxazole/Enteritidis (3/3) không đổi vì dòng đó không có ca kháng hiệu chuẩn nào đủ 5 ca.

## Chấm
- WL1 (70) VME WL < P: **đạt**.
- WL2 (45) VME WL ≤ 0,05: **trượt** (0,0884).
- WL3 (75) WL gọi chắc ít hơn P: **đạt**.
- WL4 (65) WL gọi chắc ít hơn đường ống khuyến nghị: **đạt** (0,754 so với 0,809).
- WL5 (50) VME WL không thấp hơn khuyến nghị: **đạt**.
Bốn đạt, một trượt.

## Kết luận theo quy tắc đọc
Hướng có lợi một phần nhưng **không** đủ: ràng buộc theo dòng hiệu chuẩn không đảm bảo dòng bị giữ lại, vì dòng đó khó hơn mọi dòng đã thấy (cùng cơ chế HAH). Đây vẫn là kết quả âm có đối chứng, tăng thêm lý lẽ giữ bảo đảm độ phủ + ghép quy tắc gene.

## Giới hạn
Pilot trên dữ liệu đã lưu, một bộ chia, không khoảng tin cậy; lambda_d dùng phân vị thực nghiệm không hiệu chỉnh mẫu hữu hạn (nên WL không phải bảo đảm lý thuyết); KMIN=5 chọn trước, chưa quét. Bước tiếp: hiệu chỉnh mẫu hữu hạn theo dòng, hoặc DRO có biên độ (inflate) học bằng leave-one-lineage-out.
