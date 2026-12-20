# Pilot WL: conformal risk control theo dòng xấu nhất (23:30 ngày 14/12/2026)

Dùng lại dữ liệu thô đã lưu của đợt HAH (không khớp mô hình mới), nên chỉ là pilot rẻ, không phải bằng chứng cuối.
Mục tiêu: HAH cho thấy CRC gộp (pooled) vỡ khi bỏ một dòng (VME 0,118 ở mức 0,05).

Nhánh (cùng mô hình "gop", cùng ca kháng hiệu chuẩn, chỉ khác cách chọn lambda; gọi chắc nhạy khi m > lambda):
- P  : CRC gộp của HAH (lam_crc trên mọi ca kháng hiệu chuẩn).
- WL : theo dòng xấu nhất. Mỗi dòng hiệu chuẩn có >= 5 ca kháng: lambda_d = phân vị (1-a) thực nghiệm của m trong dòng; lambda = max_d lambda_d. Nếu không dòng nào đủ 5 ca: không khả thi.
- WLP: max(lambda_WL, lambda_P).

Dự đoán (độ tin %):
- WL1 (70) WL có VME gộp thấp hơn P ở a=0,05 trên các ô khả thi cho cả hai.
- WL2 (45) WL đạt VME <= 0,05 gộp ở a=0,05.
- WL3 (75) WL gọi chắc ít hơn P (cái giá).
- WL4 (60) WL gọi chắc nhiều hơn đường ống khuyến nghị? KHÔNG: dự đoán WL gọi chắc ÍT hơn đường ống khuyến nghị (65).
- WL5 (50) VME của WL không thấp hơn đường ống khuyến nghị (0,022) ở a=0,05.

Quy tắc đọc: nếu WL1 trượt thì hướng không có lợi, ghi kết quả âm. Nếu WL2 trượt, bảo đảm vẫn không giữ được; nói đúng như vậy.
Nhãn: kiem_duyet cho cefoxitin, sulfisoxazole; quy_uoc cho amox/clav, chloramphenicol, gentamicin, nalidixic (nhãn không đổi).
