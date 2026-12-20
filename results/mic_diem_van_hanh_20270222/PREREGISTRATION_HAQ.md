# Chốt trước đợt HAQ: đường cong điểm vận hành của phép ghép quy tắc gene với đường ống

Viết 21:20 ngày 14/12/2026 (giờ máy, lệnh `date` chạy riêng ngay trước). Đêm 91. **Không sửa tệp này sau
khi chạy.** Chưa có con số nào của đường ống ở alpha khác 0,10 dưới nhãn đúng.

## Vì sao

Phép ghép (gọi nhạy chỉ khi quy tắc danh mục allele **và** đường ống cùng nói nhạy) đang được khuyến nghị ở
một điểm duy nhất, alpha 0,10: gọi chắc 0,7578, bỏ sót 13 trên 868. Quy tắc một mình gọi chắc 0,9183, bỏ
sót 30. Khoảng cách 16 điểm lời gọi chắc là giá của phép ghép. Câu hỏi thực hành: nới alpha thì phép ghép
lấy lại được bao nhiêu lời gọi, và bỏ sót tăng tới đâu? Một phòng xét nghiệm cần cả đường cong, không cần
một điểm.

## Thiết kế

- Khung y hệt nhánh tuyến tính của đợt HAP khung phụ (tức đợt HAO): cohort, bỏ một serovar, ma trận X, bảy
  thuốc có ngưỡng, nhãn đúng, `DuongOng("lin")` của `hap_mlp.py` (hợp lý cân bằng lớp, gộp điểm lệch chéo
  dòng, tỉ số mật độ). **Một lần khớp** cho mỗi (thuốc, serovar giữ lại); chỉ ngưỡng đổi theo alpha.
- Lưới alpha: **0,05; 0,10; 0,20; 0,30; 0,40**, chốt ở đây.
- **Cổng**: ở alpha 0,10, lời gọi chắc phải trùng đợt HAO ở cả 11.563 quan sát. Trượt thì sửa mã, không chấm.
- Quy tắc: không mang allele nào mà danh mục allele gán cho thuốc ấy (`haj_co_che_allele`, cột `mang` của
  HAO). Phép ghép ở mỗi alpha: quy tắc và đường ống cùng gọi chắc nhạy.

## Dự đoán

Gọi chắc và bỏ sót đều gộp trên 11.563 quan sát và 868 ca kháng.

| mã | tin | điều đoán |
|---|---|---|
| HAQ1 | 65 | ở **mọi** alpha của lưới, phép ghép mất không quá 0,02 lời gọi chắc so với đường ống một mình cùng alpha |
| HAQ2 | 55 | có một alpha trong lưới mà phép ghép bỏ sót **ít hơn 30** (quy tắc) và gọi chắc **từ 0,85** |
| HAQ3 | 50 | ở alpha 0,05, phép ghép bỏ sót **không quá 10** |
| HAQ4 | 55 | phép ghép ở alpha 0,20 **trội** đường ống một mình ở alpha 0,10: bỏ sót không quá 19 **và** gọi chắc từ 0,7593 |

Không phải phép thử, viết ra để khỏi tự lừa: phép ghép không bao giờ bỏ sót nhiều hơn đường ống cùng alpha
(lời gọi của nó là tập con), và bỏ sót của đường ống không giảm khi alpha tăng (ngưỡng đơn điệu).

## Quy tắc đọc

- Đường cong được báo cáo dù dự đoán nào trượt, thành một hình mới của bản thảo.
- Nếu HAQ2 đạt thì bản thảo được nói: "ở alpha X, phép ghép vừa bỏ sót ít hơn quy tắc vừa giữ được Y phần
  lời gọi của nó", với X, Y đọc từ bảng. Nếu trượt thì nói không alpha nào trong lưới làm được cả hai.
- Không đổi cấu hình khuyến nghị theo kết quả này; điểm vận hành là lựa chọn của phòng xét nghiệm.
