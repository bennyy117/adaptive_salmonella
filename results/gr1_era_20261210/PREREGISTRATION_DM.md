# Chốt trước, đợt DM: ở đúng chỗ luật hỏng, có gì học được không (10/12/2026, đêm thứ hai mươi ba)

## Chuyện gì đang treo

Bảng tra gọi kháng khi bộ gen mang một họ trong danh mục. Chỗ duy nhất một mô hình có thể thêm giá trị là **nhóm luật gọi nhạy mà thật ra kháng**. Nếu
trong nhóm ấy có tín hiệu học được thì nên chạy mô hình cạnh luật; nếu không thì luật là trần, và hai mươi hai đêm so sánh kết thúc ở đó.

## Những gì em đã biết trước khi chạy

Số bộ gen luật gọi âm mà kháng, theo thuốc:

| | AMP | AUG | AXO | CHL | FIS | FOX | TET |
|---|---|---|---|---|---|---|---|
| nội bộ | 12 | 5 | 1 | 3 | 7 | 1 | 9 |
| ngoài cohort | 11 | 1 | 8 | 2 | 11 | 2 | 19 |

Em **chưa** chạy mô hình nào trong nhóm ấy.

## Định nghĩa, chốt trước khi chạy

- Với từng thuốc trong bảy thuốc chính: giữ các bộ gen **luật gọi âm** (không mang họ danh mục nào của thuốc ấy). Huấn luyện hồi quy L1 (`liblinear`,
  `tol` 1e-6, C chọn bằng CV năm lớp trong tập huấn luyện trên lưới 0,01 tới 10) trên 30 cột họ gene của nhóm luật gọi âm **nội bộ**, kiểm trên nhóm luật
  gọi âm **ngoài cohort**. Đó là phép thử ngoài mẫu thật, hai cohort khác nhau.
- Đo: diện tích ROC ngoài mẫu trong nhóm ấy; và ở ngân sách bằng đúng số ca kháng của nhóm ngoài, bắt được bao nhiêu.
- **Luật rỗng, chốt trước:** chỉ chấm các thuốc có **ít nhất 10** ca kháng trong nhóm luật gọi âm ngoài cohort (theo bảng trên là AMP, FIS, TET). Nếu dưới
  hai thuốc đủ điều kiện thì DM2 và DM3 không phải phép thử.

## Dự đoán, viết trước khi chạy

**DM1.** Gộp ba thuốc đủ điều kiện, diện tích ROC ngoài mẫu trong nhóm luật gọi âm **dưới 0,70**. Tin chừng 60 phần trăm.

**DM2.** **Ít nhất một** trong ba thuốc ấy có diện tích ROC **từ 0,70 trở lên**. Tin chừng 45 phần trăm.

**DM3.** Ở ngân sách bằng số ca kháng của nhóm, mô hình bắt được **dưới một nửa** số ca ấy, gộp ba thuốc. Tin chừng 70 phần trăm.

**DM4.** Họ gene có hệ số lớn nhất **khác nhau** giữa ba thuốc. Tin chừng 55 phần trăm.

## Luật đọc kết quả, chốt trước

- DM1 và DM3 đạt: nhóm luật hỏng **không học được** từ 30 họ gene, nên bảng tra là trần của cách tiếp cận này, và báo cáo nói thẳng điều ấy.
- DM2 đạt ở một thuốc: nói riêng thuốc ấy, kèm số ca tuyệt đối, và không gộp thành câu chung.

## Không được nói

- Ba thuốc với 11, 11 và 19 ca kháng là rất mỏng; mọi diện tích ROC ở đây phải báo kèm số ca.
- Nhóm luật gọi âm có cột danh mục bằng 0 theo định nghĩa, nên mô hình chỉ dùng được các họ ngoài danh mục; đây không phải phép so với mô hình đầy đủ.
