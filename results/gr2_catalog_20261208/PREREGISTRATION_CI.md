# Chốt trước, đợt CI: tính trung gian là kháng ở cohort ngoài, luật có thua không (08/12/2026, đêm thứ mười chín)

## Chuyện gì đang treo

Đợt CC thấy với nhãn gộp trung gian vào kháng, luật thua mô hình học ở cohort nội bộ, gần như trọn vì AUG, và phần làm sau cho thấy lý do
là `blaCARB` (64 trên 68 ca trung gian AUG). Kiểm thẳng dòng `blaCARB` ở cohort ngoài thì không được: chỉ 2 bộ gen mang nó có MIC AUG.
Nhưng câu hỏi rộng hơn thì kiểm được ngoài mẫu: ở tám serovar khác, nếu tính trung gian là kháng, luật có thua mô hình không, hay chuyện
của đợt CC là riêng Typhimurium.

## Những gì em đã biết trước khi chạy

- Đợt CC (nội bộ, năm thuốc): nhãn gộp trung gian, tổng lỗi luật 106, L1 họ gene 49; thêm `blaCARB` vào AUG thì luật 43 (làm sau).
- Cohort ngoài: 46 bộ gen mang `blaCARB`; 1.675 bộ gen có MIC AUG từ phòng thí nghiệm.
- Em **chưa** dựng nhãn gộp trung gian cho cohort ngoài.

## Định nghĩa, chốt trước khi chạy

- **Nhãn gộp trung gian** dựng lại từ bảng thô, chín thuốc chính: nếu bộ gen có chữ phòng thí nghiệm ghi thì kháng hoặc trung gian là 1, nhạy
  là 0 (theo đa số, hòa thì bỏ); nếu không thì từ MIC phòng thí nghiệm (mg/L) theo ngưỡng nhạy CLSI: trên ngưỡng nhạy là 1, từ ngưỡng
  nhạy trở xuống là 0. Ngưỡng nhạy: AMP 8, AUG 8, AXO 1, CHL 8, FIS 256, FOX 8, TET 4, NAL 16, GEN 4.
- **Luật:** danh mục máy mức allele. **Mô hình:** L1 trên 30 cột họ gene, C chọn bằng CV 5 phần theo F1 ở 0,5, dự đoán CV 5 phần ba hạt.
- So tổng lỗi (bỏ sót cộng báo nhầm) ở ngưỡng 0,5, gộp chín thuốc.

## Dự đoán, viết trước khi chạy

**CI1.** Với nhãn gộp trung gian, gộp chín thuốc, luật **ít tổng lỗi hơn** mô hình họ gene. Tin chừng 65 phần trăm.

**CI2.** Số ô đổi nhãn khi gộp trung gian (so với nhãn dự án, trên các ô có cả hai) **nhiều nhất 3 phần trăm**. Tin chừng 60 phần trăm.

**CI3.** Với nhãn gộp trung gian, số ô bỏ sót của luật **tăng dưới một nửa** so với nhãn dự án, trên cùng tập ô. Tin chừng 55 phần trăm.

## Luật đọc kết quả, chốt trước

- CI1 đạt: chuyện luật thua khi gộp trung gian là riêng Typhimurium, gắn với `blaCARB`; kết luận trung tâm đứng ở cohort ngoài với cả hai
  cách gán nhãn.
- CI1 trượt: định nghĩa nhãn đổi kết luận ở cả hai cohort, và mọi so sánh luật với mô hình phải báo cả hai cách.

## Không được nói

- Nhãn dựng lại dùng ngưỡng CLSI hiện hành cho mọi bản ghi MIC, không theo năm đo.
