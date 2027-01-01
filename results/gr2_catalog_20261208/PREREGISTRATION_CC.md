# Chốt trước, đợt CC: với chính nhãn của bài báo, luật có còn thắng mô hình không (08/12/2026, đêm thứ mười tám)

## Chuyện gì đang treo

Kết luận trung tâm của dự án, luật tra gene hơn mô hình học, được chấm bằng nhãn của dự án: kháng so với phần còn lại, bỏ mức
trung gian. Tệp nhãn của bài báo lại **gộp trung gian vào kháng** cho AUG, CHL, FOX (AUG có 71 ca R và 68 ca I). Mức trung gian
thường không có gene trong danh mục, nên với nhãn của bài báo, luật có thể thua. Nếu vậy thì kết luận trung tâm phụ thuộc vào
cách định nghĩa nhãn, và phải nói rõ.

## Những gì em đã biết trước khi chạy

- Với nhãn chỉ R, luật bỏ sót 29 trên 413 ô kháng ở thời kỳ cũ và 9 trên 508 ở thời kỳ mới (bảy thuốc).
- Trên 234 bộ gen tập kiểm của GCN (đợt BV): với nhãn chỉ R luật bỏ sót 5 trên 103, với nhãn của bài báo 22 trên 121.
- Em **chưa** so luật với mô hình học bằng nhãn của bài báo trên toàn bộ 1.167 bộ gen.

## Định nghĩa, chốt trước khi chạy

- Năm thuốc có tệp nhãn của bài báo (AMP, AUG, AXO, CHL, FOX), 1.167 bộ gen nội bộ. **Nhãn bài báo:** `data/gr2_gcn/<thuốc>_label.csv`.
  **Nhãn dự án:** chỉ R, như mọi đợt khác.
- **Luật:** danh mục sửa trên 30 cột họ gene. **Mô hình:** L1 liblinear, C chọn bằng CV 5 phần theo F1 ở 0,5; dự đoán bằng CV 5 phần
  trên mọi bộ gen, ba hạt 20261208, 1, 2, lấy trung bình xác suất. Hai mô hình: trên ma trận accessory 4.073 cột, và trên 30 cột họ
  gene.
- **Ở ngân sách của luật:** mô hình gọi kháng đúng bằng số bộ gen luật gọi, nhóm điểm hòa chia đều.

## Dự đoán, viết trước khi chạy

**CC1.** Với nhãn bài báo, luật bỏ sót **ít nhất gấp ba** so với nhãn dự án, gộp năm thuốc. Tin chừng 75 phần trăm.

**CC2.** Với nhãn bài báo, ở AUG, L1 trên accessory bỏ sót **ít hơn** luật ở ngân sách của luật. Tin chừng 65 phần trăm.

**CC3.** Với nhãn bài báo, gộp năm thuốc, luật **vẫn ít tổng lỗi hơn** L1 trên accessory ở ngưỡng 0,5. Tin chừng 50 phần trăm.

**CC4.** Với nhãn bài báo, gộp năm thuốc, L1 trên 30 họ gene bỏ sót **ít hơn** luật ở ngân sách của luật. Tin chừng 50 phần trăm.

## Luật đọc kết quả, chốt trước

- CC2 hoặc CC4 đạt: kết luận "luật hơn mô hình" chỉ đứng khi mức trung gian bị bỏ; với nhãn của bài báo, mô hình học được thứ mà
  danh mục gene không có. Phải ghi rõ ở mọi nơi kết luận trung tâm xuất hiện.
- Cả hai trượt: kết luận đứng được với cả hai cách định nghĩa nhãn.

## Không được nói

- Năm thuốc, một cohort, phép chia ngẫu nhiên.
