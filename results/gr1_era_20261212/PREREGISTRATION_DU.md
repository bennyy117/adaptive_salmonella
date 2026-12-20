# Chốt trước, đợt DU: kết luận của dự án có đứng khi đổi ngưỡng soát danh mục không (12/12/2026, đêm thứ hai mươi lăm)

## Chuyện gì đang treo

Đợt DJ đêm thứ hai mươi ba cho thấy danh mục không nhúc nhích khi **rút lại mẫu**. Nhưng phép soát danh mục còn bốn **ngưỡng** do chính em chốt từ đầu dự
án và chưa bao giờ đổi: `N_MIN` 10, `P_SAI` 0,25, `P_THIEU` 0,75, `P_NEN` 0,25. Nếu kết luận đổi theo ngưỡng thì nó là lựa chọn của em, không phải của dữ
liệu.

## Những gì em đã biết trước khi chạy

- Với ngưỡng hiện tại, phép sửa bỏ `(AXO, blaHERA)`, `(CIP, gyrA)`, `(GEN, aph)` và thêm `(GEN, ant)`; luật trên cohort nội bộ, bảy thuốc chính, bỏ sót 38
  và báo nhầm 11.
- Đợt DJ: rút lại mẫu 1.000 lần, biên độ của hai con số ấy bằng **không**.
- Em **chưa** đổi ngưỡng lần nào.

## Định nghĩa, chốt trước khi chạy

- Lưới ngưỡng: `N_MIN` trong {5, 10, 20}, `P_SAI` trong {0,15, 0,25, 0,35}, `P_THIEU` trong {0,65, 0,75, 0,85}, `P_NEN` trong {0,15, 0,25, 0,35}; tất cả
  81 tổ hợp.
- Với mỗi tổ hợp: chạy `K.audit` rồi `K.revise` trên cohort **ngoài**, rồi chấm luật trên cohort **nội bộ**, bảy thuốc chính, ghi bỏ sót và báo nhầm, và
  ghi danh mục rút được.
- Báo: biên độ của hai con số qua 81 tổ hợp; số danh mục **khác nhau** rút được; và số cặp (thuốc, họ) đổi ở ít nhất một tổ hợp.

## Dự đoán, viết trước khi chạy

**DU1.** Biên độ số ô bỏ sót qua 81 tổ hợp **nhiều nhất 5**. Tin chừng 55 phần trăm.

**DU2.** Biên độ số ô báo nhầm **nhiều nhất 15**. Tin chừng 50 phần trăm.

**DU3.** Số danh mục khác nhau rút được **nhiều nhất 10** trong 81 tổ hợp. Tin chừng 60 phần trăm.

**DU4.** Bốn chỗ đổi của ngưỡng hiện tại có mặt ở **ít nhất một nửa** số tổ hợp. Tin chừng 65 phần trăm.

## Luật đọc kết quả, chốt trước

- DU1 và DU2 đạt: kết luận của dự án không phụ thuộc ngưỡng, và báo cáo được phép trích con số của luật mà không cần nói về ngưỡng.
- DU1 hoặc DU2 trượt: mọi con số của luật phải báo kèm **biên độ ngưỡng**, và phải nói rõ bốn ngưỡng ấy do em chọn.

## Không được nói

- Lưới này vẫn là lưới do em chọn; nó đo độ nhạy quanh điểm đang dùng, không chứng minh điểm ấy đúng.
