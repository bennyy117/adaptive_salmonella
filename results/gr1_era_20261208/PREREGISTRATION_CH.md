# Chốt trước, đợt CH: luật hơn mô hình có phải nhờ phân biệt được bên trong một dòng không (08/12/2026, đêm thứ mười chín)

## Chuyện gì đang treo

Đợt BZ và CD thấy GCN của GR1 xếp ngược bên trong một dòng, còn L1 trên accessory giữ được 0,900. Luật tra gene không biết gì về dòng:
nó chỉ hỏi gene có hay không, và gene kháng thường đến và đi trên plasmid bên trong một dòng. Nếu chỗ hơn của luật là chỗ phân biệt
bên trong dòng, thì diện tích ROC trong dòng của luật phải cao nhất.

## Những gì em đã biết trước khi chạy

- Đợt BZ (234 bộ gen, nhãn GCN): trong cụm `k150`, L1 accessory 0,900, L1 trên 810 protein 0,649, GCN 0,397.
- Luật bỏ sót 29 trên 413 và 9 trên 508 ô kháng ở hai thời kỳ (bảy thuốc, nhãn dự án).
- Em **chưa** tính diện tích ROC trong dòng của luật, hay của các mô hình trên toàn bộ 1.167 bộ gen.

## Định nghĩa, chốt trước khi chạy

- Cohort nội bộ, bảy thuốc, nhãn dự án, mọi bộ gen. **Luật:** danh mục sửa, điểm 0 hoặc 1. **L1 accessory** và **L1 30 họ**: C chọn một lần
  bằng CV 5 phần theo F1 ở 0,5 trên mọi bộ gen có nhãn, rồi dự đoán CV 5 phần ba hạt, lấy trung bình.
- **Diện tích ROC trong dòng:** gộp bảy thuốc, mọi cặp (kháng, nhạy) cùng cụm `k150`, hòa tính một nửa.

## Dự đoán, viết trước khi chạy

**CH1.** Diện tích ROC trong dòng của luật **ít nhất 0,93**. Tin chừng 70 phần trăm.

**CH2.** Của luật **ít nhất bằng** của L1 accessory. Tin chừng 60 phần trăm.

**CH3.** Của L1 30 họ **ít nhất 0,93**. Tin chừng 65 phần trăm.

## Luật đọc kết quả, chốt trước

- CH1 và CH2 đạt: chỗ hơn của luật nằm ở việc phân biệt bên trong dòng, đúng chỗ mô hình dựa vào dòng và vào cột đánh dấu yếu nhất.
- CH2 trượt: mô hình accessory phân biệt trong dòng còn tốt hơn luật, và chỗ hơn của luật phải nằm ở chỗ khác (ngưỡng, độ bền qua thời kỳ).

## Không được nói

- Các cặp không độc lập; đây là phép mô tả.
