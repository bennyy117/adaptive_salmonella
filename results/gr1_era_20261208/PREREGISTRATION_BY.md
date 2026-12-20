# Chốt trước, đợt BY: một chuông báo không cần nhãn cho chỗ mô hình mục đi (08/12/2026, đêm thứ mười sáu)

## Chuyện gì đang treo

Đợt BT tìm ra vì sao L1 mất xếp hạng ở chiều xuôi: nó dựa vào cột đánh dấu, và sang thời kỳ mới các dấu ấy rời
khỏi cơ chế. Một nơi triển khai thật không có nhãn kiểu hình của năm nay, nên không đo được bỏ sót. Nhưng nó luôn
có kiểu gen, tức luôn chạy được luật tra gene. Câu hỏi: **tỉ lệ mô hình bất đồng với luật**, thứ đo được mà không
cần nhãn nào, có báo trước chỗ mục ấy không.

## Những gì em đã biết trước khi chạy

- Đợt BR, L1 nội bộ trên ma trận accessory, chiều xuôi: bỏ sót 73 và báo nhầm 51 ở ngưỡng 0,5; mức phạt ở chỗ cắt
  bằng nhau +0,0650, chiều ngược 0. Theo thuốc chiều xuôi: CHL +0,1212, AMP +0,0784, TET +0,0686, AXO +0,0667, FIS
  +0,0654, AUG và FOX 0.
- Đợt BT: thêm 30 cột họ gene (không gian e) thì mức phạt chiều xuôi còn +0,0096.
- `br_diem.pkl` đã lưu dự đoán CV 5 phần **bên trong** thời kỳ huấn luyện và điểm trên thời kỳ kiểm cho L1 nội bộ.
- Em **chưa** tính tỉ lệ bất đồng giữa mô hình và luật ở bất cứ đâu.

## Định nghĩa, chốt trước khi chạy

- **Bất đồng:** tỉ phần ô có nhãn (bảy thuốc gộp) mà lời gọi của mô hình ở 0,5 khác lời gọi của luật (danh mục
  sửa). Nhãn chỉ dùng để chọn tập ô, không dùng trong phép đo.
- **Mức nền:** bất đồng giữa dự đoán CV bên trong thời kỳ huấn luyện và luật, trên chính thời kỳ huấn luyện.
  **Mức triển khai:** bất đồng giữa điểm của mô hình trên thời kỳ kiểm và luật, trên thời kỳ kiểm.
  **Tỉ số chuông** = mức triển khai chia mức nền.
- Không gian (a) đọc từ `br_diem.pkl`; không gian (e) khớp lại như đợt BT, dự đoán CV bên trong thời kỳ huấn luyện
  theo đúng cách của đợt BR (hạt 20261214).

## Dự đoán, viết trước khi chạy

**BY1.** Không gian (a), chiều xuôi: tỉ số chuông **ít nhất 1,5**. Tin chừng 55 phần trăm.

**BY2.** Không gian (e), chiều xuôi: tỉ số chuông **nhiều nhất 1,2**. Tin chừng 60 phần trăm.

**BY3.** Không gian (a), chiều xuôi, qua bảy thuốc: hệ số Spearman giữa mức tăng bất đồng (triển khai trừ nền) và
mức phạt ở chỗ cắt bằng nhau **ít nhất 0,5**. Tin chừng 45 phần trăm.

**BY4.** Không gian (a), chiều ngược (nơi mức phạt bằng 0): tỉ số chuông **dưới 1,5**. Tin chừng 55 phần trăm.

## Luật đọc kết quả, chốt trước

- BY1 và BY4 cùng đạt: bất đồng với luật là một chuông báo dùng được, kêu đúng ở chiều mô hình mục và im ở chiều
  không mục, mà không cần một nhãn nào của năm triển khai.
- BY1 đạt mà BY4 trượt: chuông kêu ở cả hai chiều, nên nó báo **đổi thời kỳ** chứ không báo **mô hình mục**.

## Phải báo dù kết quả thế nào

- Mức nền, mức triển khai, tỉ số chuông theo từng thuốc, hai không gian, hai chiều.

## Không được nói

- Bảy thuốc là bảy điểm cho phép Spearman; một cohort, một cách cắt thời kỳ.
