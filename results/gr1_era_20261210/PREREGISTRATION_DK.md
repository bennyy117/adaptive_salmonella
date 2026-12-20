# Chốt trước, đợt DK: mô hình học băng gene hay học gene (10/12/2026, đêm thứ hai mươi ba; điều treo số 23)

## Chuyện gì đang treo

Đêm qua đợt DI thấy CHL ở Infantis hỏng nặng (diện tích ROC 0,579, 19 ca bỏ sót) dù cả 33 ca kháng đều mang `floR`. Phần làm sau chỉ ra `floR` đi cùng
`blaCMY` tới 0,867 số lần ở bảy serovar huấn luyện mà ở Infantis chỉ 0,378, và em đọc đó là "mô hình học cả băng gene". **Đó mới là một cách đọc bảng đi
kèm, chưa phải phép đo bên trong mô hình.** Đêm nay đo thẳng, đúng cách đã dùng để bác lời giải thích pha loãng.

## Những gì em đã biết trước khi chạy

- Mọi con số của đợt DI và bảng đi kèm ở `di_bang_floR.csv`.
- `train_external_loso.py` chưa lưu checkpoint, nên phải thêm `--save-model` và chạy lại hai ô (CHL bỏ Infantis, AMP bỏ Infantis). Hạt 42, 100 epoch, mọi
  thứ khác giữ nguyên, nên hai ô ấy phải cho lại đúng con số của đợt DI.

## Định nghĩa, chốt trước khi chạy

- Dựng bộ gen tổng hợp và chạy qua mô hình CHL bỏ Infantis: (a) chỉ `floR`; (b) `floR` cộng `blaCMY`; (c) `floR` cộng `aac` cộng `aadA`; (d) hồ sơ Infantis
  điển hình, tức `floR aph sul tet aac aadA`.
- Phép đếm phản thực: với **từng bộ gen Infantis thật mang `floR`**, thêm `blaCMY` vào vector họ gene rồi chạy lại, xem điểm lên hay xuống.
- Đối chứng ở AMP bỏ Infantis: chỉ `blaCTX M`, và `blaCTX M` cộng `blaCMY`.

## Dự đoán, viết trước khi chạy

**DK1.** Ở mô hình CHL bỏ Infantis, bộ gen chỉ mang `floR` cho xác suất **dưới 0,5**. Tin chừng 50 phần trăm.

**DK2.** `floR` cộng `blaCMY` cao hơn `floR` một mình **ít nhất 0,2**. Tin chừng 60 phần trăm.

**DK3.** Thêm `blaCMY` vào bộ gen Infantis thật làm điểm **tăng ở ít nhất 80 phần trăm** số bộ gen. Tin chừng 65 phần trăm.

**DK4.** Ở mô hình AMP bỏ Infantis, bộ gen chỉ mang `blaCTX M` cho xác suất **dưới 0,5**. Tin chừng 55 phần trăm.

## Luật đọc kết quả, chốt trước

- DK2 và DK3 đạt: cách đọc "học băng gene" được chứng minh bên trong mô hình, và điều treo số 23 đóng được phần giải thích.
- DK1 trượt mà DK2 trượt: `floR` một mình đã đủ, nên chỗ hỏng ở Infantis phải tìm nguyên nhân khác, và em phải rút câu "học băng gene".
- DK4 đạt: cùng một bệnh ở hai thuốc, nhưng ở AMP là gene hiếm còn ở CHL là băng lạ; phải tả hai chuyện riêng.

## Không được nói

- Bộ gen tổng hợp không có thật; nó đo mô hình, không đo sinh học.
- Phép thêm `blaCMY` vào bộ gen thật cũng là bộ gen không có thật; nó là phản thực của mô hình.
