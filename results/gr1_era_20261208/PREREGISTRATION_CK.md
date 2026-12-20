# Chốt trước, đợt CK: chuông báo không cần nhãn cần bao nhiêu bộ gen (08/12/2026, đêm thứ hai mươi)

## Chuyện gì đang treo

Đợt BY dựng một chuông báo không cần nhãn: tỉ lệ bất đồng giữa mô hình học và bảng tra ở nơi triển khai, chia cho tỉ lệ ấy trong CV của
thời kỳ huấn luyện. Gộp cả thời kỳ mới (2017 tới 2022), nó kêu ở cấu hình mô hình hỏng và im ở cấu hình không hỏng. Mục treo 6 khuyên
"tăng quá nửa là dấu hiệu thôi tin mô hình". Nhưng chưa ai hỏi chuông ấy cần bao nhiêu bộ gen chưa nhãn mới đáng tin, và nó có kêu đúng
ở từng năm riêng không, trong khi nơi triển khai thật nhận bộ gen theo lô.

## Những gì em đã biết trước khi chạy

- Đợt BY, gộp bảy thuốc, chiều xuôi thời gian: tỉ số chuông của L1 trên accessory, ký hiệu (a), là **1,627**; của L1 trên accessory cộng
  30 họ gene, ký hiệu (e), là **1,033**. Chiều ngược của (a): 0,660.
- Đợt BR và BT: (a) bị phạt xếp hạng ở chiều xuôi (+0,0650 ở chỗ cắt bằng nhau); (e) gần như không (+0,0096).
- Em **chưa** tính tỉ số chuông theo từng năm, và chưa tính phân phối của nó khi chỉ có một mẫu nhỏ.

## Định nghĩa, chốt trước khi chạy

- Mọi thứ như đợt BY: cohort nội bộ, bảy thuốc chính, huấn luyện trên 2015 và 2016, triển khai trên 2017 tới 2022. (a) đọc từ
  `br_diem.pkl`; (e) khớp lại với C của đợt BT. Bất đồng: xác suất từ 0,5 trở lên khác lời gọi của luật, trên các ô có nhãn như đợt BY.
- **Mức nền:** tỉ lệ bất đồng CV trong thời kỳ huấn luyện, gộp bảy thuốc, của đúng cấu hình ấy (cố định, như đợt BY).
- **Tỉ số chuông của một tập bộ gen:** số ô bất đồng chia số ô có nhãn của tập ấy, rồi chia mức nền. **Chuông kêu** khi tỉ số từ 1,5 trở lên.
- **Theo năm:** mỗi năm 2017 tới 2022 là một lô.
- **Theo cỡ mẫu:** rút n bộ gen không hoàn lại từ thời kỳ mới, n bằng 25, 50, 100, 200, 400; 4.000 lần rút mỗi n, hạt 20261220. Xác suất kêu là tỉ
  lệ lần rút có tỉ số từ 1,5 trở lên.

## Dự đoán, viết trước khi chạy

**CK1.** Chuông của (a) kêu ở **ít nhất 3 trên 6** năm. Tin chừng 65 phần trăm.

**CK2.** Chuông của (e) kêu ở **nhiều nhất 1 trên 6** năm. Tin chừng 80 phần trăm.

**CK3.** Với 100 bộ gen, xác suất kêu của (a) **ít nhất 0,6** và của (e) **nhiều nhất 0,2**, cùng lúc. Tin chừng 50 phần trăm.

**CK4.** Với 200 bộ gen, xác suất kêu của (a) **dưới 0,8**. Tin chừng 65 phần trăm. Lý do: tỉ số gộp 1,627 chỉ nhỉnh hơn ngưỡng 1,5 một chút,
nên phải nhiều bộ gen thì mới tách được khỏi ngưỡng.

## Luật đọc kết quả, chốt trước

- CK3 đạt: chuông dùng được với chừng một trăm bộ gen chưa nhãn, tức một lô nhỏ.
- CK4 đạt: muốn chuông kêu đáng tin ở mô hình hỏng cỡ này thì cần vài trăm bộ gen, tức chừng một năm số liệu; khuyến nghị ở mục treo 6 phải
  nói kèm cỡ mẫu.
- CK1 hoặc CK2 trượt: báo tỉ số từng năm, và nói chuông theo lô năm kêu sai bao nhiêu lần.

## Không được nói

- Chỉ một cách chia thời gian và một họ mô hình; con số về cỡ mẫu chỉ đúng cho mức hỏng cỡ này (tỉ số chừng 1,6).
- Rút mẫu từ chính thời kỳ mới không giống một lô thật, vì lô thật dồn theo năm, theo nơi lấy mẫu và theo dòng.
