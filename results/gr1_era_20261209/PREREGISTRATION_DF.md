# Chốt trước, đợt DF: chỗ hơn của nút protein có đứng qua phép chia khác không (09/12/2026, đêm thứ hai mươi hai)

## Chuyện gì đang treo

Đợt CX đo rằng bỏ hết 810 nút protein làm trung bình năm thuốc đi từ 0,9691 xuống 0,9609, tức nút protein góp 0,0083. Đợt DC vừa đo rằng biên độ của
**phép chia** là 0,0486, gấp chừng sáu lần chỗ hơn ấy. Vậy chỗ hơn 0,0083 có thể chỉ là một phép chia thuận lợi. Phải chạy lại bản đầy đủ trên phép chia
khác mới biết.

## Những gì em đã biết trước khi chạy

- CX trên phép chia đã công bố: 0,9609; CL: 0,9691; biên độ ba hạt của CX: 0,0005; biên độ năm phép chia của CX: 0,0486, thấp nhất ở chia 2026093 (0,9336),
  cao nhất ở chia 2026094 (0,9822).
- Em chưa chạy CL trên phép chia nào khác phép chia đã công bố.

## Định nghĩa, chốt trước khi chạy

- Chạy `train_identity_amr.py` (bản CL, có nút protein và cạnh STRING, cộng nút họ gene) với `--splits` trỏ vào hai phép chia của đợt DC: **2026093**
  (phép chia tệ nhất cho CX) và **2026094** (tốt nhất cho CX). Hạt mô hình giữ 42, 200 epoch, mọi thứ khác như cũ.
- So trung bình năm thuốc của CL với CX trên **đúng cùng phép chia**.

## Dự đoán, viết trước khi chạy

**DF1.** Trên chia 2026093, trung bình của CL **cao hơn** CX (0,9336). Tin chừng 55 phần trăm.

**DF2.** Chỗ hơn CL trừ CX trên mỗi phép chia mới nằm **trong vòng 0,02** của chỗ hơn ở phép chia đã công bố (cộng 0,0083). Tin chừng 45 phần trăm.

**DF3.** Trung bình của CL biến thiên **ít nhất 0,01** qua ba phép chia (đã công bố, 2026093, 2026094). Tin chừng 70 phần trăm.

**DF4.** Trên **ít nhất một** trong hai phép chia mới, CX hơn CL. Tin chừng 50 phần trăm.

## Luật đọc kết quả, chốt trước

- DF4 đạt: chỗ hơn 0,0083 của nút protein không đứng được, và báo cáo phải nói "trong dao động của phép chia", không nói "nút protein góp".
- DF1 và DF2 đạt: chỗ hơn ấy đứng, và nói được rằng nút protein góp chừng một phần trăm diện tích ROC, nhỏ nhưng lặp được.
- DF3 đạt: mọi con số CL trong báo cáo phải kèm biên độ phép chia.

## Không được nói

- Hai phép chia mới được chọn **theo kết quả của CX**, một tệ nhất và một tốt nhất, nên chúng không phải mẫu ngẫu nhiên; DF2 phải đọc như một phép soát
  biên, không phải một khoảng tin cậy.
