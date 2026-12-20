# Chốt trước, đợt DN: cần bao nhiêu bộ gen của chính cohort ấy để bằng luật (10/12/2026, đêm thứ hai mươi ba)

## Chuyện gì đang treo

Đợt CZ đo đường cong cỡ trên cohort nội bộ và thấy ngay ở 816 bộ gen mô hình vẫn chưa bắt kịp luật ở số ô bỏ sót. Đợt DI thì cho thấy khi huấn luyện trên
chính cohort ngoài, AMP về 12,0 so với 11 của luật. Vậy con số đáng đưa vào báo cáo là: **trên cohort của chính mình, cần bao nhiêu bộ gen có nhãn**.

## Những gì em đã biết trước khi chạy

- Đợt DI, AMP bỏ một serovar ra ngoài, đủ cỡ (chừng 1.600 tới 1.780 bộ gen huấn luyện): bỏ sót kỳ vọng 12,0 so với 11 của luật.
- Đợt CZ nội bộ: 50 bộ gen cho 30,0 ca bỏ sót, 100 cho 11,0, 400 cho 7,7, 816 cho 5,7, luật 5.

## Định nghĩa, chốt trước khi chạy

- Chỉ thuốc **AMP**, chỗ lệch lớn nhất và nhiều ca nhất.
- Bỏ một serovar ra ngoài như đợt DI, tám serovar. Trong phần huấn luyện, cắt ngẫu nhiên xuống cỡ 100, 250, 500, 1.000 và đủ, bằng
  `np.random.default_rng(42).choice(..., replace=False)`, **không phân tầng**; validation vẫn là 10 phần trăm của phần huấn luyện đã cắt.
- 100 epoch, hạt 42, mọi thứ khác như đợt DI. Số báo là bỏ sót kỳ vọng gộp tám serovar ở ngân sách của luật.

## Dự đoán, viết trước khi chạy

**DN1.** Ở 500 bộ gen, bỏ sót kỳ vọng gộp **dưới 20**. Tin chừng 60 phần trăm.

**DN2.** Ở 1.000 bộ gen, nằm **trong vòng 5 ô** của bản đủ (12,0). Tin chừng 65 phần trăm.

**DN3.** Ở 100 bộ gen, bỏ sót kỳ vọng gộp **ít nhất 40**. Tin chừng 55 phần trăm.

**DN4.** Không cỡ nào **thấp hơn** 11 của luật. Tin chừng 75 phần trăm.

## Luật đọc kết quả, chốt trước

- DN2 đạt: báo cáo nói được "chừng một nghìn bộ gen có nhãn của chính cohort ấy là đủ để ngang luật ở AMP".
- DN4 trượt: có cỡ mà mô hình hơn luật; phải kiểm lại, vì đó sẽ là lần đầu trong dự án.

## Không được nói

- Đây là AMP, thuốc nhiều ca kháng nhất và có gene cơ chế phổ biến; không được suy ra cho CHL, nơi đợt DI cho thấy chuyện khác hẳn.
