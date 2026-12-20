# Chốt trước, đợt DX: bảng điểm vận hành cho báo cáo, kèm khoảng và kèm bản đã lọc (12/12/2026, đêm thứ hai mươi lăm)

## Chuyện gì đang treo

Hai mươi bốn đêm để lại một kết luận gọn: dùng bảng tra gene. Thứ còn thiếu để viết báo cáo là một bảng nói rõ **mỗi nghìn bộ gen thì sai bao nhiêu ô**,
theo từng thuốc, kèm khoảng, và kèm bản sau khi lọc ô nhãn không lặp lại được.

## Những gì em đã biết trước khi chạy

- Luật trên cohort nội bộ, bảy thuốc chính: bỏ sót 38, báo nhầm 11; sau khi lọc còn 2 và 5.
- Ngoài cohort: 54 và 48; sau khi lọc 10 và 40.
- Em **chưa** tách theo thuốc, cũng chưa có khoảng.

## Định nghĩa, chốt trước khi chạy

- Với từng thuốc trong bảy thuốc chính và từng cohort: số ca kháng, số ô bỏ sót, số ô báo nhầm, tỉ lệ bỏ sót trên ca kháng, tỉ lệ báo nhầm trên ca nhạy,
  cả trước và sau khi lọc theo cờ của đợt DS.
- Khoảng 95 phần trăm bằng bootstrap **theo bộ gen**, 2.000 lần, `np.random.default_rng(20261212)`.
- Báo thêm quy đổi "mỗi nghìn bộ gen có nhãn của thuốc ấy".

## Dự đoán, viết trước khi chạy

**DX1.** Trước khi lọc, có **ít nhất một** thuốc mà khoảng 95 phần trăm của tỉ lệ bỏ sót **không chứa** 0. Tin chừng 85 phần trăm.

**DX2.** Sau khi lọc, **nhiều nhất một** thuốc còn khoảng không chứa 0, ở cohort nội bộ. Tin chừng 60 phần trăm.

**DX3.** Thuốc có tỉ lệ bỏ sót cao nhất trước khi lọc là **giống nhau** ở hai cohort. Tin chừng 45 phần trăm.

**DX4.** Ở cohort ngoài, sau khi lọc, tỉ lệ báo nhầm gộp vẫn **cao hơn** tỉ lệ bỏ sót gộp. Tin chừng 70 phần trăm.

## Luật đọc kết quả, chốt trước

- Bảng này là thứ đưa vào báo cáo, không phải một phép thử giả thuyết; bốn dự đoán trên chỉ để em không vẽ bảng rồi đọc theo ý mình.

## Không được nói

- Bootstrap theo bộ gen không tính tới chuyện các bộ gen cùng dòng không độc lập; khoảng ở đây là chặn dưới của độ rộng thật.
