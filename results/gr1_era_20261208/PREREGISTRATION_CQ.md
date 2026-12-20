# Chốt trước, đợt CQ: các bản GCN đã chữa có đuổi kịp bảng tra ở đúng ngân sách gọi kháng của nó không (08/12/2026, đêm thứ hai mươi)

## Chuyện gì đang treo

Đợt BV trao cho GCN đã công bố đúng số lời gọi kháng của bảng tra trên 234 bộ gen tập kiểm mỗi thuốc: gộp năm thuốc, nhãn dự án (kháng so với phần còn
lại, bỏ trung gian), 103 ca kháng, luật bỏ sót 5, GCN bỏ sót 59. Đêm nay biết bản ấy có đầu ra sụp. Câu thực dụng cho báo cáo: các bản đã chữa (chuẩn
hóa readout của tháng 11, CF, CL) bỏ sót bao nhiêu ở cùng ngân sách ấy.

## Những gì em đã biết trước khi chạy

- Diện tích ROC tập kiểm, nhãn của GCN: bản chuẩn hóa 0,8937; 0,9003; 0,9435; 0,9163; 0,8305. CF AMP 0,886, AUG 0,851. CL AMP 0,987. Các thuốc còn
  lại của CF và CL em chưa thấy.
- Em **chưa** đặt bản nào ở ngân sách của luật.

## Định nghĩa, chốt trước khi chạy

- Chép đúng `part_bv.py`: 234 bộ gen tập kiểm đã công bố mỗi thuốc, nhãn dự án (bỏ ô trung gian); ngân sách là số bộ gen luật gọi kháng trong các ô
  ấy; bỏ sót kỳ vọng khi gọi đúng ngần ấy điểm cao nhất, hòa chia đều. Gộp năm thuốc.

## Dự đoán, viết trước khi chạy

**CQ1.** Bản chuẩn hóa readout, ở ngân sách của luật, bỏ sót **ít nhất gấp ba** luật (từ 15 trở lên, so với 5). Tin chừng 75 phần trăm.

**CQ2.** CL bỏ sót **nhiều nhất gấp đôi** luật (từ 10 trở xuống). Tin chừng 60 phần trăm.

**CQ3.** CF bỏ sót **ít nhất gấp ba** luật (từ 15 trở lên). Tin chừng 70 phần trăm.

## Luật đọc kết quả, chốt trước

- CQ1 đạt: chữa đầu ra làm GCN xếp tốt hơn nhiều nhưng ở ngân sách thực dụng nó vẫn thua xa bảng tra, vì không biết gene kháng.
- CQ2 đạt: cho GCN họ gene thì nó tới gần bảng tra; phần còn lại là chuyện của đợt CO (một hồi quy trên cùng cột có làm được như thế không).

## Không được nói

- 234 bộ gen mỗi thuốc, 103 ca kháng gộp; vài ca bỏ sót đổi được kết luận.
