# Chốt trước, đợt CS: bản GCN chuẩn hóa bỏ sót những ca kháng nằm trong dòng phần lớn nhạy (08/12/2026, đêm thứ hai mươi)

## Chuyện gì đang treo

Đợt CQ: ở đúng ngân sách của luật, bản chuẩn hóa readout bỏ sót 36 trên 103 ca kháng, luật 5. Đợt CN: điểm của nó do dòng giải thích 0,925 phương sai. Nếu
nó dựa chủ yếu vào dòng thì ca kháng nó bỏ sót phải là ca kháng **lạc dòng**: nằm trong một dòng mà ở tập huấn luyện phần lớn là nhạy.

## Những gì em đã biết trước khi chạy

- Các số của đợt CQ và CN ở trên. Em **chưa** nhìn ca nào trong 36 ca bỏ sót.

## Định nghĩa, chốt trước khi chạy

- 234 bộ gen tập kiểm mỗi thuốc, nhãn dự án (bỏ ô trung gian), như đợt CQ. Ngân sách là số lời gọi kháng của luật; một ca kháng là **bị bỏ sót** nếu xác suất
  được gọi (hạng trong k điểm cao nhất, hòa chia đều) dưới 0,5.
- **Tỉ lệ kháng của dòng:** trên train cộng validation của split GCN, cùng nhãn, cụm k150, làm trơn như đợt BW: (số kháng cộng tỉ lệ chung) chia (số bộ gen
  cộng 1); cụm không có trong tập huấn luyện thì lấy tỉ lệ chung.
- Gộp năm thuốc; so ca kháng bị bỏ sót với ca kháng được gọi.

## Dự đoán, viết trước khi chạy

**CS1.** Trung vị tỉ lệ kháng của dòng ở ca bị bỏ sót **thấp hơn ít nhất 0,2** so với ở ca được gọi, và phép Mann Whitney một phía cho p **dưới 0,05**. Tin
chừng 70 phần trăm.

## Luật đọc kết quả, chốt trước

- CS1 đạt: bản chuẩn hóa xếp chủ yếu theo dòng; ca kháng lạc dòng là chỗ nó mù, và đó đúng là chỗ bảng tra bắt được vì nhìn gene.
- CS1 trượt: chỗ mù của nó không phải lạc dòng; báo xem các ca bỏ sót có chung gì.

## Không được nói

- 103 ca kháng gộp năm thuốc, một bộ gen có thể kháng nhiều thuốc nên các ca không độc lập.
