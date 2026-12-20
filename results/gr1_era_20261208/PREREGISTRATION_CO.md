# Chốt trước, đợt CO: GCN có định danh và họ gene có hơn một mô hình tuyến tính được cùng thông tin không (08/12/2026, đêm thứ hai mươi)

## Chuyện gì đang treo

Lần chạy CL cho GCN của GR1 hai thứ nó thiếu: định danh của 810 protein nút và 30 họ gene kháng làm nút. Nếu nó thắng GCN đã công bố thì câu hỏi
tiếp theo là: phần thắng đến từ **thông tin** mới hay từ **kiến trúc**. Cách hỏi thẳng nhất là cho một hồi quy L1 đúng cùng thông tin ấy (hiện diện 810
protein cộng 30 cột họ gene), cùng split, cùng nhãn, rồi so. Thí nghiệm tháng 11 đã làm phép so ấy cho phần protein (hồi quy trên hiện diện, diện tích ROC
tập kiểm trung bình 0,8925), nhưng chưa ai làm với họ gene.

## Những gì em đã biết trước khi chạy

- Đợt BW, cùng split và nhãn của GCN: L1 trên hiện diện 810 protein 0,886; L1 accessory 0,966; GCN đã công bố 0,758.
- Tháng 11: bản chuẩn hóa readout 0,8969; hồi quy L2 trên hiện diện 810 protein 0,8925.
- Từ việc theo dõi tiến độ: CL đã xong AMP với diện tích ROC tập kiểm 0,987; CF đã xong AMP với 0,886. Em chưa thấy số nào khác của CF hay CL.
- Em **chưa** khớp mô hình L1 nào trên họ gene ở split của GCN.

## Định nghĩa, chốt trước khi chạy

- Như đợt BW (`part_bw.py`): huấn luyện trên train cộng validation (933 bộ gen), thử trên 234 bộ gen tập kiểm, nhãn của GCN; L1 liblinear, C chọn bằng
  CV 5 phần theo diện tích ROC trên lưới 0,01 tới 10, hạt 20261216.
- **(p+h):** 810 cột hiện diện protein cộng 30 cột họ gene (có hay không). **(h):** chỉ 30 cột họ gene.
- So bằng trung bình diện tích ROC tập kiểm năm thuốc.

## Dự đoán, viết trước khi chạy

**CO1.** (p+h) đạt trung bình **ít nhất bằng CL trừ 0,01**. Tin chừng 65 phần trăm.

**CO2.** (h) đạt trung bình **ít nhất 0,95**. Tin chừng 70 phần trăm.

**CO3.** (p+h) hơn (h) **dưới 0,01** ở trung bình. Tin chừng 60 phần trăm.

## Luật đọc kết quả, chốt trước

- CO1 đạt: phần thắng của CL là thông tin (họ gene), không phải kiến trúc đồ thị; một hồi quy trên cùng cột làm được như thế.
- CO1 trượt: kiến trúc có góp thêm khi đã có cùng thông tin, và phải nói vậy trong báo cáo.
- CO3 đạt: biết họ gene rồi thì biết thêm protein nào có mặt gần như không thêm gì.

## Không được nói

- Một split, một hạt; nhãn của GCN (gộp trung gian ở AUG, CHL, FOX), không phải nhãn dự án.
