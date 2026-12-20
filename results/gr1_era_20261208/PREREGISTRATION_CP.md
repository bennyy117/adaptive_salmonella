# Chốt trước, đợt CP: kết quả của CF và CL có đứng khi đổi hạt không (08/12/2026, đêm thứ hai mươi, chạy sang đêm thứ hai mươi mốt)

## Chuyện gì đang treo

CF (GCN của GR1 có định danh nút) và CL (thêm họ gene làm nút) mỗi bản chỉ chạy một hạt, 42. Dự án đã ghi rằng GCN đã công bố rất nhạy với hạt: AMP
hạt 7 có F1 validation bằng 0, so với 0,5517 ở hạt 42 (`loss_seed_recheck_20261107`). Bản chuẩn hóa readout thì ổn định qua hai hạt trên validation
(F1 trung bình chênh 0,0013). Trước khi đưa CF và CL vào báo cáo, phải biết chúng thuộc loại nào.

## Những gì em đã biết trước khi chạy

- Kết quả tập kiểm hạt 42 em đã thấy: CF AMP 0,886; CL AMP 0,987. Các thuốc khác của CF và CL em chưa thấy khi viết tệp này.
- Script đã thêm tham số `--seed` và `--out`, mặc định giữ đúng lần chạy hạt 42.

## Định nghĩa, chốt trước khi chạy

- Chạy lại `train_identity.py` và `train_identity_amr.py` với `--seed 7`, mọi thứ khác như cũ (200 epoch, checkpoint ở BCE validation thấp nhất), ra
  `cf_identity_seed7/` và `cl_identity_amr_seed7/`.
- So trung bình diện tích ROC tập kiểm năm thuốc giữa hai hạt, trên cùng 234 bộ gen mỗi thuốc.

## Dự đoán, viết trước khi chạy

**CP1.** Trung bình của CL ở hạt 7 nằm **trong vòng 0,02** của hạt 42. Tin chừng 80 phần trăm.

**CP2.** Trung bình của CF ở hạt 7 nằm **trong vòng 0,03** của hạt 42. Tin chừng 65 phần trăm.

## Luật đọc kết quả, chốt trước

- Cả hai đạt: con số một hạt của CF và CL trích được, kèm biên độ hai hạt.
- Một trong hai trượt: chỉ báo trung bình hai hạt cho bản ấy, và nói nó nhạy với hạt.

## Không được nói

- Hai hạt không phải phân phối; đây chỉ là phép soát xem một hạt có lừa mình không.
