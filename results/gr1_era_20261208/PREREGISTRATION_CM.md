# Chốt trước, đợt CM: GCN của GR1 có được huấn luyện đủ lâu không (08/12/2026, đêm thứ hai mươi mốt)

## Chuyện gì đang treo

Mọi kết luận về GCN của GR1 (đợt BV, BW, BZ, CD) dùng các lần huấn luyện 200 epoch đã công bố, checkpoint ở BCE validation thấp nhất. Đọc lại lịch
sử huấn luyện thì ở bốn trong năm thuốc, BCE validation **vẫn đang giảm dốc ở epoch 200** và checkpoint tốt nhất rơi vào epoch 193 tới 199:

| thuốc | epoch 100 | epoch 150 | epoch 200 | checkpoint |
|---|---|---|---|---|
| AMP | 0,4227 | 0,3360 | 0,2845 | 194 |
| AUG | 0,3447 | 0,3012 | 0,2357 | 199 |
| CHL | 0,3461 | 0,3275 | 0,2972 | 193 |
| FOX | 0,2277 | 0,2232 | 0,2157 | 199 |
| AXO | 0,2326 | 0,2311 | 0,2308 | 23 |

Nếu mô hình chưa hội tụ thì con số 0,758 đo ngân sách epoch của báo cáo, không đo kiến trúc. Câu này phải được hỏi trước khi kết luận A4 của sổ cái
được dùng trong báo cáo.

## Những gì em đã biết trước khi chạy

- Thí nghiệm tháng 11 `readout_20261114` đã chỉ ra đầu ra của bản đã công bố bị sụp (36 tới 41 trên 64 đơn vị ẩn chết, trần xác suất dưới 0,5 ở
  ba thuốc) và lập luận trong `PLAN.md` mục 2 rằng chuyện "dự đoán toàn nhãn 0" **không phải do thiếu epoch**: đơn vị ReLU đã chết có gradient
  bằng 0 nên Adam không cập nhật nó. Thêm chuẩn hóa readout thì diện tích ROC tập kiểm lên 0,8969. `diagnostics/DIAGNOSIS_VI.md` chọn không tăng
  epoch sau khi đã thấy tập kiểm, và đòi mọi thay đổi phải là thí nghiệm riêng chốt trước; đợt này là một thí nghiệm như thế.
- Lập luận ấy không trái với đường BCE validation vẫn giảm: các đơn vị còn sống vẫn học, và đơn vị chết có thể sống lại nếu đầu vào của nó (vector
  pooled) dịch chuyển khi hai lớp GCN đổi. Chưa ai chạy quá 200 epoch.
- Đợt CN đêm nay: bản chuẩn hóa xếp đúng trong dòng (0,661), nên chuyện xếp ngược thuộc về bản đã sụp.

- Kết quả gốc (torch 2.5.1, 2 luồng): diện tích ROC tập kiểm AMP 0,7891, AUG 0,8346, AXO 0,6692, CHL 0,8478, FOX 0,6494; trung bình 0,758.
- Máy hiện chạy torch 2.12.1, nên 200 epoch đầu có thể không lặp lại đúng từng bit; tệp đồ thị trùng mã băm.
- Đối chứng: năm con số tóm tắt đồ thị 0,741; bảng tra dòng 0,872; L1 trên định danh nút 0,886; L1 accessory 0,966 (đợt BW). Trong dòng: 0,397 (đợt BZ).
- Lần chạy CF đã xong AMP: 0,886 (em thấy khi theo dõi tiến độ).

## Định nghĩa, chốt trước khi chạy

- Script `code/gr1_gcn/train_long.py`: giữ nguyên mọi thứ của `train.py`, chỉ đổi số epoch: ít nhất 200, nhiều nhất 1.000, dừng khi 100 epoch liền
  không hạ được BCE validation. 2 luồng như lần gốc. Giữ hai checkpoint: tốt nhất trong 200 epoch đầu, và tốt nhất cả lần chạy.
- Năm thuốc, cùng split 816/117/234. Diện tích ROC tập kiểm; trong dòng như đợt BZ (cụm k150).

## Dự đoán, viết trước khi chạy

**CM1.** Ít nhất ba trong bốn thuốc AMP, AUG, CHL, FOX có checkpoint tốt nhất **sau epoch 200**. Tin chừng 85 phần trăm.

**CM2.** Trung bình diện tích ROC tập kiểm năm thuốc của lần chạy dài **cao hơn 0,758 ít nhất 0,03**. Tin chừng 55 phần trăm.

**CM3.** Lần chạy dài vẫn **thấp hơn** bản chuẩn hóa của tháng 11 (0,8969) ở trung bình năm thuốc. Tin chừng 85 phần trăm.

**CM4.** Diện tích ROC trong dòng của lần chạy dài **vẫn dưới 0,5**. Tin chừng 55 phần trăm.

**CM5.** Ở checkpoint tốt nhất của lần chạy dài, AMP **vẫn còn ít nhất 30 trên 64** đơn vị ẩn chết trên toàn bộ 1.167 đồ thị (đơn vị chết: đầu ra
ReLU bằng 0 ở mọi đồ thị, như `readout_20261114`). Tin chừng 70 phần trăm.

Kiểm lặp lại, không tính là dự đoán: checkpoint tốt nhất trong 200 epoch đầu cho diện tích ROC tập kiểm trong vòng 0,01 của kết quả gốc ở cả năm
thuốc (khác phiên bản torch nên không đòi trùng từng bit).

## Luật đọc kết quả, chốt trước

- CM2 đạt: con số 0,758 là của ngân sách 200 epoch; A4 phải nói "ở ngân sách epoch của báo cáo", và báo cáo GR1 nên huấn luyện tới khi hội tụ.
- CM2 trượt: thêm epoch không cứu được bản đã công bố; chỗ chữa là chuẩn hóa readout của tháng 11, không phải thời gian huấn luyện.
- CM4 trượt: chỉ thêm epoch cũng gỡ được chuyện xếp ngược trong dòng.
- CM5 trượt: lập luận "đơn vị chết không sống lại" của tháng 11 không đứng khi huấn luyện lâu hơn.

## Không được nói

- Một hạt, một split. Không chọn hạt.
- Phiên bản torch khác lần gốc; so với lần gốc phải đọc qua checkpoint 200 epoch của chính lần chạy này.
