# Chốt trước, đợt CV: GCN có họ gene làm nút (CL) dựa vào gene nào (08/12/2026, viết ở đêm thứ hai mươi, chạy ở đêm thứ hai mươi mốt)

## Chuyện gì đang treo

Lần chạy CL thêm 30 họ gene kháng làm nút có định danh vào đồ thị của GCN của GR1. Nếu nó tốt lên thì phải hỏi nó tốt lên **vì đúng gene** (gene có cơ chế
cho thuốc ấy) hay vì gene đi kèm trên cùng plasmid. Cách hỏi: bỏ từng nút họ gene khỏi đồ thị tập kiểm rồi xem diện tích ROC tụt bao nhiêu.

## Những gì em đã biết trước khi chạy

- CL hạt 42 không lưu mô hình, nên đợt này dùng các mô hình CL **hạt 7** của đợt CP (chạy với `--save-model`). Em chưa thấy kết quả nào của hạt 7.
- Kết quả hạt 42 em đã thấy khi viết tệp này: CL AMP 0,987. Đợt CC: 64 trên 68 ca trung gian AUG mang `blaCARB`; `blaCMY` có ở 66 ca kháng AUG.
- Nhãn của GCN gộp trung gian vào kháng ở AUG, CHL, FOX.

## Định nghĩa, chốt trước khi chạy

- Với mỗi thuốc, mô hình CL hạt 7 tốt nhất theo BCE validation. **Mức quan trọng của họ f** = diện tích ROC trên 234 bộ gen tập kiểm khi đồ thị đủ, trừ
  diện tích ROC khi bỏ nút của họ f khỏi mọi đồ thị tập kiểm (mọi thứ khác giữ nguyên). Họ không có trong tập kiểm thì mức quan trọng là 0. Hòa ở hạng
  nhất thì tính cả hai.
- **Bỏ hết họ gene:** bỏ cả 30 nút họ gene khỏi mọi đồ thị tập kiểm.

## Dự đoán, viết trước khi chạy

**CV1.** Ở AXO và ở FOX, họ quan trọng nhất là `blaCMY`. Tin chừng 85 phần trăm.

**CV2.** Ở CHL, họ quan trọng nhất là `floR`. Tin chừng 75 phần trăm.

**CV3.** Ở AMP, họ quan trọng nhất là một trong `blaTEM`, `blaCARB`, `blaCMY`. Tin chừng 85 phần trăm.

**CV4.** Bỏ hết họ gene làm trung bình diện tích ROC năm thuốc tụt **ít nhất 0,05**. Tin chừng 80 phần trăm.

**CV5.** Ở AUG, `blaCARB` nằm trong hai họ quan trọng nhất. Tin chừng 60 phần trăm.

## Luật đọc kết quả, chốt trước

- CV1 tới CV3 đạt: CL dựa vào đúng gene cơ chế, không phải gene đi kèm.
- Một trong số ấy trượt vì một gene không có cơ chế cho thuốc ấy đứng đầu: báo gene ấy, và nói CL học cả đường tắt đồng mang.
- CV4 trượt: phần lớn sức của CL không nằm ở nút họ gene, và phải đọc lại đợt CO.

## Không được nói

- Bỏ một nút lúc thử khác với huấn luyện không có nút ấy; đây là độ nhạy của một mô hình đã học, không phải đóng góp nhân quả của gene.
- Một hạt (7), một split.
