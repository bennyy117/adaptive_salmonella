# Chốt trước, đợt CY: mô hình bỏ sót đúng những bộ gen mà luật bỏ sót không (09/12/2026, đêm thứ hai mươi hai)

## Chuyện gì đang treo

Đợt CQ đo rằng ở đúng ngân sách gọi kháng của luật, mô hình CL bỏ sót chừng 5 trên 103 ca kháng, **đúng bằng** con số của bảng tra. Hai con số bằng nhau
không có nghĩa là hai phương pháp sai ở cùng chỗ. Nếu cùng bộ bộ gen thì mô hình chỉ là một bản dựng lại của luật. Nếu khác bộ thì hai bên bù nhau và một
phép gộp có thể bắt được nhiều hơn cả hai.

## Những gì em đã biết trước khi chạy

- Ngân sách, nhãn và cách đếm bỏ sót của đợt CQ; con số gộp: luật bỏ sót 5, CL bỏ sót chừng 5, bản chuẩn hóa readout 15 tới 16, GCN đã công bố 59.
- Em **chưa** xem bộ bộ gen nào bị bỏ sót ở bên nào.

## Định nghĩa, chốt trước khi chạy

- Với từng thuốc trong AMP, AUG, AXO, CHL, FOX, trên 234 bộ gen tập kiểm có nhãn: tập luật gọi L là `rule_pred` với danh mục đã sửa, đúng như `part_cq.py`;
  k bằng cỡ của L. Tập mô hình gọi M là k bộ gen điểm cao nhất, **đồng điểm phá bằng khóa bộ gen tăng dần** (luật chốt trước, để M xác định).
- Mô hình xét: GCN đã công bố, CF (định danh), CL (định danh cộng họ gene), CX (chỉ họ gene, hạt 42).
- Đo: tỉ lệ chồng gộp qua năm thuốc |L giao M| chia tổng k; tập bỏ sót R trừ L và R trừ M; số ca cả hai cùng bỏ sót; cỡ của hợp L hợp M và số bỏ sót của nó.

## Dự đoán, viết trước khi chạy

**CY1.** Với CL, tỉ lệ chồng gộp **ít nhất 0,90**. Tin chừng 60 phần trăm.

**CY2.** Tập bỏ sót của CL và của luật **không trùng khớp hoàn toàn**, tức có ít nhất một bộ gen chỉ một bên bỏ sót. Tin chừng 70 phần trăm.

**CY3.** Trong 5 ca luật bỏ sót, CL cũng bỏ sót **ít nhất 3**. Tin chừng 60 phần trăm.

**CY4.** Hợp hai bên bắt được **ít nhất một** ca luật bỏ sót, với giá **nhiều nhất 20** lần gọi thêm gộp qua năm thuốc. Tin chừng 45 phần trăm.

**CY5.** Với GCN đã công bố (bản sụp), tỉ lệ chồng gộp **dưới 0,50**. Tin chừng 75 phần trăm.

## Luật đọc kết quả, chốt trước

- CY1 đạt và CY2 trượt: nói thẳng rằng CL là một bản dựng lại của bảng tra trên tập kiểm này, và báo cáo không được trình nó như một đường độc lập.
- CY2 và CY4 đạt: có chỗ cho một phép gộp, và phải ghi giá bằng số lần gọi thêm, không nói "gộp thì tốt hơn" trần.
- CY4 trượt: nói rằng trên dữ liệu này không tìm được chỗ bù nhau đáng giá.

## Không được nói

- Năm ca bỏ sót là số nhỏ; mọi câu về "bù nhau" phải kèm con số tuyệt đối, không nói theo phần trăm.
