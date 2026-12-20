# Chốt trước, đợt CD: chỗ GCN của GR1 xếp ngược trong dòng có lặp lại ở các lần chạy vượt thời kỳ không (08/12/2026, đêm thứ mười tám)

## Chuyện gì đang treo

Đợt BZ thấy trên 234 bộ gen tập kiểm đã công bố, diện tích ROC trong cùng cụm dòng của GCN của GR1 là 0,397: nó xếp ngược. Đó là
một lần chạy, một tập kiểm. Đợt Q đã chạy lại GCN theo hai chiều thời kỳ, mỗi bộ gen được chấm bởi mô hình học trên thời kỳ kia,
nên có điểm cho cả 1.167 bộ gen từ hai mô hình khác.

## Những gì em đã biết trước khi chạy

- Đợt BZ: 0,397 ở cụm `k150`; cụm giải thích 60 phần trăm phương sai điểm.
- Đợt Q: diện tích ROC vượt thời kỳ trung bình 0,727 và 0,708.
- Em **chưa** tính diện tích ROC trong cụm cho các lần chạy vượt thời kỳ.

## Định nghĩa, chốt trước khi chạy

- Điểm của GCN vượt thời kỳ (`gcn_train_*`), nhãn của GCN trong chính tệp ấy, năm thuốc.
- **Diện tích ROC trong cụm:** chỉ các cặp (kháng, nhạy) cùng cụm `k150` **và cùng thời kỳ kiểm** (hai thời kỳ do hai mô hình chấm).
- **Bảng tra dòng vượt thời kỳ:** điểm của một bộ gen là tỉ lệ kháng của cụm `k150` của nó trên thời kỳ kia, kéo về tỉ lệ chung bằng
  một quan sát giả; cụm không có ở thời kỳ kia lấy tỉ lệ chung.

## Dự đoán, viết trước khi chạy

**CD1.** Diện tích ROC trong cụm của GCN vượt thời kỳ **nhiều nhất 0,50**. Tin chừng 65 phần trăm.

**CD2.** Bảng tra dòng vượt thời kỳ có diện tích ROC toàn bộ **thấp hơn** GCN vượt thời kỳ ở **ít nhất 3 trên 5** thuốc. Tin chừng 50
phần trăm.

## Luật đọc kết quả, chốt trước

- CD1 đạt: chỗ xếp ngược trong dòng là tính chất của mô hình trên dữ liệu này, không phải của một lần chạy.
- CD2 đạt: nhận dòng không mang sang được qua thời kỳ, nên trên chiều thời gian GCN có cái mà bảng tra dòng không có.

## Không được nói

- Mỗi thuốc mỗi chiều một lần chạy GCN.
