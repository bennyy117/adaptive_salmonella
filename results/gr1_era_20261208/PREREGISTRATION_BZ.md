# Chốt trước, đợt BZ: GCN của GR1 có tín hiệu nào bên trong một dòng không (08/12/2026, đêm thứ mười bảy)

## Chuyện gì đang treo

Đợt BW: trên dữ liệu Salmonella, GCN của GR1 (diện tích ROC 0,758) kém một bảng tra dòng (0,872). Nếu nó chỉ là bộ
nhận dòng, thì **trong cùng một dòng** nó phải gần như tung đồng xu. Đợt này đo đúng điều đó.

## Những gì em đã biết trước khi chạy

- Các con số của đợt BW; bảng tra dòng theo định nghĩa cho cùng một điểm cho mọi bộ gen trong một cụm, nên diện tích
  ROC trong cụm của nó đúng bằng 0,5.
- Trên 234 bộ gen tập kiểm, ở mức cụm `k150` có 1.872 cặp kháng với nhạy cùng cụm qua năm thuốc; 84 trên 121 ô kháng
  nằm trong cụm có cả hai loại. Đó là đếm nhãn và cụm, chưa đụng điểm của mô hình nào.

## Định nghĩa, chốt trước khi chạy

- **Diện tích ROC trong cụm:** gộp năm thuốc, mọi cặp (bộ gen kháng, bộ gen nhạy) cùng cụm `k150` trong tập kiểm; tỉ
  phần cặp mà bộ gen kháng có điểm cao hơn, hòa tính một nửa.
- **Mô hình:** GCN (dự đoán đã công bố), năm con số đồ thị, L1 trên nút có định danh, L1 trên accessory, khớp lại đúng
  như đợt BW.
- **Phần phương sai do cụm:** với mỗi thuốc, eta bình phương của điểm GCN trên tập kiểm theo cụm `k150`, chỉ các cụm có
  ít nhất hai bộ gen kiểm; lấy trung bình năm thuốc.

## Dự đoán, viết trước khi chạy

**BZ1.** Diện tích ROC trong cụm của GCN **nhiều nhất 0,60**. Tin chừng 55 phần trăm.

**BZ2.** Của L1 trên accessory **ít nhất 0,85**. Tin chừng 85 phần trăm.

**BZ3.** Của L1 trên nút có định danh hơn của GCN **ít nhất 0,10**. Tin chừng 70 phần trăm.

**BZ4.** Cụm giải thích **ít nhất một nửa** phương sai điểm GCN. Tin chừng 55 phần trăm.

## Luật đọc kết quả, chốt trước

- BZ1 và BZ4 đạt: GCN của GR1 trên dữ liệu này là một bộ nhận dòng theo đúng nghĩa đen.
- BZ1 trượt: nó có tín hiệu trong dòng, và đợt BW nói quá khi gọi nó là bộ nhận dòng.

## Không được nói

- Các cặp trong cùng cụm không độc lập; đây là phép mô tả, không phải phép kiểm có giá trị p.
