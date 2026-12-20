# Chốt trước đợt W, viết sau T và U, trước khi đo W

## Vì sao

Ba giả thuyết đã chết (mức nền P5, nhớ dòng R, dấu phai T), và không cái nào giải thích được thứ
lạ nhất của đợt P: **hiệu ứng chỉ chạy một chiều**. 454 bộ gen thời kỳ cũ dạy được về thời kỳ mới
(khoảng cách +0,006, cắt qua 0), còn 713 bộ gen thời kỳ mới không dạy được về thời kỳ cũ (+0,115).
Một giả thuyết đối xứng không thể giải thích một hiện tượng bất đối xứng.

Giả thuyết thứ tư, **phủ sóng**: đợt cũ nằm **xa** đám mây của đợt mới trong không gian accessory
hơn là ngược lại. Nếu đúng thì mọi mô hình huấn luyện ở thời kỳ mới đều phải ngoại suy khi gặp thời
kỳ cũ, còn chiều kia thì chỉ nội suy. Việc này khác với "nhớ dòng" của đợt R: R hỏi **nhãn kháng**
có đổi theo dòng không, W hỏi **bản thân bộ gen** có gần một điểm huấn luyện nào không, bất kể nhãn.

## Đã biết trước khi viết

- 454 bộ gen thời kỳ cũ, 713 thời kỳ mới; 4.073 cột accessory trong dải 1 tới 99 phần trăm; 30 cột
  họ gene.
- Mô hình chỉ dùng danh tính dòng bỏ sót hơn một nửa số ca kháng (R1), nên dòng không phải lời đáp.
- CHƯA tính bất kỳ khoảng cách nào giữa các bộ gen trong đợt này.

## Định nghĩa

Khoảng cách Jaccard trên các cột nhị phân. `d_tới_mới(g)` của một bộ gen cũ là khoảng cách tới bộ
gen **mới** gần nhất; `d_tới_cũ(g)` của một bộ gen mới là khoảng cách tới bộ gen **cũ** gần nhất.
Hai đại lượng này dùng đúng cùng một ma trận khoảng cách, chỉ đọc theo hai chiều.

## Dự đoán

- **W1.** Trung vị `d_tới_mới` của 454 bộ gen cũ **lớn hơn ít nhất 20 phần trăm** trung vị
  `d_tới_cũ` của 713 bộ gen mới, trên cột accessory. Tin vừa.
- **W2.** Trong các bộ gen kháng của thời kỳ cũ, nhóm bị mô hình vượt thời kỳ **bỏ sót** có trung vị
  `d_tới_mới` lớn hơn nhóm **bắt được** ít nhất 20 phần trăm. Tin vừa.
- **W3.** Một mô hình 1 láng giềng gần nhất cũng cho đúng hình bất đối xứng ấy: bỏ sót khi huấn
  luyện ở thời kỳ mới và kiểm trên thời kỳ cũ **lớn hơn** bỏ sót theo chiều ngược lại. Nếu đạt thì
  đây là chuyện phủ sóng của dữ liệu, không phải chuyện riêng của hồi quy logistic. Tin vừa.
- **W4.** Trên 30 cột họ gene, chênh lệch của W1 **dưới 20 phần trăm**. Tức không gian ít chiều thì
  bộ gen nào cũng có láng giềng gần, nên mô hình họ gene không phải ngoại suy. Tin vừa.

Nếu W1, W2, W3 cùng đạt và W4 cũng đạt thì đây là lời đáp cho cả mức phạt lẫn tính một chiều của nó.

## Không được nói

- Jaccard trên cột accessory là một lựa chọn; phải báo kèm một thước đo thứ hai (cosine) để biết
  kết luận có phụ thuộc thước đo không.
- Khoảng cách tới láng giềng gần nhất phụ thuộc **cỡ tập**: tập 713 bộ gen tất nhiên cho láng giềng
  gần hơn tập 454. Bắt buộc phải có đối chứng cắt cỡ: lấy ngẫu nhiên 454 bộ gen mới rồi tính lại,
  lặp 20 lần. Không có đối chứng này thì W1 vô nghĩa.
