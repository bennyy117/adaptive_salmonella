# Chốt trước, đợt AJ: biết trước khi triển khai rằng mô hình sẽ sụp, mà không cần nhãn nào (08/12/2026)

## Chuyện gì đang treo

Đợt AG tìm ra chỗ nặng nhất của cả dự án: Anatum với tetracycline chạy 67,9 phần trăm kháng ở nửa
sớm (215 bộ gen, 2002 tới 2015) và 0,77 phần trăm ở nửa muộn (130 bộ gen, 128 trong đó của riêng
năm 2016). Huấn luyện trên lô một năm ấy thì mô hình gọi kháng **không bộ gen nào** và bỏ sót cả 146
ô; luật đọc cùng dữ liệu bỏ sót 4 ô.

Dự án đã nói đủ lần rằng luật hơn mô hình. Câu chưa ai hỏi là câu ngược lại: **có đoán trước được
không.** Người triển khai không có nhãn của nơi sẽ triển khai, nếu có thì họ đã không cần mô hình.
Nhưng họ **có** tập huấn luyện của chính họ, và tập ấy đã đủ để nhìn thấy lô 2016 kia: 1 ca kháng
trên 130 bộ gen. Nếu một dấu hiệu chỉ đọc tập huấn luyện mà báo được "chỗ này đừng tin mô hình" thì
nó dùng được thật, vì nó không đòi gì mà người dùng không có.

## Định nghĩa, chốt trước khi chạy

- **Ô** = cặp (serovar, chiều, thuốc) của đợt AG, đúng bộ 24 ô đã chấm được, đọc lại từ
  `ag_external_era.csv`. Thêm 14 ô nội bộ (7 thuốc, 2 chiều) của đợt AF làm nhánh đối chiếu.
- **Dấu hiệu, chỉ đọc tập huấn luyện, không nhãn nào của tập kiểm:**
  - `n_duong` = số ca kháng trong tập huấn luyện;
  - `ti_le_huan` = tỉ lệ kháng trong tập huấn luyện;
  - `so_nam` = số năm khác nhau trong tập huấn luyện;
  - `phan_nam_lon` = tỉ lệ bộ gen huấn luyện thuộc năm đông nhất.
- **Kết cục** = tỉ lệ bỏ sót của mô hình ở ngưỡng 0,5 trên tập kiểm của ô ấy.
- **Mô hình** = hồi quy logistic L2 C bằng 1 trên 30 cột họ gene, đúng như đợt AG, và L1 làm nhánh phụ.
- **Luật** = danh mục sửa 08/12.
- **Luật canh báo** = nếu `n_duong` dưới ngưỡng k thì dùng luật, không thì dùng mô hình. Quét
  k thuộc {5, 10, 20, 50}, báo cả bốn, và **chốt trước rằng k bằng 10 là con số em sẽ dẫn**, để
  không chọn k sau khi xem kết quả.
- **Gộp** = cộng số ô bỏ sót trên mọi ô rồi chia cho tổng số ca kháng, không lấy trung bình tỉ lệ.
- **Tương quan** = Spearman trên các ô, với khoảng bootstrap 2.000 lần.

## Dự đoán, viết trước khi chạy

**AJ1.** Trên 24 ô ngoài cohort, `n_duong` tương quan nghịch với tỉ lệ bỏ sót của mô hình, Spearman
từ âm 0,5 trở xuống. Tin chừng 70 phần trăm. *Đây là dự đoán chính: dấu hiệu có đọc được không.*

**AJ2.** Luật canh báo ở k bằng 10 gộp lại bỏ sót ít hơn "luôn dùng mô hình". Tin chừng 80 phần trăm.

**AJ3.** Nhưng luật canh báo ở k bằng 10 vẫn bỏ sót **nhiều hơn** "luôn dùng luật". Tin chừng 75
phần trăm. *Nếu đúng thì kết luận trung tâm của dự án không bị lung lay, và đóng góp của đợt này chỉ
là một lời cảnh báo, không phải một cách dùng mô hình.*

**AJ4.** `phan_nam_lon` không thêm gì ngoài `n_duong`: trong hồi quy tỉ lệ bỏ sót theo cả hai dấu
hiệu, hệ số của `phan_nam_lon` có khoảng chứa số không. Tin chừng 65 phần trăm. *Ô Anatum bị bắt
bằng `n_duong` một mình rồi, 1 trên 130.*

**AJ5.** Nội bộ, 14 ô của đợt AF không ô nào có `n_duong` dưới 10, nên luật canh báo không nổ lần
nào ở cohort nội bộ. Tin chừng 70 phần trăm. *Tức dấu hiệu này là cho triển khai sang serovar khác,
không phải cho phép chia thời kỳ nội bộ.*

**AJ6.** Trong 24 ô ngoài cohort có từ 2 ô mà `n_duong` dưới 10. Tin chừng 60 phần trăm. Nếu chỉ có
một ô thì cả đợt này chỉ mô tả đúng ô Anatum và em phải nói thế, không được gọi là một luật.

## Không được nói

- Một luật canh báo chấm trên cùng 24 ô đã dùng để tìm ra dấu hiệu thì **không** phải là phép kiểm
  độc lập. Em phải gọi nó là mô tả, và nói ra rằng muốn chắc thì phải có cohort thứ ba.
- `n_duong` thấp và bỏ sót cao có thể cùng do một nguyên nhân thứ ba là tỉ lệ kháng đổi; đợt này
  không tách được nhân quả, chỉ nói dấu hiệu đọc được hay không.
