# Chốt trước, đợt AD: tập gene G3 dưới cách chia theo thời kỳ (08/12/2026)

## Chuyện gì đang treo

Điều treo số 5 trong `DEM_20261208_VI.md`: tập gene G3 chưa chạy dưới cách chia theo thời kỳ.
Đợt Q đã chạy GCN, nhưng GCN hóa ra là một bộ phân lớp hằng ở ba thuốc (xác suất cao nhất 0,067
ở AXO và 0,152 ở FOX trên cả 234 bộ gen), nên nó không nói được gì về chỗ đặt ngưỡng. G3 thì
khác: trên validation nó đạt AP từ 0,830 tới 1,000 và F1 ở ngưỡng 0,5 từ 0,72 tới 1,00, xác suất
lên tới 1,0, nên nó **có** vượt 0,5 và **có** một ngưỡng để nói chuyện.

Nếu dấu hiệu của đợt Y (gọi kháng đúng theo tỉ lệ được huấn luyện, nên hụt ở thời kỳ cũ) xuất
hiện lại trong một họ mô hình hoàn toàn khác, thì nó không phải tật của hồi quy logistic.

## Định nghĩa, chốt trước khi chạy

- **Nhãn** lấy từ `data/gr1_gcn/graphs.npz`, đúng của G3 và GCN, 1.167 bộ gen, năm thuốc
  AMP, AUG, AXO, CHL, FOX, không có ô trống. **Lưu ý đã biết từ đợt Q:** bảng này gộp lớp trung
  gian vào kháng ở AUG, CHL và FOX, khác mọi đợt khác đêm nay. Giữ nguyên để so được với bản
  công bố của G3, và mọi con số của đợt này dùng chung bảng ấy, kể cả luật tra gene.
- **Thang** G3 là `G3_wide_attn` trong `LADDER`: tập gene, chú ý, cộng đường rộng. Kiến trúc,
  optimizer, 200 epoch, weight decay 0,001 đều giữ nguyên của bản gốc, không sửa
  `code/gr1_geneset/run_ladder.py`. Thêm `G2_wide` làm mốc, vì đường rộng một mình gần hồi quy
  logistic nhất.
- **Chia theo thời kỳ**: tập kiểm là trọn một thời kỳ; thời kỳ kia chia 90 và 10 thành huấn
  luyện và validation, hạt 42. Chép đúng cách của `code/gr1_era/train_era.py`.
- **Chia ngẫu nhiên** là `data/gr1_gcn/splits.json` đã công bố: 816 huấn luyện, 117 validation,
  234 kiểm. Bản công bố của G3 **chưa bao giờ** được chấm trên 234 bộ gen kiểm, vì giao thức của
  nó chỉ chấm train và validation. Đợt này chấm, dùng chính các tệp `*_best.pt` đã lưu, không
  huấn luyện lại.
- **Từ vựng và embedding** dựng lại từ tập huấn luyện của từng nhánh, không dùng nhãn, đúng như
  bản gốc. Bộ nhớ đệm từ vựng ghi vào thư mục kết quả riêng của đợt, không chạm bản cũ.
- **Luật tra gene** là bản sửa 08/12, chấm trên đúng các ô ấy với đúng bảng nhãn ấy.
- **Gộp** = cộng ô trên năm thuốc rồi chia.

## Dự đoán, viết trước khi chạy

**AD1.** AP của G3 tụt khi vượt thời kỳ ít nhất bằng mức hồi quy logistic đã tụt, tức từ 0,042.
Tin chừng 60 phần trăm. *Mô hình to hơn thì chỗ riêng của thời kỳ nhiều hơn.*

**AD2.** G3 gọi kháng **hụt** ở thời kỳ cũ: tỉ lệ ô nó gọi kháng thấp hơn tỉ lệ kháng thật ở đó.
Tin chừng 80 phần trăm. Đây là dự đoán chính: nếu đúng, dấu hiệu của đợt Y không phải tật riêng
của hồi quy logistic.

**AD3.** Ngưỡng thần xóa được từ một nửa khoảng cách tỉ lệ bỏ sót của G3 giữa hai cách chia.
Tin chừng 70 phần trăm.

**AD4.** Ở ngưỡng 0,5, luật tra gene vẫn bỏ sót ít hơn G3 ở cả hai chiều thời kỳ.
Tin chừng 85 phần trăm.

**AD5.** G3 hơn G2_wide ở AP trên tập kiểm vượt thời kỳ không quá 0,02, tức đường tập gene cộng
chú ý không giúp được gì đáng kể khi phải đoán sang thời kỳ khác. Tin chừng 65 phần trăm.
*Bản gốc đã kết luận là parity với hồi quy logistic trên chia ngẫu nhiên; chốt trước rằng vượt
thời kỳ cũng thế.*

## Cái gì làm tôi sai

- Nếu AD2 trượt, tức G3 gọi kháng **thừa** ở thời kỳ cũ, thì chuyện hụt mức nền là riêng của
  hồi quy logistic, và cách nói của deck 60 phải hẹp lại thành "ở mô hình tuyến tính".
- Nếu AD4 trượt thì có một mô hình học vượt được luật tra gene ở thời kỳ cũ, và đó là tin lớn
  nhất của cả hai đêm; phải kiểm lại bằng một đường khác trước khi viết ra.
- Nếu AD1 trượt mạnh, tức G3 gần như không tụt AP, thì chỗ mất của hồi quy logistic là chuyện
  biểu diễn đặc trưng, không phải chuyện thời kỳ.
