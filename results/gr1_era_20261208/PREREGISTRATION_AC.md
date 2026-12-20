# Chốt trước, đợt AC: một phần tư còn lại của mức phạt thời kỳ (08/12/2026)

## Chuyện gì đang treo

Đợt Y đo được rằng 75 phần trăm mức phạt thời kỳ là chỗ đặt ngưỡng: cho một ngưỡng thần
(chọn trên chính tập kiểm, cho F1 cao nhất) thì khoảng cách tỉ lệ bỏ sót ở thời kỳ cũ tụt từ
0,1162 xuống 0,0291. Deck 60 gọi 0,0291 ấy là "phần thật còn lại, chưa giải thích được", và
`DEM_20261208_VI.md` ghi nó thành điều treo số 4.

Hôm nay đọc lại bảng của đợt P thì thấy một chỗ hở trong cách tôi so. Đợt P có bốn nhánh, trong
đó **nhánh cắt cỡ** cắt tập huấn luyện xuống đúng cỡ của thời kỳ kia nhưng vẫn lấy bộ gen từ cả
hai thời kỳ, để tách riêng phần tệ đi chỉ vì ít dữ liệu. Ở thời kỳ cũ, gộp bảy thuốc chính, nhánh
ngẫu nhiên đủ cỡ bỏ sót 0,1356 còn nhánh cắt cỡ bỏ sót 0,1792. Ít dữ liệu một mình đã đáng
**0,0436**.

Mà đợt Y lại đem ngưỡng thần của nhánh vượt thời kỳ (0,1550) so với ngưỡng thần của nhánh ngẫu
nhiên **đủ cỡ** (0,1259). Nhánh vượt thời kỳ huấn luyện trên 713 bộ gen; nhánh ngẫu nhiên huấn
luyện trên khoảng 933. Nếu ở ngưỡng thần, cỡ tập huấn luyện cũng đáng chừng 0,03 như ở ngưỡng 0,5,
thì phần dư 0,0291 không còn gì cả.

Nói gọn: **phần tư cuối có thể không phải thời kỳ, mà là ít dữ liệu, và lỗi là ở phép so của tôi.**

## Định nghĩa, chốt trước khi chạy

- **Thời kỳ cũ** = năm thu mẫu từ 2015 tới 2016 (454 bộ gen). **Thời kỳ mới** = 2017 tới 2022
  (713 bộ gen). Giữ nguyên của đợt P.
- **Đặc trưng** = 4.073 cột accessory trong dải 1 tới 99 phần trăm, `C.band(Xacc)`. Giữ nguyên.
- **Nhánh vượt thời kỳ**: huấn luyện trên toàn bộ bộ gen có nhãn của thời kỳ kia, kiểm trên thời
  kỳ này. Tiền định, không có hạt ngẫu nhiên.
- **Nhánh ngẫu nhiên đủ cỡ**: 5 lớp trên toàn bộ bộ gen có nhãn, mỗi bộ gen được dự đoán khi nó
  nằm trong lớp bị giữ lại. Tập huấn luyện khoảng 933 bộ gen.
- **Nhánh cắt cỡ**: 5 lớp trên các bộ gen của **thời kỳ kiểm**, và với mỗi lớp, tập huấn luyện là
  một mẫu ngẫu nhiên không lặp lấy từ cả hai thời kỳ, cỡ đúng bằng cỡ tập huấn luyện của nhánh
  vượt thời kỳ cho thuốc ấy. Chép đúng mã của đợt P, kể cả chỗ gán theo chỉ số bộ gen.
- **Ngưỡng thần**: quét mọi điểm cắt có thể trên chính tập kiểm, lấy điểm cho F1 cao nhất, rồi
  đọc tỉ lệ bỏ sót ở đó. Không phải một phương pháp, nó đọc đáp án; là chặn trên của giá trị mà
  chỗ cắt có thể mang lại.
- **Ngưỡng thật thà**: chia ô của tập kiểm làm hai nửa ngẫu nhiên, chọn ngưỡng cho F1 cao nhất
  trên nửa thứ nhất, rồi đọc tỉ lệ bỏ sót trên nửa thứ hai. Lặp 200 lần, lấy trung bình. Đây là
  thứ dùng được thật khi có vài chục nhãn của nơi triển khai.
- **Gộp** = cộng ô trên bảy thuốc chính rồi chia, không phải trung bình theo thuốc. Mọi con số
  đầu đề của đợt này là số gộp.
- **Ô kháng không có gene** = ô (bộ gen, thuốc) mà kiểu hình kháng nhưng luật tra gene bản sửa
  08/12 không gọi kháng. Đợt X đếm được 20 bộ gen như thế, 18 ở thời kỳ cũ, mang 42 trên 413 ô
  kháng của thời kỳ cũ, tức 10,2 phần trăm.
- **Hạt**: 10 hạt, từ 0 tới 9, cho mọi nhánh có ngẫu nhiên. Cùng dãy hạt của đợt S để so được.
- `random_state=0` cho mọi lần gọi `LogisticRegression`, vì liblinear không tiền định (đã cắn
  một lần ở đợt U với đợt Z).

## Dự đoán, viết trước khi chạy

**AC1.** Ở thời kỳ cũ, với ngưỡng thần, nhánh cắt cỡ bỏ sót nhiều hơn nhánh ngẫu nhiên đủ cỡ từ
0,015 trở lên. *Nghĩa là: cỡ tập huấn luyện có giá ngay cả khi chỗ cắt đã được cho không.*
Tin chừng 80 phần trăm: ở ngưỡng 0,5 nó đáng 0,0436, không có lý gì nó về không ở ngưỡng thần.

**AC2.** Ở thời kỳ cũ, khoảng cách giữa ngưỡng thần của nhánh vượt thời kỳ và ngưỡng thần của
nhánh **cắt cỡ** nhỏ hơn 0,015. *Nghĩa là: phần tư cuối là ít dữ liệu, không phải thời kỳ, và
điều treo số 4 phải gạch.* Tin chừng 55 phần trăm. Đây là dự đoán chính của đợt.

**AC3.** Khoảng 10 tới 90 phân vị của khoảng cách ấy trên 10 hạt có chứa số không.
Tin chừng 60 phần trăm.

**AC4.** Với L1 ở C bằng 1, khoảng cách tương ứng cũng nhỏ hơn 0,015. Tin chừng 70 phần trăm.

**AC5.** 12 ô mà ngưỡng thần của nhánh vượt thời kỳ bỏ sót thêm (so với nhánh ngẫu nhiên đủ cỡ)
giàu ô kháng không có gene gấp từ hai lần mức nền 10,2 phần trăm, tức từ 3 ô trong 12.
Tin chừng 50 phần trăm. Nếu đúng thì phần dư là các ca khó, không phải chuyện thời kỳ.

**AC6.** Với ngưỡng thật thà, khoảng cách ở thời kỳ cũ nằm giữa 0,00 và 0,06, tức dưới khoảng
cách 0,1162 ở ngưỡng 0,5 nhưng không nhất thiết bằng không. Tin chừng 65 phần trăm.

**AC7.** AP cũng thế: chỗ AP tụt từ nhánh ngẫu nhiên đủ cỡ xuống nhánh cắt cỡ chiếm từ một nửa
chỗ AP tụt xuống nhánh vượt thời kỳ (0,0418), tức từ 0,021. *Nghĩa là: ngay cả phần xếp hạng bị
mất cũng phần lớn là ít dữ liệu.* Tin chừng 55 phần trăm.

## Cái gì làm tôi sai

- Nếu AC1 trượt thì cỡ tập huấn luyện không có giá ở ngưỡng thần, và phần dư 0,0291 đúng là
  thời kỳ. Giữ điều treo số 4, viết rõ là đã thử và không gạch được.
- Nếu AC2 trượt mà AC1 đạt thì chỉ một phần của 0,0291 là cỡ dữ liệu; ghi đúng phần ấy bằng số,
  đừng làm tròn thành "hết".
- Nếu AC3 đạt mà AC2 trượt thì phần dư nhỏ hơn nhiễu đo của chính tôi; kết luận phải là "không
  đo được", không phải "bằng không".

## Ghi chú về chỗ tôi đã sai trước đây

Đợt P5 tôi chấm trượt giả thuyết mức nền bằng cách **đếm thuốc** (3 trên 7 thuốc chênh tỉ lệ
kháng từ 0,05), rồi chôn nó. Ba thuốc ấy là AMP, FIS, TET, mang 290 trên 413 ô kháng của thời kỳ
cũ. Đếm thuốc là sai đại lượng cho câu hỏi ấy. Đợt này mọi con số đầu đề đều là **ô gộp**, không
phải trung bình theo thuốc, đúng một phần vì chuyện đó.
