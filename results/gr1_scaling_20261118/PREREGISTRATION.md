# Chốt trước: mở rộng cohort có đáng không, đo bằng đường cong

Viết ngày 18/11/2026, **trước khi có một dòng code mô hình nào** cho lượt chạy
này. Mọi con số về mô hình trong tệp này là **dự đoán của em viết trước khi
chạy**, không phải kết quả.

## 0. Vì sao làm cái này, và nó dám sai ở đâu

`results/gr1_gcn/lineage_20261116/SUMMARY_VI.md` mục 11 điểm 8 ghi: *việc đáng
làm nhất còn lại là mở rộng panel determinant trên nhiều bộ gen hơn và nhiều
serovar hơn.* Đó là **khuyến nghị của chính em**, và nó chưa từng được kiểm. Nó
là một phát biểu về **lợi tức của việc thu thêm dữ liệu**, nên có thể đo trực
tiếp bằng một đường cong học, trước khi anh bỏ công thu thêm dữ liệu thật.

Phép đo này có thể **bác bỏ chính khuyến nghị đó**. Nếu đường cong đã phẳng ở cỡ
dữ liệu hiện có thì câu đúng không còn là "thu thêm bộ gen" mà là "nút cổ chai
nằm ở catalog chú giải, không ở cohort", và em phải viết ra như vậy.

## 1. Cohort, và vì sao chạy trong cohort ngoài chứ không trộn

Chạy **hoàn toàn bên trong cohort ngoài**: 2.662 bộ gen có đủ cả ba bảng
determinant, nhãn, metadata, thuộc **8 serovar** không phải Typhimurium, lấy từ
BV BRC, determinant do **một pipeline duy nhất** (NDARO/AMRFinderPlus) gọi tên.

Không trộn 1.167 bộ gen Typhimurium nội bộ vào nhánh chính, dù làm vậy sẽ có 9
serovar và 3.829 bộ gen. Lý do: determinant nội bộ đến từ cột
`Resistance Determinants` của bảng mẫu NARMS, còn determinant ngoài đến từ NDARO.
Trộn vào thì **"serovar Typhimurium" sẽ bị lẫn với "pipeline chú giải khác"**, và
mọi chênh lệch đọc được không còn tách được hai nguyên nhân. Cohort ngoài một
pipeline là phép đo sạch; cohort nội bộ sẽ chỉ xuất hiện ở mục 6 như một phép thử
phụ, kèm đúng cảnh báo này.

Đặc trưng: **59 cột lớp determinant**, nhị phân 0/1, trung bình 2,44 cột dương
mỗi bộ gen. Không thêm pangenome, không thêm k mer, không thêm serovar làm đặc
trưng.

Số lượng, đã đọc **trước khi chạy** để chia fold cho đủ lực (đây là đọc nhãn để
xác định cỡ fold, không phải để chọn siêu tham số):

| serovar | n |
|---|---:|
| Newport, Enteritidis, Heidelberg, Kentucky, Infantis, Saintpaul, Anatum | 350 mỗi loại |
| Montevideo | 225 |

## 2. Giao thức: giữ lại một serovar

Fold = một serovar bị giữ lại hoàn toàn. Huấn luyện chỉ trên bộ gen của các
serovar khác. Đây là phép chia khắt khe nhất mà dữ liệu cho phép, và là phép chia
mà `SUMMARY_VI.md` kết luận Một đã chứng minh là cần thiết.

**Thuốc chính, 7 thuốc gene thu nhận:** AMP, AUG, AXO, CHL, FIS, FOX, TET, đúng
bộ 7 thuốc mà nhánh trình tự đã dùng.
**Thuốc phụ, 3 thuốc đột biến:** CIP, NAL, GEN, báo riêng, không gộp vào trung
bình chính.

**Quy tắc bỏ ô, chốt trước:** một ô (thuốc, serovar giữ lại) chỉ được tính khi
serovar đó có **ít nhất 10 ca kháng và ít nhất 10 ca nhạy** cho thuốc đó. AP
không có nghĩa khi không có ca dương, và 1 tới 8 ca dương thì khoảng tin cậy rộng
đến mức vô dụng. Theo quy tắc này, bộ 7 thuốc chính còn **39 ô**.

**Chỉ số chính: AP**, giống giao thức tháng 11. Kèm F1 ở ngưỡng 0,5 và VME
(tỉ lệ ca kháng bị gọi là nhạy), vì VME là lỗi nguy hiểm trên lâm sàng.

## 3. Hai nhánh, để tách "nhiều serovar hơn" khỏi "nhiều bộ gen hơn"

Hai thứ này đi cùng nhau trong tự nhiên nên phải cố tình tách ra.

**Nhánh A, đa dạng serovar ở ngân sách bộ gen cố định.** Giữ lại serovar S. Lấy
**đúng N = 700 bộ gen** huấn luyện, chia đều cho **K serovar cho** với
K thuộc {1, 2, 4, 7}. Lặp **5 lần** với hạt giống khác nhau, mỗi lần bốc lại tổ
hợp serovar cho và bốc lại bộ gen. Nếu đa dạng có giá trị thì AP tăng theo K dù N
không đổi.

**Nhánh B, số bộ gen ở đa dạng cố định.** Giữ lại serovar S. Dùng cả 7 serovar
cho, lấy N thuộc {175, 350, 700, 1400, tất cả} bộ gen, chia đều các serovar cho,
lặp **5 lần**. Đây là đường cong bão hoà theo cỡ dữ liệu.

**Ba mốc tham chiếu chạy cùng:**
1. **Luật tra catalog, không huấn luyện gì.** Với mỗi thuốc, lấy họ determinant
   nhân quả đã biết của thuốc đó, dự đoán kháng khi có mặt ít nhất một họ. Đường
   này **phẳng theo thiết kế**, vì nó không học. Nó là mốc quan trọng nhất: nếu
   đường cong học không bao giờ với tới nó thì trục "thêm dữ liệu" là trục sai.
2. **Chứng âm theo tỉ lệ nền:** dự đoán hằng số, AP bằng tỉ lệ kháng của fold.
3. **Trần trong serovar:** CV 5 lần bên trong chính serovar bị giữ lại, cùng mô
   hình, để biết phần mất đi do ra ngoài serovar là bao nhiêu.

Mô hình: hồi quy logistic trên 59 cột nhị phân, `C = 1`, `max_iter = 2000`,
`class_weight` để mặc định. **Không quét siêu tham số**, đúng quy ước của dự án,
vì quét trên fold giữ lại là đúng cái lỗi mà bổ sung A4 đã bắt được.

## 4. Dự đoán của em, viết trước khi chạy

**P1. Nhánh B bão hoà sớm.** Trung bình AP trên 39 ô ở N = 700 cách trung bình ở
N = tất cả **dưới 0,02**. Nghĩa là thu thêm bộ gen trong cùng tập serovar không
đáng.

**P2. Đa dạng đáng giá hơn số lượng.** Ở cùng N = 700, AP ở K = 7 cao hơn AP ở
K = 1 **ít nhất 0,05**.

**P3. Luật tra catalog thắng mô hình học ở FOX và AMP, thua ở FIS.** FOX và AMP
do gene thu nhận có tên rõ, luật gần như hoàn hảo và bất biến theo dòng; FIS là
lỗ hổng phát hiện sul đã chốt ở `NEWGAP_DARKMATTER.md`, nên luật phải thua.

**P4. Mất mát khi ra ngoài serovar là nhỏ cho thuốc gene thu nhận.** Trần trong
serovar trừ AP ngoài serovar **dưới 0,10** trung bình trên 7 thuốc chính.

## 5. Quy tắc kết luận, chốt trước, có thể bác bỏ

- **P1 đúng** thì phải viết: *khuyến nghị "thu thêm bộ gen" của chính em bị bác
  bỏ ở phần số lượng.* Không được giữ nguyên câu cũ trong `SUMMARY_VI.md`; phải
  thêm đính chính trỏ sang tệp này.
- **P1 đúng và P2 sai** thì cả khuyến nghị bị bác bỏ, và câu đúng trở thành *nút
  cổ chai là catalog chú giải, không phải cohort*. Đây là kết cục em cho là có
  thể xảy ra và sẽ không che.
- **P2 đúng** thì khuyến nghị sống, nhưng chỉ ở dạng hẹp: *thu thêm serovar, đừng
  thu thêm bộ gen của serovar đã có.*
- Mốc 1 thắng mọi điểm của đường cong ở một thuốc nào đó thì với thuốc đó phải
  viết *mô hình học không có lý do tồn tại*, bất kể đường cong có dốc lên hay
  không.
- Mọi chênh lệch chỉ được gọi là thật khi **khoảng tin cậy bootstrap 1.000 lần
  của phần chênh ghép cặp loại trừ 0**, và khi so nhiều thuốc thì **hiệu chỉnh
  Holm** trên 7 thuốc chính.

## 6. Phép thử phụ, cohort nội bộ làm serovar thứ 9

Sau khi nhánh chính xong, chạy thêm một lượt: thêm 1.167 bộ gen Typhimurium nội
bộ vào tập cho, với đặc trưng đã ánh xạ về cùng 59 lớp. Ánh xạ allele sang lớp
chỉ dựa vào **tên**, viết xong và đóng băng trước khi chạy, ghi ở
`ALLELE_TO_CLASS.md`. Mọi con số của mục này **phải đi kèm cảnh báo** rằng
Typhimurium ở đây lẫn với một pipeline chú giải khác, nên nó không phải phép đo
về serovar.

## 7. Những gì lượt này KHÔNG làm

Không thay thế kết quả chính ở `geneset_20261115/`. Không sửa deck, không sửa
luận văn. Không mở test nội bộ lần nào. Không huấn luyện mô hình đồ thị. Không
dùng serovar làm đặc trưng. Không chọn siêu tham số.

---

## 8. Bổ sung 1, viết trước khi chạy mô hình lần nào

Sau khi viết mục 1 tới 7 và **trước khi khớp một mô hình nào**, em tìm lại repo
và thấy dự án đã có sẵn một từ vựng cơ chế dùng chung, viết từ tháng 9:
`code/seqgraph_pipeline/canon.py`, hàm `canon` và `to_family_matrix`, cộng bảng
luật `FAM_DRUG`. Từ vựng đó **đóng băng từ trước lượt chạy này**, nên dùng lại
không phải là chọn đặc trưng theo kết quả.

Đổi hai chỗ, lý do ghi kèm:

1. **Không gian đặc trưng chính đổi sang không gian họ của `canon.py`** thay vì
   59 cột lớp thô. Lý do: mốc luật tra catalog `FAM_DRUG` được định nghĩa trên
   đúng không gian họ đó, nên chỉ trong không gian này mô hình học và luật mới
   nhìn cùng một lượng thông tin; so ở hai không gian khác nhau thì chênh lệch
   lẫn với việc ai được cấp nhiều cột hơn. Và đây cũng là không gian duy nhất mà
   cohort nội bộ ở mục 6 ghép vào được.
2. **59 cột lớp thô trở thành phép thử độ bền**, chạy lại toàn bộ nhánh A và
   nhánh B trên không gian thô và báo riêng. Nếu hai không gian cho hai kết luận
   khác nhau về P1 hoặc P2 thì kết luận phải là *chưa chứng minh được*, không
   được chọn không gian nào cho ra câu dễ nghe hơn.

Mục 6 nhờ vậy dùng luôn ánh xạ của `canon.py` thay vì một ánh xạ mới, nên
`ALLELE_TO_CLASS.md` ở mục 6 không cần viết nữa; thay vào đó phải kiểm và báo
cáo xem `canon` phủ được bao nhiêu phần trong 71 allele nội bộ và 59 lớp ngoài.

## 9. Bổ sung 2, viết trước khi chạy mô hình lần nào

Kiểm sức chứa của dữ liệu trước khi chạy: serovar lớn nhất chỉ có **350 bộ gen**,
Montevideo có 225. Nên **ngân sách N = 700 của nhánh A là bất khả thi ở K = 1**,
vì không serovar nào có 700 bộ gen.

Sửa: **nhánh A dùng ngân sách N = 200**, K vẫn thuộc {1, 2, 4, 7}, mỗi serovar cho
góp N/K bộ gen lấy ngẫu nhiên không lặp. Nhánh B không đổi. Ghi rõ rằng N = 200
là một ngân sách nhỏ, nên nhánh A chỉ đo được *độ dốc theo đa dạng ở vùng dữ liệu
ít*, và nếu nhánh A cho chênh lệch nhỏ thì phải nói kèm giới hạn lực này chứ
không được đọc thành "đa dạng vô dụng".
