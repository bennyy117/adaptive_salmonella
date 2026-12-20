# Giai đoạn 2: đánh giá theo dòng phát sinh loài, và vì sao nhánh đồ thị mù

Chạy đêm 16/11 và đêm 17/11/2026 theo `PLAN.md` chốt trước, kèm mười bổ sung A1
tới A7 và A9 tới A16, mỗi bổ sung viết **trước** lượt chạy tương ứng, cộng ghi chú
A8 và audit A13. Kết quả chính đã công bố ở `../geneset_20261115/` **không bị
thay thế**; đây là một giao thức đánh giá khác, báo cáo riêng.

---

## 1. Mười sáu kết luận

**Một. Phép chia ngẫu nhiên trên cohort này rò rỉ rất nặng.** Một mô hình chỉ
biết bộ gen thuộc dòng nào, **không có một cột gene nào**, đạt AP trung bình
**0,5690** dưới phép chia ngẫu nhiên và nhận đúng **306 trên 606** ca kháng.
Dưới phép chia theo dòng nó sụp về AP 0,0664 và **0 ca**. Khoảng cách 0,5026 đó
là phần kết quả mà một phép chia ngẫu nhiên cho không.

**Hai. Nhưng các mô hình dựa trên gene thì không sống nhờ phần cho không đó.**
Hồi quy logistic trên đủ 18.125 cột chỉ mất **0,0183 AP** khi dòng kiểm thử chưa
từng xuất hiện (0,9242 xuống 0,9059). Kiến trúc tập gene mất 0,0292. Nghĩa là
**các con số đã công bố về cơ bản vẫn đứng vững** khi đổi sang đánh giá theo
dòng. Đây là tin tốt cho toàn bộ dự án và cho cả bài báo gốc.

**Ba. Kiến trúc mới vẫn không vượt mốc tuyến tính, kể cả dưới phép chia theo
dòng.** Trên `L150v`, AP trung bình của nó là 0,8676 so với 0,8975 của hồi quy
logistic huấn luyện trên đúng cùng dữ liệu. Kiểm định ghép cặp: kém có ý nghĩa ở
AMP sau Holm (p 0,0468), còn lại không khác biệt. **Không thuốc nào nó hơn có ý
nghĩa.** Theo quy tắc 2 của kế hoạch, phải gọi đây là parity, và theo quy tắc 1,
**không được nói kiến trúc này bền vững với dòng hơn mô hình tuyến tính**, vì
thực tế ngược lại.

**Bốn. Tìm ra lý do cơ chế khiến nhánh đồ thị protein là null.** Những gene thật
sự quyết định kháng thuốc trong cohort này **không một gene nào** nằm trong 812
cột mà nhánh đồ thị nhìn thấy. Chúng là gene thu nhận trên plasmid, còn STRING
chỉ có bộ protein tham chiếu nhiễm sắc thể. Chi tiết ở mục 5.

**Năm. Chuyện cắt bớt cột gene: đã tự bác bỏ, và đây là bản đúng.** Quét `k`
rồi lấy `k` tốt nhất cho +0,0263 AP, nhưng `k` đó được chọn **sau khi đã xem cả
đường cong**. Bổ sung A4 buộc chọn `k` bằng một phép chia thứ hai bên trong dữ
liệu huấn luyện, fold giữ lại không tham gia vào bất cứ bước nào. Khi đó phần
cải thiện **mất hẳn**: chênh trung bình **−0,0092 AP**, không thuốc nào có
khoảng tin cậy loại trừ 0 theo chiều có lợi. **Con số +0,0263 là lạc quan, con
số −0,0092 là con số trung thực.** Phần còn đứng lại của A2 là chuyện khác và
vẫn vững: **AXO và FOX là bài toán một cơ chế**, chỉ 5 cột đã đạt AP 0,924. Chi
tiết ở mục 7c và 7d.

**Sáu, và đây là kết quả mạnh nhất của đêm nay.** Đọc trọng số mô hình tuyến tính
cho ra một nguyên tố di động có mặt ở 65 bộ gen, mang nó thì kháng cả bốn beta
lactam không trừ mẫu nào. Em chốt giả thuyết cơ chế kèm ngưỡng số vào văn bản
**trước khi nhìn nhãn**, rồi kiểm trên **2.662 bộ gen thuộc 8 serovar khác**.
Kết quả: **10 trên 11 kiểm tra đạt**, và riêng cefoxitin thì một determinant duy
nhất, không huấn luyện gì, cho **precision 0,9890 và recall 0,9890**. Chi tiết ở
mục 7b.

**Bảy. Việc gộp cột Roary đã đo xong, và nó nhỏ.** Đêm 16/11 báo cáo này gọi việc
gộp cột là việc đáng làm nhất còn lại. Bổ sung A6 đo mức trần của nó bằng cách
dùng chú giải allele để gộp: được **+0,0053 AP**, cả 5 trên 5 thuốc có khoảng tin
cậy loại trừ 0, nên phân mảnh thật sự có gây thiệt hại. Nhưng 0,0053 là nhỏ so
với 0,0183 của thiệt hại do chia theo dòng và 0,0500 của khoảng cách ở kết luận
Tám. Và cách gộp **không cần chú giải** (phân cụm PPMI) lấy lại được đúng
**0,0000**, trong khi đối chứng ngẫu nhiên nằm ở −0,0016. Lý do: đồng xuất hiện
không phân biệt được "cùng một gene bị xé" với "cùng một nguyên tố di động". Chi
tiết ở mục 7f.

**Tám, và đây là kết quả mạnh nhất của đêm 17/11.** Một panel **71 allele có tên**
đánh bại cả 18.125 cột pangenome dưới phép chia theo dòng: AP trung bình hơn
**+0,0500**, khoảng tin cậy loại trừ 0 ở AMP, AUG và CHL. Và nhồi pangenome vào
cùng panel thì **xấu đi 0,0400 AP**, không phải tốt lên. Nghĩa là trên cohort này
ma trận gene phụ **không thêm được gì đo được** so với việc phát hiện determinant
từ trình tự. Kèm cảnh báo bắt buộc: panel là một **đầu vào khác và tốt hơn**, nó
không chứng minh "mô hình đơn giản thắng mô hình phức tạp trên cùng dữ liệu". Chi
tiết ở mục 7g. Bổ sung A16 kiểm lại kết luận này ở **mức phân cụm mịn hơn**
(`L300`) và ở **hạt giống khác** cho phép chia trong: C1 vẫn dương ở cả sáu ô điều
kiện, C2 vẫn không dương ở cả sáu. Ở `L300` khoảng cách còn **nở ra tới +0,0866**,
trái với dự đoán tôi đã viết trước khi chạy, và lý do đo được: **panel gần như
miễn nhiễm với phép chia theo dòng** (thiệt hại −0,0036 ở K150 và +0,0006 ở K300)
còn pangenome trả giá **gần gấp đôi** khi phân cụm mịn hơn (+0,0211 lên +0,0426).
Chi tiết ở mục 7p.

**Chín. Bài báo gốc đã chú giải sẵn hai trong năm cột cassette, và không ai đọc.**
Bảng S3 trong phụ lục của chính bài báo ghi `FKE51_24750` là "C class beta
lactamase CMY-2" và `EEK86_04735` là "IS1380 like element ISEc9 family
transposase". Bốn trên bốn cột có tên gene khớp với phép đo chiều chứa của A5, qua
hai con đường độc lập. Transposase ISEc9 là lời giải cho chuyện không bộ gen nào
mang lẻ một cột. Chi tiết ở mục 7h, và một đính chính về việc bài báo không công
bố accuracy ở `../CORRECTION_20261117.md`.

**Mười. Và kết luận Tám đã chịu được một phép tấn công tôi tự nhắm vào nó.** Phép
so ở kết luận Tám nối 71 cột panel với 18.125 cột rồi dùng một hệ số phạt duy
nhất, nên nó có thể chỉ là một hiện tượng chuẩn hoá. Bổ sung A9 cho pangenome ba
cơ hội công bằng hơn: xếp tầng hai mô hình riêng, nối cột với `C` được chọn tử tế
kèm đối chứng panel cũng được chọn `C`, và panel cộng vài cột thô tốt nhất. **Cả
ba đều trượt** trên `L150v`: −0,0155, −0,0576 và −0,0037, không thuốc nào có lợi
có ý nghĩa. Thêm một điều khép vòng với kết luận Một: phần duy nhất mà pangenome
thêm được vào panel **chỉ xuất hiện dưới phép chia ngẫu nhiên** và biến mất dưới
phép chia theo dòng, tức nó là thông tin về **dòng**, không phải về cơ chế. Chi
tiết ở mục 7i.

**Mười một. Lỗi còn lại của panel đã được mổ ra, và nó không phải cơ chế bị bỏ
sót.** Panel sai 77 ca bỏ sót và 10 ca báo nhầm trên `L150v`. Ba điều giải thích
gần hết: **một,** 26 trong 87 bộ gen sai **không mang allele nào** nên panel không
có gì để nhìn; **hai,** phép kiểm dược lý chốt trước đạt, không một bộ gen nào
trong 118 bộ nhạy ceftriaxone mà mang `bla` lại mang cephalosporinase, nên quy tắc
thô sụp ở AXO và FOX vì nó cố ý thô chứ không vì thiếu dữ liệu; **ba,** một phép
sàng lọc Fisher trên hơn 6.000 cột Roary, có hiệu chỉnh FDR và đối chứng âm sạch,
cho **0 hit**: pangenome **không** chứa một cột đơn lẻ nào giải thích những ca
kháng không có determinant, dù cỡ nhóm chỉ 12 và 14 nên lực kiểm định gần như bằng
không. Trong mục này tôi cũng hình thành một cách đọc rồi **tự bác bỏ nó trong
cùng một lượt**: ca bỏ sót tập trung ở fold giữ dòng mang `blaCARB-2`, nhưng fold
đó có AP 0,9945, nên đó là chuyện **ngưỡng** chứ không phải chuyện không học được.
Chi tiết ở mục 7j.

**Mười hai. Và 77 ca bỏ sót đó không chữa được bằng ngưỡng.** Mục 7j nói lỗi còn
lại là lỗi điểm làm việc, nên A11 thử bốn dụng cụ tiêu chuẩn: ngưỡng bằng tỉ lệ
dương của train, ngưỡng dò trên tập chọn, hiệu chuẩn Platt, hiệu chuẩn đẳng hướng.
Chỉ số chính là **số ca kháng thật bắt được**, không phải AP. **Không cách nào
đạt** quy tắc 43 đã chốt. Hạ ngưỡng xuống tỉ lệ dương bắt thêm 42 ca kháng, nhưng
kéo ca báo nhầm từ **10 lên 147** và làm F1 giảm ở 3 thuốc. Ba cách còn lại gần như
không đổi gì. Trong mục này phép tự kiểm của quy tắc 44 cũng **trượt**, và tôi đã
chẩn đoán thay vì diễn giải lại: AUROC gộp đổi vì mỗi fold có bộ hiệu chuẩn riêng
nên năm phép đơn điệu không phải một phép đơn điệu, còn đẳng hướng thì đổi cả AUROC
trong fold vì nó dồn trung vị 20 giá trị điểm xuống còn 4. Quy tắc 44 viết dở, code
đúng, và bằng chứng là AUROC trong fold của Platt trùng khít ở 25 trên 25 ô. Chi
tiết ở mục 7k.

**Mười ba. Và câu hỏi khó nhất của dự án, hỏi về chính đóng góp của nó.** Kiến
trúc tập gene so **trực tiếp** với panel 71 allele, ghép cặp trên đúng cùng fold,
không khớp lại mô hình nào: kiến trúc kém **0,0799 AP**, **4 trong 5 thuốc** có
khoảng tin cậy loại trừ 0 theo chiều nó kém, **không thuốc nào** nó hơn, và panel
bắt thêm **75 ca kháng thật**. Tôi đã viết dự đoán này vào kế hoạch trước khi
chạy, và nó đúng. Câu phải viết ra: **kiến trúc không vượt được một panel 71 cột
chú giải có sẵn trong bộ dữ liệu.** Kèm cảnh báo: đây là phép so về **đầu vào**,
panel được cấp thông tin mà kiến trúc chưa bao giờ được cấp, nên nó đọc thành
"chọn đầu vào quan trọng hơn chọn kiến trúc", không đọc thành "kiến trúc tồi". Chi
tiết ở mục 7l.

**Mười bốn. Một kiểm tra chéo bị trượt đã lật ra một lỗi đo lường có từ giai đoạn
1.** `metrics.py` có hai hàm tính average precision, một dùng sort **không ổn
định** và dựng mọi bảng gộp, một dùng sort ổn định và dựng mọi cột chênh lệch. Vì
AP phụ thuộc thứ tự của những điểm **bằng nhau**, cả hai đều phụ thuộc **thứ tự
dòng của tệp dữ liệu vào**: cùng một bộ dự đoán, 200 thứ tự dòng khác nhau cho AP
từ 0,7418 tới 0,7605. Đo trên toàn bộ **442 ô**: mọi mô hình có điểm gần liên tục
an toàn tới **0,005**, nên **không kết luận chính nào đổi**; chỉ ba họ điểm gần
như toàn bằng nhau bị, nặng nhất là quy tắc hai giá trị của A7 (lệch tới 0,1923).
Đã thêm một hàm xử lý đúng điểm bằng nhau, **không** sửa hai hàm cũ, và ghi chú
hai con số đã báo. Chi tiết ở mục 7m và `../AUDIT_AP_20261117.md`.

**Mười lăm. Và panel cũng không có tương tác nào để một mô hình phi tuyến khai
thác.** Nếu kiến trúc attention có thể thắng trên panel thì phải có tương tác giữa
các allele để nó học. Bổ sung A14 thử ba cách tìm tương tác trên đúng 71 cột đó:
thêm **mọi tích đôi** giữa các allele phổ biến, một rừng ngẫu nhiên, một mô hình
boosting. **Không cách nào đạt** quy tắc 53: −0,0011, −0,0003 và −0,0083 AP, và
cách thêm tích đôi còn bắt **ít ca kháng hơn ở cả 5 trên 5 thuốc**. Dự đoán viết
trước khi chạy là đúng, với lý do cơ chế viết sẵn: kháng thuốc do determinant thu
nhận gần như **cộng tính trong log odds**. Kèm hai điều: siêu tham số **cố ý không
dò**, và theo quy tắc 55 đây **không** phải phép đo về kiến trúc, nên câu hỏi của
kết luận Mười ba vẫn mở. Chi tiết ở mục 7n.

**Mười sáu. Và câu hỏi cuối cùng còn lại cũng đã có câu trả lời: cấp panel làm đầu
vào cho kiến trúc thì nó vẫn không thắng.** Chạy đúng lớp mô hình của giai đoạn 1,
không sửa một dòng, trên 71 cột panel cộng một cột mốc bắt buộc. Kết quả: hồi quy
logistic đứng **đầu cả sáu dòng** với AP trung bình 0,9445; `G3_wide_attn` được
0,9269, tức **−0,0176**, và không thuốc nào nó hơn có ý nghĩa. Trong thiếu hụt đó
khoảng **0,0069 chỉ là chuyện bộ tối ưu** (đường rộng trong torch so với hồi quy
logistic cùng panel), phần còn lại là nhánh tập hợp làm xấu đi. Attention so với
pooling đều: **không có hiệu ứng rõ** (2 trên 5 thuốc có lợi, 1 thuốc ngược lại).
Và điều đáng nói nhất: **ablation hoán vị nhúng `A1_shuffle` nhúc nhích lên trên
bản thật** (+0,0148), nên theo quy tắc 59, mọi phần nhánh tập hợp đóng góp **không
đến từ việc biết allele nào là allele nào**. Kiến trúc có bắt nhiều ca kháng hơn
(546 so với 529) nhưng ca báo nhầm từ **10 lên 31**, tức một điểm làm việc lỏng
hơn chứ không phải phát hiện tốt hơn. Theo quy tắc 60: **đóng góp về kiến trúc của
dự án là parity hoặc kém, trên cả hai đầu vào.** Chi tiết ở mục 7o.

---

## 2. Sai lệch so với kế hoạch gốc

Kế hoạch gốc chỉ định `cluster_K20`. Mức đó **không dùng được**: cụm lớn nhất
chứa 1.131 trên 1.167 bộ gen (96,9%) và gần như toàn bộ ca kháng. Đã đổi sang
`cluster_K150` (cụm lớn nhất 35,2%) làm mức chính và `cluster_K300` làm kiểm tra
độ bền. Sai lệch này được ghi trong `PLAN.md` mục 1 **trước khi chạy**.

Ba lược đồ, chỉ khác nhau ở cách chia:

| Lược đồ | Fold ngoài | Validation bên trong |
|---|---|---|
| `R150` | ngẫu nhiên, đúng cùng kích thước với L150 | ngẫu nhiên |
| `L150` | trọn cụm K150 | trọn cụm (thiết kế ban đầu) |
| `L150v` | trọn cụm K150 | ngẫu nhiên (bổ sung A1) |

`L150` có một khiếm khuyết đã được đo và ghi lại ở bổ sung A1: vì ca kháng tập
trung vào vài dòng, giữ trọn cụm ra làm validation đã lấy mất phần lớn ca dương
khỏi tập huấn luyện. Cùng một mô hình hồi quy logistic, chỉ khác lượng dữ liệu,
cho chênh 0,0183 so với 0,1911. Vì vậy **mọi phát biểu về kiến trúc đều dựa trên
`L150v`**, còn `L150` chỉ dùng để trả lời câu "mất ca dương thì hỏng tới đâu".

---

## 3. Kết quả chính, lược đồ L150v so với R150

Gộp dự đoán của cả 5 lượt rồi mới tính, trên toàn bộ 1.167 bộ gen. Mỗi bộ gen
được dự đoán đúng một lần, ở lượt mà trọn cụm của nó vắng mặt khỏi mọi dữ liệu
huấn luyện.

### AP trung bình 5 thuốc

| Mô hình | Chia ngẫu nhiên | Chia theo dòng | Chênh | Ca kháng nhận đúng, theo dòng |
|---|---|---|---|---|
| `LR18125_full` | 0,9242 | **0,9059** | **0,0183** | 464 / 606 |
| `LR18125_matched` | 0,9186 | 0,8975 | 0,0211 | 453 / 606 |
| `G3_wide_attn` | 0,8968 | 0,8676 | 0,0292 | 454 / 606 |
| `G2_wide` | 0,9070 | 0,8652 | 0,0418 | 382 / 606 |
| `LINEAGE_ONLY` | 0,5690 | **0,0664** | **0,5026** | **0 / 606** |

### AP theo từng thuốc, chia theo dòng

| Mô hình | AMP | AUG | AXO | CHL | FOX |
|---|---|---|---|---|---|
| `LR18125_full` | 0,8942 | 0,9195 | 0,9562 | 0,8254 | 0,9340 |
| `LR18125_matched` | 0,8901 | 0,9086 | 0,9470 | 0,8123 | 0,9295 |
| `G3_wide_attn` | 0,8584 | 0,8459 | 0,9357 | 0,7925 | 0,9054 |
| `G2_wide` | 0,8624 | 0,8601 | 0,9191 | 0,8022 | 0,8821 |
| `LINEAGE_ONLY` | 0,1116 | 0,0772 | 0,0355 | 0,0714 | 0,0364 |

`LINEAGE_ONLY` dưới phép chia theo dòng cho AP **thấp hơn cả tỉ lệ nền**. Lý do:
mọi bộ gen giữ lại đều có vectơ đặc trưng toàn số 0 nên nhận đúng hệ số chặn của
lượt đó; gộp 5 lượt lại thì thứ tự xếp hạng chỉ phản ánh hệ số chặn giữa các
lượt, tức hoàn toàn vô nghĩa. Đó là bằng chứng mô hình này không còn thông tin
nào, đúng như thiết kế.

### Kiểm định ghép cặp, L150v, kiến trúc mới so với mốc tuyến tính cùng dữ liệu

| Thuốc | ΔAP | Khoảng tin cậy 95% | Chỉ mô hình đúng | Chỉ mốc đúng | p sau Holm |
|---|---|---|---|---|---|
| AMP | −0,0317 | [−0,0586; −0,0108] | 6 | 20 | **0,0468** |
| AUG | −0,0627 | [−0,1134; −0,0156] | 9 | 6 | 1,0000 |
| AXO | −0,0112 | [−0,0505; +0,0232] | 9 | 4 | 1,0000 |
| CHL | −0,0198 | [−0,0554; +0,0161] | 11 | 6 | 1,0000 |
| FOX | −0,0241 | [−0,0624; +0,0091] | 4 | 5 | 1,0000 |

Kém có ý nghĩa ở AMP, không khác biệt ở bốn thuốc còn lại, không thuốc nào hơn.

---

## 4. Rò rỉ không phải do bộ gen trùng lặp

Chi tiết ở `DIAGNOSTICS_VI.md`. Hai số quan trọng:

- **Không có một cặp bộ gen nào trùng khít.** Trung vị khoảng cách Hamming tới
  bộ gen gần nhất là 93 gene, trên khoảng 884 gene có mặt mỗi bộ gen. Chỉ 2% có
  hàng xóm trong vòng 10 gene khác biệt.
- Nhưng **77,8%** bộ gen có hàng xóm gần nhất nằm trong cùng cụm K150.

Và rò rỉ cũng không phải do vài cụm tí hon. Giới hạn `LINEAGE_ONLY` chỉ xét các
bộ gen thuộc cụm có ít nhất 50 thành viên thì AP vẫn là 0,7783 / 0,7014 / 0,4428
/ 0,5930 / 0,4361 cho năm thuốc, gần như không đổi so với khi xét tất cả.

Cơ chế vì vậy là: kháng thuốc phân bố theo dòng, và phép chia ngẫu nhiên đặt họ
hàng gần về cả hai phía. Tỉ lệ kháng AMP theo cụm K150 lớn: cụm 90 là 0,049,
cụm 98 là 0,040, nhưng cụm 105 là **0,842** và cụm 75 là **0,923**.

---

## 5. Vì sao nhánh đồ thị protein mù, nói được bằng cơ chế

Chi tiết và bảng đầy đủ ở `DETERMINANTS_VI.md`.

Đọc trọng số của mô hình hồi quy logistic 18.125 cột, huấn luyện trên đúng tập
train đã công bố, thì AUG, AXO và FOX dùng chung 9 đến 12 trên 20 gene nặng nhất,
còn CHL gần như không chung gene nào với chúng. Mô hình đã tách theo nhóm kháng
sinh chứ không học bừa.

Năm gene đứng đầu, và tỉ lệ kháng trong nhóm mang gene đó:

| Gene | Số bộ gen mang | AMP | AUG | AXO | CHL | FOX | Đồ thị thấy được |
|---|---|---|---|---|---|---|---|
| `FKE51_24750` | 65 | 1,00 | 1,00 | 1,00 | 0,58 | 1,00 | **không** |
| `EEK86_04735` | 59 | 1,00 | 1,00 | 1,00 | 0,59 | 1,00 | **không** |
| `group_8256` | 62 | 1,00 | 1,00 | 1,00 | 0,61 | 1,00 | **không** |
| `group_2239` | 49 | 1,00 | 1,00 | 1,00 | 0,67 | 1,00 | **không** |
| `floR` | 44 | 0,91 | 0,77 | 0,75 | **1,00** | 0,75 | **không** |
| *nền toàn cohort* | 1167 | 0,17 | 0,12 | 0,06 | 0,11 | 0,06 | |

Bốn gene đầu: ai mang thì kháng **cả bốn beta lactam, không trừ một mẫu nào**.
Đó đúng là dấu hiệu của một AmpC trên plasmid kiểu blaCMY, vì nó cho đúng tổ hợp
cefoxitin cộng ceftriaxone cộng amoxicillin clavulanic cộng ampicillin. `floR`
thì ai mang cũng kháng chloramphenicol, đúng sách giáo khoa.

### Bốn cột đó thật ra là một nguyên tố di truyền duy nhất

Roary tách một gene hoặc một cụm gene đi cùng nhau thành nhiều cột khác nhau.
Số liệu đồng mang chứng minh điều đó:

| | Số bộ gen |
|---|---|
| Mang ít nhất một trong năm cột | **65** |
| Mang **đúng một** cột | **0** |
| Mang bốn cột | 44 |
| Mang cả năm cột | 12 |

Jaccard từng cặp giữa bốn cột chính là 0,754 đến 0,954. Không một bộ gen nào
mang lẻ một cột. Nghĩa là đây **không phải bốn gene độc lập**, mà là một nguyên
tố di động duy nhất, có mặt ở 65 trên 1.167 bộ gen, bị chia nhỏ trong pangenome.

Trong catalog trình tự của dự án có một cột khác, `GXP82_004878`, được chú giải
là **blaCMY**, lớp cephalosporin, trùng khớp 100%. Cột đó có đúng kiểu hình như
nguyên tố trên: AMP, AUG, AXO, FOX đều 1,00 và CHL 0,00. Nhưng nó chỉ có **1**
bộ gen mang và Jaccard với bốn cột kia chỉ 0,015, nên nó là một mảnh khác chứ
không phải chính nguyên tố này.

Vậy phát biểu đúng mức là: **kiểu hình của nguyên tố này là chữ ký kinh điển của
một AmpC trên plasmid kiểu blaCMY**, và trong cùng cohort có một mảnh được định
danh blaCMY cho đúng kiểu hình đó. Bốn cột chính **không có trình tự trong
catalog**, nên lúc đầu định danh chỉ là giả thuyết. Mục dưới đây đóng được chỗ
đó bằng một đường khác, không cần BLAST.

### Nguyên tố đó nằm trong tập mang blaCMY-2, nói được mà không cần BLAST

Bổ sung A3 và A5 của kế hoạch. Thư mục `results/seqgraph_data/` có
`determ_allele.csv`: 1.167 bộ gen nhân **71 allele kháng thuốc có tên**
(`blaCMY-2`, `blaCTX-M-9`, `floR`, `tet(A)`...), dựng tháng 9/2026 bằng một
pipeline trình tự **chưa từng thấy ma trận Roary**. Chỉ số bộ gen trùng khít và
cùng thứ tự. Vậy hỏi được: một cột vô danh đánh dấu đúng tập bộ gen nào mà một
allele có tên cũng đánh dấu.

**Lần đầu làm sai hướng, và quy tắc chốt trước đã chặn lại.** A3 đòi khớp hai
chiều, và đòi phép đo phải nhận ra một cặp đối chứng: ma trận Roary có một cột
tên sẵn là `floR`, danh sách allele cũng có `floR`. Kết quả: cả 44 bộ gen mang
cột `floR` đều mang allele `floR`, nhưng allele đó có 107 bộ gen mang, nên
`P(cột | allele)` chỉ 0,4112. **Quy tắc 11 thất bại, A3 dừng và không in ra một
dòng nào về cassette.**

Chẩn đoán sau đó là một phát hiện riêng: **106 cột** khác nhau (mỗi cột từ 5 bộ
gen mang trở lên) nằm từ 90% trở lên bên trong tập mang của `floR`, mỗi cột phủ
33% đến 50%, và **hợp của chúng phủ 107 trên 107**. Roary xé một gene thu nhận
thành hàng chục cột, vì gene trên nguyên tố di động được chú giải bằng locus tag
riêng của từng chủng nên không gộp được qua các bộ gen. Chiều đúng là **chiều
chứa**, không phải chiều song ánh. A5 sửa đúng chỗ đó.

**Kết quả A5.** Năm cột cassette, đo theo chiều chứa:

| cột | bộ gen mang | đều mang blaCMY-2 | `P(blaCMY-2 \| cột)` | phủ bao nhiêu phần blaCMY-2 |
|---|---|---|---|---|
| `FKE51_24750` | 65 | 65 | **1,0000** | 65/66 = **0,9848** |
| `group_8256` | 62 | 62 | **1,0000** | 62/66 = 0,9394 |
| `EEK86_04735` | 59 | 59 | **1,0000** | 59/66 = 0,8939 |
| `group_2239` | 49 | 49 | **1,0000** | 49/66 = 0,7424 |
| `group_2238` | 25 | 25 | **1,0000** | 25/66 = 0,3788 |

**Đối chứng đặc hiệu, chưa biết trước kết quả.** Năm cột này nằm trong **đúng
một** allele, thuộc **đúng một** lớp thuốc. Đem so với các cột top 20 của CHL
thì khác hẳn: `GR980_004837` nằm trong năm allele của năm lớp thuốc
(`sul1`, `aadA2`, `blaCARB-2`, `floR`, `tet(G)`), tức một **đảo đa kháng**, chứ
không phải một gene. Phép đo phân biệt được hai tình huống đó, nên nó không phải
là thứ gán nhãn cho mọi thứ.

**Quy tắc 19 đã chốt trước là giả thuyết có thể bị bác:** nếu allele chứa
cassette không phải một beta lactamase thì phải báo cáo đó là thất bại của giả
thuyết. Allele chứa nó là `blaCMY-2`. **Giả thuyết được củng cố, không phải được
diễn giải lại.**

Quy tắc 13 vẫn giữ nguyên: câu đúng mức là "năm cột này đánh dấu đúng những bộ
gen mang `blaCMY-2`", **không** phải "năm cột này là gene `blaCMY-2`". Chỉ trình
tự mới nói được câu sau. Nhưng khoảng cách giữa hai câu giờ rất hẹp:
`FKE51_24750` có 65 bộ gen mang, cả 65 đều mang `blaCMY-2`, và nó phủ 65 trên 66
bộ gen mang `blaCMY-2` của cohort.

**Và nó đóng kín vòng với mục 7b.** Phép kiểm chốt trước trên 2.662 bộ gen của 8
serovar khác dùng đúng determinant `CMY`, cho cefoxitin precision 0,9890 và
recall 0,9890. Giờ phía Typhimurium cũng là `blaCMY-2`. **Cùng một cơ chế, xác
nhận độc lập ở cả hai phía**, một phía bằng trọng số mô hình, một phía bằng một
phép kiểm chốt trước ở cohort khác.

### Điểm mù của nhánh đồ thị

**Không một gene nào trong số đó nằm trong 812 cột mà nhánh đồ thị nhìn thấy.**
Trong top 20 của mỗi thuốc, số gene ánh xạ được vào STRING là 2, 1, 0, 1, 0, và
chúng là `lpfC`, `shdA`, `napA`, `btsT`, tức gene nhiễm sắc thể thường.

Lý do nói gọn được: STRING dựng trên bộ protein tham chiếu của chủng LT2, tức
gene nhiễm sắc thể của một chủng chuẩn. Gene kháng thuốc ở đây là gene **thu
nhận, nằm trên plasmid**, nên theo định nghĩa không có trong bộ tham chiếu. Bộ
lọc homology vì vậy đã loại đúng những gene mang toàn bộ tín hiệu.

Điều này giải thích hai kết quả âm trước đó mà lúc ấy chỉ mô tả được chứ chưa
quy được nguyên nhân: **đồ thị protein là null**, và **phần thiếu do độ phủ lớn
gấp ba lần phần thiếu do kiến trúc**. Không phải đồ thị dở, mà là đồ thị được
dựng trên tập gene không chứa câu trả lời.

Và nó cũng giải thích vì sao các mô hình gene lại bền với dòng: `FKE51_24750` có
mặt ở **12 cụm K150 khác nhau**, vì nó đi theo plasmid chứ không theo dòng. Mô
hình nào bám vào nó thì chuyển dòng được.

---

## 6. Attention học được gì, nay trả lời được

Báo cáo giai đoạn 1 viết "attention có tập trung nhưng tập trung nhẹ, chưa dám
diễn giải thành sinh học", dựa trên chỉ số khối lượng của 20 gene nặng nhất, chỉ
1,10 đến 2,13 lần mức chia đều. **Chỉ số đó là dụng cụ sai**: với khoảng 900 gene
có mặt mỗi bộ gen, một nhúm gene quyết định không thể làm dịch chuyển "khối lượng
trong top 20".

Đo lại bằng độ lệch chuẩn thì rõ ngay. Điểm attention của các gene quyết định,
tính bằng số độ lệch chuẩn trên mức trung bình:

| Thuốc | FKE51_24750 | EEK86_04735 | group_8256 | group_2239 | floR |
|---|---|---|---|---|---|
| AMP | 6,8 | 6,7 | 6,2 | 5,8 | 0,9 |
| AUG | 6,2 | 6,2 | 6,1 | 5,5 | 0,2 |
| AXO | 8,5 | 8,0 | 7,9 | 6,3 | −1,5 |
| CHL | −0,5 | −0,3 | −0,5 | −0,1 | **4,0** |
| FOX | 8,3 | 7,9 | 8,0 | 6,7 | −0,5 |

Attention chọn đúng gene quyết định, ở mức 6 đến 8,5 độ lệch chuẩn, **và chọn
đúng theo từng thuốc**: CHL bám `floR` và bỏ qua nhóm beta lactam, AXO và FOX
thì ngược lại. Đây là một đính chính cho phát biểu ở giai đoạn 1.

---

## 7. Một luật bốn gene, không có tham số nào, thắng cả hai mô hình ở hai thuốc

Trên **đúng tập test 234 mẫu đã công bố**, luật "kháng nếu mang bất kỳ gene nào
trong bốn gene beta lactam" (riêng CHL dùng `floR`):

| Thuốc | F1 luật | F1 kiến trúc mới | F1 LR 18.125 | Recall luật | Precision luật |
|---|---|---|---|---|---|
| AMP | 0,5185 | 0,8718 | 0,8919 | 0,3500 | 1,0000 |
| AUG | 0,6667 | 0,8727 | 0,8727 | 0,5000 | 1,0000 |
| **AXO** | **0,9630** | 0,8387 | 0,8571 | 0,9286 | 1,0000 |
| CHL | 0,3871 | 0,8085 | 0,8333 | 0,2400 | 1,0000 |
| **FOX** | **0,9630** | 0,8800 | 0,7826 | 0,9286 | 1,0000 |

Với ceftriaxone và cefoxitin, một luật không huấn luyện gì cả **thắng cả kiến
trúc mới lẫn hồi quy logistic 18.125 cột**. Precision bằng 1,0 ở cả năm thuốc:
mang gene thì chắc chắn kháng.

**Phải nói rõ giới hạn của phát hiện này.** Bốn gene được tìm ra **sau khi** đã
xem kết quả giai đoạn 1, bằng cách đọc trọng số của mô hình tuyến tính khớp trên
tập train. Luật tự nó không có tham số nào để khớp, và tập test không tham gia
vào việc chọn gene, nhưng đây vẫn là một phát hiện hậu nghiệm. Muốn dùng nó như
một kết quả thì phải chốt trước rồi kiểm lại trên dữ liệu chưa từng tham gia,
chẳng hạn trên 8 serovar ngoài.

---

## 7b. Kiểm giả thuyết cơ chế trên 8 serovar khác, chốt trước khi nhìn nhãn

Phát hiện ở mục 7 là hậu nghiệm, nên em biến nó thành một giả thuyết cơ chế, ghi
dự đoán kèm ngưỡng số vào `PREREGISTRATION_external.md` **trước khi đọc một nhãn
nào** của cohort ngoài, rồi mới chạy.

Cohort ngoài: **2.662 bộ gen, 8 serovar không phải Typhimurium** (Newport,
Enteritidis, Heidelberg, Kentucky, Infantis, Saintpaul, Anatum, Montevideo),
nguồn BV-BRC chứ không phải NARMS. Hoàn toàn tách khỏi dữ liệu huấn luyện.

Luật vẫn không có tham số nào: dự đoán kháng khi và chỉ khi mang determinant.

| Determinant | Thuốc | Precision | Recall | F1 | Tỉ lệ kháng nền |
|---|---|---|---|---|---|
| **`CMY`** | **FOX** | **0,9890** | **0,9890** | **0,9890** | 0,0680 |
| `CMY` | AUG | 0,9890 | 0,9524 | 0,9704 | 0,0709 |
| `CMY` | AXO | 0,9780 | 0,6544 | 0,7841 | 0,1017 |
| `CMY` | AMP | 0,9890 | 0,2773 | 0,4332 | 0,2426 |
| `FloR` | CHL | **1,0000** | 0,2434 | 0,3915 | 0,1551 |
| `CTX-M` | AXO | 0,7581 | 0,1728 | 0,2814 | 0,1017 |
| **`CTX-M`** | **FOX** | **0,0000** | 0,0000 | 0,0000 | 0,0680 |

**10 trên 11 kiểm tra chốt trước đã đạt.**

Điểm đáng kể nhất là FOX: 182 bộ gen kháng cefoxitin trong cohort ngoài, luật bắt
đúng **180**, sai 2 dương giả và 2 âm giả. Một cột determinant duy nhất, không
huấn luyện gì, gần như dự đoán hoàn hảo kháng cefoxitin trên tám serovar chưa
từng thấy.

Và phép tách cơ chế đúng như dược lý dự đoán. ESBL kiểu CTX-M không thủy phân
cephamycin, nên nó phải kháng ceftriaxone mà không kháng cefoxitin. Đo được:
trong 62 bộ gen mang CTX-M mà không mang CMY, số kháng cefoxitin là **0**. Đây là
kiểm tra khó nhất trong danh sách, vì nó đòi hai determinant phải tách ra đúng
theo cơ chế chứ không chỉ cùng tương quan với "mẫu này kháng nhiều thứ".

Thang độ nhạy cũng đúng thứ tự đã cam kết: recall của CMY là 0,989 với FOX,
0,952 với AUG, 0,654 với AXO, và chỉ 0,277 với AMP. Càng nhiều cơ chế khác cùng
gây kháng một thuốc thì một determinant càng bỏ sót nhiều, đúng như vậy.

**Kiểm tra duy nhất không đạt:** H5a, precision của CTX-M với AXO là 0,7581 so
với ngưỡng cam kết 0,85. Ghi nhận là **không được xác nhận**. Không nới ngưỡng.

Theo từng serovar, luật CMY với FOX cho precision và recall đều bằng 1,000 ở
Anatum, Heidelberg và Infantis. Một ghi chú đáng chú ý: `FloR` không bắt được ca
kháng chloramphenicol nào ở Anatum (0 trên 112), tức serovar đó kháng
chloramphenicol bằng cơ chế khác.

**Kết quả này chứng minh gì và không chứng minh gì.** Nó xác nhận **cơ chế** mà
em suy ra từ kiểu hình ở mục 5 là đúng và chuyển được sang serovar khác. Nó
**không** chứng minh bốn cột Roary ở cohort Typhimurium chính là blaCMY, vì cột
`CMY` của cohort ngoài do một pipeline chú giải khác sinh ra. Muốn khẳng định
điều đó thì vẫn phải BLAST bốn cột kia.

---

## 7c. Thực ra cần bao nhiêu cột gene (bổ sung A2)

Với mỗi lượt và mỗi thuốc: khớp hồi quy logistic 18.125 cột **chỉ trên train
trong**, giữ `k` cột có hệ số lớn nhất, khớp lại chỉ trên `k` cột đó, rồi dự
đoán fold giữ lại. Việc chọn cột chỉ dùng train trong nên fold giữ lại không
tham gia. Báo cáo toàn bộ đường cong, không chọn `k` nào.

### AP theo số cột giữ lại, chia theo dòng (L150v)

| k | AMP | AUG | AXO | CHL | FOX | Trung bình |
|---|---|---|---|---|---|---|
| 5 | 0,2391 | 0,5317 | **0,9236** | 0,3112 | **0,9243** | 0,5860 |
| 10 | 0,5164 | 0,6421 | 0,9237 | 0,3399 | 0,9252 | 0,6695 |
| 20 | 0,7287 | 0,6226 | 0,9263 | 0,5470 | 0,9277 | 0,7505 |
| 50 | 0,8352 | 0,8727 | 0,9577 | 0,7341 | 0,9416 | 0,8683 |
| 100 | 0,8712 | 0,9361 | 0,9523 | 0,8159 | 0,9350 | 0,9021 |
| 500 | 0,9116 | 0,9413 | 0,9635 | 0,8504 | 0,9523 | **0,9238** |
| *đủ 18.125* | 0,8901 | 0,9086 | 0,9470 | 0,8123 | 0,9295 | 0,8975 |

Hai điều đọc ra được.

**Một. AXO và FOX gần như là bài toán một cơ chế.** Chỉ **5 cột** đã cho AP
0,9236 và 0,9243, tức gần bằng mức dùng đủ 18.125 cột. Đúng như mục 5 dự đoán:
cefoxitin và ceftriaxone trong cohort này do một nguyên tố AmpC quyết định. Còn
AMP và CHL thì cần nhiều cột, nghĩa là nhiều cơ chế.

**Hai. Giữ 500 cột trông tốt hơn dùng đủ cột, nhưng xem mục 7d trước khi tin.**
Giữ 500 cột cho AP trung bình 0,9238, cao hơn mức dùng đủ 18.125 cột (0,8975).

| Thuốc | AP 500 cột | AP đủ cột | Chênh | Khoảng tin cậy 95% | McNemar sau Holm |
|---|---|---|---|---|---|
| AMP | 0,9116 | 0,8901 | +0,0215 | [+0,0060; +0,0377] | 0,4407 |
| AUG | 0,9413 | 0,9086 | +0,0327 | [+0,0142; +0,0554] | 0,4407 |
| AXO | 0,9635 | 0,9470 | +0,0165 | [−0,0126; +0,0497] | 0,2869 |
| CHL | 0,8504 | 0,8123 | +0,0381 | [+0,0061; +0,0767] | 0,4407 |
| FOX | 0,9523 | 0,9295 | +0,0227 | [+0,0078; +0,0428] | 0,4407 |

Trung bình **+0,0263 AP**, và khoảng tin cậy bootstrap không chứa 0 ở **4 trên 5
thuốc**. Nhưng McNemar trên quyết định tại ngưỡng 0,5 **không có ý nghĩa** sau
Holm ở thuốc nào. Phát biểu đúng mức: cải thiện nằm ở **thứ hạng**, nhất quán,
chứ chưa chuyển thành cải thiện quyết định tại ngưỡng cố định.

Theo quy tắc 9 của bổ sung A2, **không được nói "vài chục gene là đủ"** cho cả 5
thuốc, vì AMP và CHL rõ ràng chưa đủ. Chỉ được nói điều đó cho **AXO và FOX**.

Và bảng trên có một lỗ hổng mà bổ sung A2 đã viết sẵn ở quy tắc 16: `k = 500`
được đọc ra **từ chính bảng này**, tức sau khi đã xem kết quả. Mục 7d đóng lỗ
hổng đó, và kết quả không như bảng này gợi ý.

---

## 7d. Chọn `k` mà không được nhìn fold giữ lại: phần cải thiện mất hẳn (bổ sung A4)

Mục 7c chọn `k = 500` sau khi đã xem cả đường cong. Bổ sung A4 làm lại cho đúng:
chia **train trong** thêm một lần nữa thành chọn-train và chọn-val (tỷ lệ 0,15,
hạt giống 7, chốt trước), xếp hạng cột trên chọn-train, đo AP của từng `k` trên
chọn-val, lấy `k` tốt nhất, rồi mới khớp lại trên toàn bộ train trong và dự đoán
fold giữ lại. Lưới `k` là lưới A2 cộng thêm `all`. **Fold giữ lại không tham gia
vào bất kỳ bước nào, kể cả bước chọn `k`.**

### Kết quả, chia theo dòng (L150v)

| Thuốc | AP chọn lồng nhau | AP đủ cột | Chênh | Khoảng tin cậy 95% |
|---|---|---|---|---|
| AMP | 0,8579 | 0,8901 | −0,0320 | [−0,0646; +0,0001] |
| AUG | 0,8751 | 0,9086 | −0,0341 | [−0,0787; +0,0134] |
| AXO | 0,9513 | 0,9470 | +0,0060 | [−0,0274; +0,0386] |
| CHL | 0,8355 | 0,8123 | +0,0231 | [−0,0070; +0,0621] |
| FOX | 0,9209 | 0,9295 | −0,0088 | [−0,0524; +0,0294] |
| **Trung bình** | **0,8882** | **0,8975** | **−0,0092** | |

Quy tắc 15 đòi: vượt ở trung bình 5 thuốc **và** khoảng tin cậy loại trừ 0 ở ít
nhất 3 trong 5 thuốc. Thực tế: **không vượt**, và **0 trên 5** thuốc có khoảng
tin cậy loại trừ 0 theo chiều có lợi. Kết luận theo quy tắc: **KHÔNG XÁC NHẬN**.
Dưới chia ngẫu nhiên cũng vậy, chênh trung bình −0,0104, và AXO còn kém có ý
nghĩa sau Holm.

### Vì sao +0,0263 thành −0,0092

`k` được chọn ra rất không ổn định. Trên `L150v`, cùng một thuốc mà năm lượt
chọn ra `k` khác nhau hẳn:

| Thuốc | lượt 0 | lượt 1 | lượt 2 | lượt 3 | lượt 4 |
|---|---|---|---|---|---|
| AMP | 50 | 100 | đủ | 100 | 100 |
| AUG | 500 | 20 | 50 | 50 | 10 |
| AXO | 20 | 5 | đủ | 50 | đủ |
| CHL | đủ | 20 | đủ | 500 | đủ |
| FOX | 20 | 5 | đủ | 5 | đủ |

Tập chọn-val chỉ có khoảng 128 bộ gen và rất ít ca dương, nên AP trên đó nhiễu
mạnh, và `k` chọn ra gần như ngẫu nhiên trong vùng từ 5 tới đủ cột. Cái +0,0263
của mục 7c là **winner's curse**: lấy giá trị tốt nhất trong sáu giá trị đo trên
đúng tập dùng để báo cáo.

**Đây là lời tự bác bỏ, không phải một kết quả phụ.** Theo quy tắc 16 của bổ
sung A2, con số phải dùng khi trình bày là **−0,0092**, và phát biểu "cắt cột
tốt hơn dùng đủ cột" **bị rút lại**.

Điều còn đứng lại từ A2 là phần không dính tới việc chọn `k`: với **AXO và FOX**,
5 cột cố định đã cho AP 0,9236 và 0,9243, tức bài toán một cơ chế. Và mục dưới
đây giải thích vì sao các thuốc khác thì không.

---

## 7e. Vì sao AXO với FOX chỉ cần 5 cột mà CHL cần 500 (bổ sung A5, quy tắc 20)

Phép đo chiều chứa ở mục 5 trả lời luôn câu này. Với mỗi allele có tên, đếm xem
bao nhiêu cột Roary nằm bên trong tập mang của nó, và **cột tốt nhất một mình
phủ được bao nhiêu phần allele**:

| Allele | Lớp thuốc | Bộ gen mang | Số cột nằm trong | Cột tốt nhất phủ | Hợp các cột phủ |
|---|---|---|---|---|---|
| `blaCMY-2` | beta lactam | 66 | 92 | **0,9848** | 1,0000 |
| `blaCARB-2` | beta lactam | 73 | 117 | 0,9863 | 1,0000 |
| `tet(A)` | tetracycline | 95 | 321 | 0,9789 | 1,0000 |
| `blaTEM-1B` | beta lactam | 46 | 46 | 0,6957 | 0,9130 |
| `sul1` | sulfonamide | 98 | 209 | 0,7755 | 1,0000 |
| `sul2` | sulfonamide | 109 | 354 | 0,6972 | 0,9817 |
| `floR` | phenicol | 107 | 106 | **0,4953** | 1,0000 |

Mọi allele đều bị xé thành hàng chục tới hàng trăm cột. Nhưng chúng khác nhau ở
một chỗ quyết định: **`blaCMY-2` có một cột gần như gói trọn nó** (0,9848), còn
**`floR` thì cột tốt nhất chỉ gói được một nửa** (0,4953). Ghép với số allele mà
mỗi thuốc cần:

| Thuốc | Số allele cần để giải thích ca kháng | Allele | Giải thích được | Cột tốt nhất xấu nhất trong nhóm | AP với 5 cột | AP với 500 cột |
|---|---|---|---|---|---|---|
| AXO | **1** | `blaCMY-2` | 0,9296 | 0,9848 | **0,9236** | 0,9635 |
| FOX | **1** | `blaCMY-2` | 0,9296 | 0,9848 | **0,9243** | 0,9523 |
| CHL | 1 | `floR` | 0,8492 | **0,4953** | 0,3112 | 0,8504 |
| AUG | 2 | `blaCARB-2`, `blaCMY-2` | 0,9640 | 0,9848 | 0,5317 | 0,9413 |
| AMP | **4** | `floR`, `blaTEM-1B`, `blaCMY-2`, `blaCARB-2` | 0,9347 | **0,4953** | 0,2391 | 0,9116 |

Đọc ra được một quy luật khớp cả 5 thuốc: **AP khi chỉ cho 5 cột được quyết định
bởi hai thứ, số allele cần và mức một cột gói được một allele.** AXO và FOX cần
một allele và allele đó gói được trong một cột, nên 5 cột là đủ. CHL cũng chỉ
cần một allele, nhưng allele đó bị xé nên 5 cột chỉ bắt được một nửa. AMP cần
bốn allele, trong đó có allele bị xé, nên 5 cột gần như không làm được gì.

Nghĩa là **cái giới hạn thật không phải số cột, mà là việc Roary không gộp được
một gene thu nhận thành một cột.** Đây lại là cùng một giới hạn độ phủ ở mục 5,
nhìn từ phía khác.

---

## 7f. Gộp cột Roary: mức trần đo được là +0,0053 AP, và cách làm được thì không ăn gì (bổ sung A6)

Đêm 16/11 báo cáo này kết thúc bằng câu "giới hạn thật là Roary xé một gene thu
nhận thành hàng chục cột", và mục 11 gọi việc gộp cột là **việc đáng làm nhất còn
lại**. Bổ sung A6 đo chính câu đó. Kế hoạch viết trước khi có một dòng code, kèm
bảng chẩn đoán tôi đã xem trước, và kèm quy tắc 22 nói rõ phải hạ cấp câu đó nếu
phép đo không chống đỡ.

Toán tử gộp là phép **hợp**: một nhóm cột thành một đặc trưng bằng 1 nếu bộ gen
mang ít nhất một cột trong nhóm. Năm tập đặc trưng, cùng một hồi quy logistic,
cùng fold:

| | nội dung |
|---|---|
| F0 | mọi cột dùng được |
| F1 | cột ngoài dải, cộng `K` nhóm gộp bằng PPMI thay cho cột trong dải |
| F2 | F0 cộng thêm `K` nhóm gộp bằng PPMI |
| F3 | F0 cộng thêm một đặc trưng hợp cho mỗi allele có tên, **mức trần**, không phải một phương pháp |
| F4 | F0 cộng thêm `K` nhóm gộp ngẫu nhiên cùng phân bố kích thước, **đối chứng âm** |

`K` chọn bằng một phép chia thứ hai bên trong tập huấn luyện trong, hoà thì ưu
tiên không gộp. Fold giữ lại không tham gia vào bất cứ bước nào.

### Kết quả, chia theo dòng (L150v)

| | AMP | AUG | AXO | CHL | FOX | trung bình chênh |
|---|---|---|---|---|---|---|
| F0, AP | 0,8901 | 0,9086 | 0,9470 | 0,8123 | 0,9295 | mốc |
| F3 mức trần, AP | 0,8941 | 0,9123 | 0,9539 | 0,8195 | 0,9342 | **+0,0053** |
| F2 gộp PPMI thêm vào, AP | 0,8900 | 0,9083 | 0,9489 | 0,8115 | 0,9290 | 0,0000 |
| F1 gộp PPMI thay thế, AP | 0,8922 | 0,9106 | 0,9366 | 0,8161 | 0,9137 | −0,0036 |
| F4 đối chứng ngẫu nhiên, AP | 0,8876 | 0,9070 | 0,9464 | 0,8103 | 0,9282 | −0,0016 |

Chênh của mức trần, kèm khoảng tin cậy bootstrap ghép cặp:

| thuốc | chênh AP | khoảng tin cậy |
|---|---|---|
| AMP | +0,0040 | [0,0017; 0,0066] |
| AUG | +0,0036 | [0,0016; 0,0061] |
| AXO | +0,0070 | [0,0030; 0,0126] |
| CHL | +0,0072 | [0,0031; 0,0123] |
| FOX | +0,0047 | [0,0015; 0,0092] |

### Ba điều phải nói ra, theo đúng ba quy tắc đã chốt

**Quy tắc 22 đạt, nhưng con số nhỏ hơn lời nói rất nhiều.** Cả **5 trên 5** thuốc
có khoảng tin cậy loại trừ 0 theo chiều có lợi, nên phát biểu "Roary xé gene làm
mất một phần dự đoán" **được chống đỡ**. Nhưng phần mất đó là **0,0053 AP**. Để
so: thiệt hại khi đổi sang phép chia theo dòng là 0,0183 AP, và khoảng cách giữa
pangenome và panel 71 allele ở mục 7g là 0,0500 AP. Nghĩa là phân mảnh là một
giới hạn **thật nhưng nhỏ**, không phải "giới hạn thật" theo nghĩa giới hạn chính.
Câu kết của đêm 16/11 đã bị chính phép đo này hạ cấp, và mục 11 đã sửa.

**Quy tắc 23 chỉ đúng một nửa.** Dự đoán viết trước khi chạy là phần tăng phải lớn
nhất ở CHL (vì `floR` bị xé nặng nhất, cột tốt nhất chỉ 0,495) và **gần 0** ở AXO
với FOX (vì `blaCMY-2` đã có một cột gói được 0,985). CHL đúng là lớn nhất
(+0,0072), nhưng AXO gần như bằng nó (+0,0070) và FOX không hề gần 0 (+0,0047).
Phần tăng **đều** trên cả năm thuốc. Nên nó giống một lợi ích nhỏ chung của đặc
trưng ở mức gene hơn là một phép sửa nhắm vào đúng chỗ phân mảnh. Lời giải cơ chế
của mục 7e **không bị bác**, nhưng nó **không được xác nhận ở dạng cụ thể** mà
quy tắc 23 đã viết, và phải báo cáo đúng như vậy.

**Quy tắc 24 đạt trên lược đồ chính.** Đối chứng ngẫu nhiên F4 cho −0,0016 trên
`L150v`, không thuốc nào có khoảng tin cậy có lợi. Nên +0,0053 của mức trần là
hiệu ứng tìm lại gene, không phải hiệu ứng giảm số chiều. Nhưng trên lược đồ đối
chiếu `R150` thì F4 cho +0,0014 và riêng AXO có khoảng tin cậy loại trừ 0
([0,0009; 0,0100]), nên phần tăng nhỏ của F2 trên `R150` (+0,0016) **không tách
được** khỏi hiệu ứng số chiều. Chỉ `L150v` cho kết luận sạch.

### Và cách gộp không cần chú giải thì không ăn được gì, đây là lý do

F2 cho đúng **0,0000**. Tức phép phân cụm PPMI không lấy lại được một phần nào
của mức trần +0,0053. `merge_diagnose.py` trả lời vì sao, bằng một phép đo không
có mô hình: với mỗi allele, các cột nằm trong nó rơi vào bao nhiêu cụm PPMI khác
nhau.

| allele | số cột | cụm dùng ở K=100 | phần vào cụm lớn nhất, K=100 | cụm ở K=2000 | phần cụm lớn nhất, K=2000 |
|---|---|---|---|---|---|
| `tet(B)` | 22 | 2 | 0,955 | 11 | 0,136 |
| `floR` | 8 | 2 | 0,875 | 3 | 0,625 |
| `tet(G)` | 41 | 3 | 0,854 | 25 | 0,122 |
| `blaCARB-2` | 19 | 5 | 0,737 | 8 | 0,474 |
| `blaCMY-2` | 58 | 5 | 0,655 | 18 | 0,224 |
| `sul2` | 142 | 9 | 0,493 | 25 | 0,225 |
| `tet(A)` | 93 | 6 | 0,495 | 28 | 0,161 |
| `blaTEM-1B` | 13 | 3 | 0,462 | 9 | 0,231 |

Ở `K` nhỏ phép phân cụm gom được `floR` và `tet(B)` khá tốt, nhưng xé `sul2`,
`tet(A)` và `blaTEM-1B` làm đôi, và đồng thời nó gộp cả những cột không liên
quan, nên F1 (gộp **thay thế**) mất 0,0036. Ở `K` lớn, tức đúng vùng mà tập
chọn-val hay chọn vì tập đó chỉ khoảng 110 bộ gen, nó không gom được allele nào:
`blaCMY-2` tan vào 18 cụm với cụm lớn nhất chỉ giữ 22% số cột.

Lý do cấu trúc, và nó là một phát biểu dùng được: **đồng xuất hiện không phân
biệt được "cùng một gene bị xé" với "cùng một nguyên tố di động"**. Đơn vị mà
PPMI tìm ra là nguyên tố, thô hơn gene một bậc. Mức trần F3 ăn được chính vì nó
dùng một chú giải **từ ngoài vào**, do trình tự sinh ra. Không có chú giải đó thì
không gộp đúng được, và đó là lý do mục 11 không còn gọi việc gộp cột là việc
đáng làm nhất.

---

## 7g. Panel 71 allele đánh bại cả 18.125 cột pangenome (bổ sung A7)

Đây là kết quả quan trọng nhất của đêm 17/11. Câu hỏi: nếu một panel allele đã
biết tên làm bằng hoặc hơn ma trận pangenome, thì phần học máy trên 18.125 cột
đóng góp bao nhiêu. Câu hỏi này chưa từng được hỏi dưới phép chia theo dòng.

Bốn mô hình, cùng fold, cùng hồi quy logistic, khác nhau duy nhất ở đặc trưng:
`P0_panel` là 71 cột allele có tên, `P1_raw` là mọi cột Roary dùng được,
`P2_both` là cả hai, `P3_rule` là một quy tắc **không có tham số nào** đã chốt
trước (mang allele thuộc lớp thuốc tương ứng thì dự đoán kháng).

### AP gộp, chia theo dòng (L150v)

| | AMP | AUG | AXO | CHL | FOX |
|---|---|---|---|---|---|
| **P0_panel, 71 cột** | **0,9466** | **0,9545** | **0,9700** | **0,9188** | **0,9494** |
| P1_raw, 18.125 cột | 0,8901 | 0,9086 | 0,9470 | 0,8123 | 0,9295 |
| P2_both | 0,9025 | 0,9149 | 0,9538 | 0,8310 | 0,9351 |
| P3_rule, 0 tham số | 0,9541 | 0,7908 | 0,3659 | 0,9203 | 0,3679 |

F1 tại ngưỡng 0,50 còn cách biệt hơn: panel cho 0,9111 / 0,8981 / 0,9635 / 0,9277
/ 0,9635, còn 18.125 cột cho 0,8000 / 0,8507 / 0,8387 / 0,7901 / 0,8293.

### Ba phép so

**C1, panel so với pangenome: +0,0500 AP trung bình.** Khoảng tin cậy loại trừ 0
ở AMP ([0,0237; 0,0867]), AUG ([0,0154; 0,0813]) và CHL ([0,0628; 0,1562]); AXO
và FOX thì khoảng tin cậy chứa 0, tức ở hai thuốc một cơ chế thì hai đầu vào
ngang nhau. Theo quy tắc 29 phải nói thẳng: **panel mạnh hơn pangenome, và phần
học trên 18.125 cột không đóng góp gì ở đây.** Trên `R150` chênh là +0,0257, nhỏ
hơn, đúng theo hướng đã biết là phép chia ngẫu nhiên cho không một phần.

**C2, thêm pangenome vào panel: −0,0400 AP.** Đây là phép kiểm quyết định của quy
tắc 28, và nó không chỉ "không thêm được gì", nó **làm xấu đi**: AMP −0,0428
([−0,0714; −0,0136]), AUG −0,0410 ([−0,0726; −0,0112]), CHL −0,0873
([−0,1314; −0,0506]), cả ba đều loại trừ 0 theo chiều có hại; AXO và FOX thì
khoảng tin cậy chứa 0. Trên `R150` cũng −0,0187.

Vậy câu mà quy tắc 28 buộc phải viết ra là: **trên cohort này, dưới leave lineage
out, ma trận pangenome phụ không thêm được gì đo được so với một panel 71 allele
đã biết tên, và khi nhồi vào cùng nhau thì 18.125 cột làm loãng tín hiệu của
panel.**

**C3, quy tắc không tham số so với panel.** Dự đoán viết trước khi chạy là quy
tắc thô sẽ dở ở AXO và FOX vì nó không phân biệt penicillinase với
cephalosporinase. **Dự đoán đúng, và sai lệch rất lớn:** AXO −0,4962, FOX
−0,5146. Nhưng ở hai thuốc còn lại thì việc khớp tham số gần như vô ích: AMP
+0,0156 với khoảng tin cậy chứa 0, CHL −0,0059 với khoảng tin cậy chứa 0 và
McNemar p = 0,25. Nghĩa là **toàn bộ giá trị của việc khớp mô hình nằm ở chỗ nó
học được allele nào gây kháng cephalosporin**, chứ không nằm ở chỗ nó học được
một hàm phức tạp.

### Cảnh báo bắt buộc, quy tắc 30

**Nguồn gốc của panel, đã kiểm lại chính xác ngày 17/11 và nó quan trọng.**
`determ_allele.csv` **không** phải sản phẩm của một pipeline trình tự do dự án
này tự chạy, như báo cáo trước đây viết. Nó là bản giải mã nhiều nhãn của **cột
`Resistance Determinants` trong chính bảng mẫu NARMS** đi kèm bộ dữ liệu, tức
`data/gr1_gcn/source_samples.csv`, đúng tệp mà phụ lục S1 của bài báo gốc trỏ
tới. `code/seqgraph_pipeline/build_features.py` dòng 85 ghi ra nó, và
`test_lineage.py` nay dựng lại nó từ `source_samples.csv` rồi so **từng ô** để
khẳng định điều đó.

Điều này làm kết luận mạnh hơn, không yếu hơn: panel **không phải dữ liệu thêm**
mà dự án tự tạo ra, nó **đi kèm sẵn** bộ dữ liệu mà bài báo gốc đã dùng. Nghĩa là
bộ dữ liệu vốn đã chứa một cột chú giải determinant mạnh hơn chính ma trận 18.125
cột mà bài báo dựng mô hình trên đó.

Và phải loại trừ khả năng cột đó chỉ là nhãn kiểu hình viết lại. Phép kiểm, có
unit test: bất đồng giữa kiểu gen và kiểu hình xuất hiện **ở cả hai chiều**, với
số lượng lớn.

| thuốc | mang determinant của lớp | kháng | mang nhưng nhạy | kháng nhưng không mang |
|---|---|---|---|---|
| AMP | 188 | 199 | 1 | 12 |
| AUG | 188 | 139 | 51 | 2 |
| AXO | 188 | 71 | 118 | 1 |
| CHL | 112 | 126 | 0 | 14 |
| FOX | 188 | 71 | 120 | 3 |

Nếu cột đó là nhãn viết lại thì hai cột cuối phải bằng 0 ở mọi thuốc. Chúng không
bằng 0, và riêng AXO có 118 bộ gen mang beta lactamase mà vẫn nhạy cefoxitin,
đúng như dược lý đòi (penicillinase không gây kháng cephalosporin). Thêm nữa,
bảng NARMS còn hai cột `Resistance Pattern` và `Predictive Resistance Pattern`
**có thể rò rỉ kiểu hình**; không script nào của giai đoạn 2 đọc hai cột đó, và
có unit test khẳng định.

Panel **vẫn không suy ra được** từ ma trận Roary. Nên C1 **không** nói
"mô hình đơn giản thắng mô hình phức tạp trên cùng dữ liệu". Nó nói **một đầu vào
khác và tốt hơn thắng đầu vào mà cả bài báo gốc lẫn dự án này đã dùng**. Đó là
một kết luận về biểu diễn dữ liệu, không phải về kiến trúc mô hình. Và nó trùng
hướng với phép kiểm 8 serovar ở mục 7b, nơi một determinant duy nhất cho
precision và recall 0,989 trên cefoxitin.

---

## 7h. Bảng S3 của bài báo gốc gọi tên hai trong năm cột cassette (ghi chú A8)

Chi tiết ở `PAPER_S3_VI.md`, số ở `paper_s3_crosscheck.csv`. Ghi chú này không
khớp mô hình, không chọn siêu tham số, không chạm vào phép chia nào.

Phụ lục bài báo gốc có sẵn trong repo, bảng S3, liệt kê 5 đặc trưng tương quan
nhất với mỗi thuốc **kèm chú giải chức năng**. Dự án này suốt nhiều tháng ghi là
năm cột cassette "cần sequence để chú giải". Bảng S3 chú giải sẵn hai trong năm:

| cột | chú giải trong bảng S3 của bài báo | allele mà A5 đo được | `P(allele \| cột)` |
|---|---|---|---|
| `FKE51_24750` | C class beta lactamase CMY-2 | `blaCMY-2` | 1,0000 |
| `EEK86_04735` | IS1380 like element ISEc9 family transposase | `blaCMY-2` | 1,0000 |
| `CKP39_24515` | A class broad spectrum beta lactamase TEM-1 | `blaTEM-1B` | 0,9697 |
| `floR` | Chloramphenicol/Flufenicol efflux MFS transporter FloR | `floR` | 1,0000 |

Bốn trên bốn khớp nhau, qua hai con đường độc lập: chú giải NCBI của họ, và phép
đo chiều chứa của A5 trên cột determinant của bảng NARMS. **Đây
chính là đối chứng mà A3 đã đi tìm và trượt.**

Phần mới thật sự là `EEK86_04735`: một transposase họ **ISEc9**, đúng loại nguyên
tố di động vận chuyển `blaCMY-2`. Nên cassette không phải năm cột tình cờ đi cùng
nhau, nó là gene kháng cộng bộ máy di chuyển nó. Đó là lời giải cho điều đã đo
được từ trước: **không bộ gen nào mang lẻ một cột**. Phân bố chính xác là 1.102 bộ
gen mang 0 cột, **0 bộ gen mang đúng 1 cột**, 3 mang 2, 6 mang 3, 44 mang 4, 12
mang cả 5.

Câu chữ được nới đúng một bậc, và chỉ ở một cột: ngoài "cột `FKE51_24750` đánh
dấu đúng những bộ gen mang `blaCMY-2`", nay nói thêm được "và pipeline chú giải
của NCBI, theo bảng S3 của bài báo gốc, chú giải chính locus tag đó là beta
lactamase lớp C CMY-2". Vẫn **không** phải một phép xác nhận trình tự do dự án
này tự làm.

Bảng S3 còn cho một điều về bài báo gốc, đo được chứ không suy diễn. Nó trộn ba
loại: determinant thật (`FKE51_24750`, `CKP39_24515`, `floR`, precision 1,00 khi
dùng một mình ở đúng thuốc dược lý nói), **hành khách** đi cùng nguyên tố
(`merT` và `merA` là gene kháng thuỷ ngân nhưng đứng hạng 3 và 4 cho AXO, với
`P(sul2 | merA) = 0,9512`; cùng loại là `HF382_003898`, `FER41_22475`,
`CYN48_22375`, `GY345_004353`, `GRX98_004990`, `HF382_003966`), và **gene tần
suất cao gần như không có tín hiệu biên**: `GXG79_15935` là đặc trưng hạng 1 của
họ cho cả AMP và AUG, có mặt ở 946 trong 1.167 bộ gen, precision khi dùng một
mình là 0,047 ở AMP và 0,018 ở AUG.

Điều này không chứng minh bài báo sai, vì thuật toán của họ cực đại hoá thông tin
tương hỗ **có điều kiện**, nên một cột có biên rỗng vẫn có thể hữu ích khi đi
cùng cột khác. Nhưng nó có nghĩa bảng S3 **không đọc được như một danh sách gene
kháng thuốc**, và nó khớp với kết quả riêng của dự án: đúng hai thuốc mà hạng 1
của họ là một determinant thật (`FKE51_24750`) là **AXO và FOX**, tức đúng hai
thuốc mà dự án này đo được là bền với dòng phát sinh loài.

---

## 7i. Kết luận của A7 chịu được một phép tấn công có chủ đích (bổ sung A9)

Kết luận C2 của mục 7g có một chỗ yếu rõ ràng, và tôi phải tự tấn công nó.
`P2_both` nối 71 cột panel với 18.125 cột Roary rồi khớp **một** hệ số phạt L2
cho cả 18.196 cột. Trong cách đó, hình phạt là tổng bình phương mọi trọng số, nên
mô hình không có cách nào giữ trọng số lớn cho panel mà vẫn ép phần còn lại về 0.
Nếu đúng vậy thì −0,0400 là một hiện tượng của **cách chuẩn hoá**, không phải bằng
chứng rằng pangenome không có thông tin, và kết luận mạnh nhất của đêm nay hỏng.

Bổ sung A9 cho pangenome ba cơ hội công bằng nhất tôi biết cách tạo ra, mỗi cơ hội
kèm đối chứng riêng, mọi lựa chọn làm trên phép chia thứ hai bên trong train
trong:

| | cách cho pangenome cơ hội |
|---|---|
| S1_stack | **xếp tầng**: panel và pangenome khớp riêng, mỗi khối giữ hệ số phạt riêng, rồi một bộ kết hợp hai đặc trưng học trên tập chọn-val |
| S2_both_tuned | nối cột, nhưng `C` chọn trên tập chọn-val từ lưới `{0,01; 0,1; 1; 10}` |
| S3_panel_tuned | panel một mình, `C` chọn **cùng cách**. Đối chứng bắt buộc của quy tắc 35 |
| S4_panel_plus_topk | panel cộng `k` cột thô tốt nhất, `k` chọn trên tập chọn-val từ `{10, 50, 200}` |

### Kết quả, chia theo dòng (L150v)

| | AMP | AUG | AXO | CHL | FOX | trung bình chênh |
|---|---|---|---|---|---|---|
| S0_panel | 0,9466 | 0,9545 | 0,9700 | 0,9188 | 0,9494 | mốc |
| S3_panel_tuned | 0,9427 | 0,9631 | 0,9618 | 0,9135 | 0,9422 | đối chứng |
| S1_stack | 0,9485 | 0,9333 | 0,9599 | 0,9123 | 0,9059 | **−0,0155** |
| S2_both_tuned | 0,8730 | 0,8946 | 0,9223 | 0,8314 | 0,9146 | **−0,0576** |
| S4_panel_plus_topk | 0,9524 | 0,9587 | 0,9610 | 0,9047 | 0,9406 | **−0,0037** |

**Quy tắc 33 đạt, và đạt dứt khoát.** Không một phép so nào trong ba phép cho
chênh dương với khoảng tin cậy loại trừ 0 ở từ 3 trong 5 thuốc. Chi tiết:

- **D1, xếp tầng so với panel: −0,0155.** 0 trên 5 thuốc có lợi. Ngược lại, FOX
  xấu đi có ý nghĩa (−0,0428, khoảng tin cậy [−0,0928; −0,0054], Holm p 0,0195).
- **D2, nối cột với `C` được chọn tử tế, so với panel cũng được chọn `C`:
  −0,0576.** Ba thuốc có khoảng tin cậy loại trừ 0 và cả ba theo chiều có hại
  (AMP −0,0702, AUG −0,0701, CHL −0,0806). Tức chọn `C` làm cho mọi thứ **xấu
  hơn** so với A7, không tốt hơn.
- **D3, panel cộng vài cột thô tốt nhất, so với panel: −0,0037.** 0 trên 5 thuốc
  có lợi.

Vậy **kết luận C2 của A7 được coi là vững**: nó đã chịu được một phép tấn công
viết ra trước khi chạy, nhắm thẳng vào chỗ yếu nhất của nó.

### Một điều A9 phát hiện thêm, và nó khép vòng với kết luận Một

Trên lược đồ đối chiếu `R150`, tức phép chia **ngẫu nhiên**, pangenome **có** thêm
được một chút: xếp tầng cho +0,0046 với AMP ([0,0074; 0,0329]) và AXO
([0,0035; 0,0454]) loại trừ 0, và panel cộng top-`k` cho +0,0062 với AMP loại trừ
0. Hai trên năm và một trên năm, đều dưới ngưỡng 3 trên 5 của quy tắc 33, nên
không đủ để đổi kết luận. Nhưng chiều của nó nói một điều:

**Phần duy nhất mà pangenome thêm được vào panel chỉ xuất hiện dưới phép chia
ngẫu nhiên, và biến mất dưới phép chia theo dòng.** Đó đúng là dấu hiệu của ghi
nhớ dòng phát sinh loài, chính thứ mà kết luận Một đã đo được là đáng 0,5026 AP
dưới phép chia ngẫu nhiên. Nói cách khác, 18.125 cột Roary **có** mang thêm thông
tin so với panel, nhưng thông tin đó là **dòng**, không phải cơ chế.

### Hai giới hạn của A9, phải nói

Tập chọn-val chỉ khoảng 110 bộ gen, nên cả `C` lẫn bộ kết hợp xếp tầng đều được
khớp trên rất ít dữ liệu và rất ít ca dương. Thấy rõ ở hai chỗ: `C` chọn ra nhảy
giữa 0,01 và 10 trong các fold của cùng một thuốc, và `S3_panel_tuned` không hơn
`S0_panel` dù nó được chọn `C` còn `S0` thì cố định `C = 1`. Đây đúng là bài học
của A4 lặp lại, và nó có nghĩa A9 chưa loại trừ được rằng với một tập chọn lớn hơn
thì một trong ba cách sẽ ăn.

Thứ hai, bộ kết hợp xếp tầng học trọng số từ hai mô hình nền khớp trên phần train
của tập chọn, rồi được áp lên hai mô hình nền khớp lại trên **toàn bộ** train
trong. Thang của logit vì vậy đổi một chút giữa lúc học bộ kết hợp và lúc dùng
nó. Đây là cách xếp tầng thông thường, nhưng nó là một nguồn nhiễu.

---

## 7j. Panel sai ở đâu, và pangenome có giải thích được chỗ sai đó không (bổ sung A10)

A7 và A9 trả lời "pangenome có thêm gì vào panel không" ở mức trung bình. Chúng
không trả lời "panel sai ở đâu". Với người đọc phản biện thì đó là câu hỏi tiếp
theo, vì 5 đến 8 phần trăm lỗi còn lại phải có lời giải. A10 không khớp mô hình
mới nào.

### Phần A, lỗi của panel trông như thế nào

Trên `L150v`, ở ngưỡng 0,50, `P0_panel` có **77 ca bỏ sót** và **10 ca báo nhầm**:

| thuốc | bỏ sót | báo nhầm |
|---|---|---|
| AMP | 30 | 3 |
| AUG | 20 | 7 |
| CHL | 17 | 0 |
| AXO | 5 | 0 |
| FOX | 5 | 0 |

Lỗi gần như toàn bộ là **bỏ sót**, đúng chiều nguy hiểm trong lâm sàng, và đúng
chiều mà một mô hình trên dữ liệu mất cân bằng mắc phải. Trong 87 bộ gen sai,
**26 bộ không mang một allele nào** trong cả 71 cột, tức panel không có gì để
nhìn. Nhưng điều lạ là phần còn lại: 13 trong 30 ca bỏ sót AMP và 15 trong 20 ca
bỏ sót AUG **có mang** `blaCARB-2`, một allele nằm sẵn trong panel.

### Phần B, phép kiểm dược lý, ngưỡng 0,90 chốt trước: đạt

Quy tắc thô `P3_rule` của A7 sụp ở AXO và FOX. Lời giải duy nhất tôi có là dược
lý: nó gộp penicillinase với cephalosporinase. Phép kiểm chốt trước đòi từ 90%
trở lên số bộ gen **mang `bla` mà vẫn nhạy** phải **không** mang
cephalosporinase.

| thuốc | mang `bla` mà vẫn nhạy | không mang cephalosporinase | tỉ lệ | có mang penicillinase | kết luận |
|---|---|---|---|---|---|
| AXO | 118 | 118 | **1,0000** | 117 | đạt |
| FOX | 120 | 117 | **0,9750** | 118 | đạt |

Không một bộ gen nào trong 118 bộ nhạy ceftriaxone mang `blaCMY-2`,
`blaCTX-M-9` hay `blaSHV-12`, và 117 trong 118 bộ mang một penicillinase. Nên
`P3_rule` không sai vì thiếu dữ liệu, nó sai vì **nó cố ý thô**, và mô hình khớp
tham số sửa được đúng chỗ đó bằng cách học danh tính allele. Dự đoán viết trước
khi chạy, đạt.

### Phần C, sàng lọc cơ chế bị bỏ sót: null, và đối chứng sạch

Với mỗi thuốc, so hai nhóm **đều không mang determinant nào của lớp thuốc**: nhóm
kháng và nhóm nhạy. Fisher chính xác trên mỗi cột Roary có từ 5 bộ gen mang, hiệu
chỉnh Benjamini và Hochberg ở `q = 0,05`.

| thuốc | kháng mà không có determinant | nhạy mà không có | cột đã kiểm | hit ở q<0,05 | đối chứng âm |
|---|---|---|---|---|---|
| AMP | **12** | 967 | 6.052 | **0** | 0 trong 20 lượt có hit |
| CHL | **14** | 1.041 | 6.744 | **0** | 0 trong 20 lượt có hit |
| FOX | **3** | 976 | 6.052 | **0** | 0 trong 20 lượt có hit |
| AUG | **2** | 977 | 6.052 | **0** | 0 trong 20 lượt có hit |
| AXO | **1** | 978 | không chạy được | | |

Cỡ nhóm kháng in ngay cạnh mọi con số, theo quy tắc 41, vì nó là điều quan trọng
nhất của bảng này: **12 và 14 bộ gen thì lực kiểm định gần như bằng không**, và
tôi đã viết điều đó vào kế hoạch trước khi chạy. Đối chứng âm cho 0 hit trong
toàn bộ 20 lượt của cả bốn thuốc, nên nếu có hit thì nó đã có nghĩa; không có
hit nào.

Theo quy tắc 39, câu phải viết ra là: **ma trận pangenome không chứa một cột đơn
lẻ nào giải thích được những ca kháng không có determinant.** Những ca đó có thể
là đột biến nhiễm sắc thể (pangenome phụ không nhìn thấy), cơ chế nhiều gene, hoặc
nhiễu nhãn. Dữ liệu này **không phân biệt được ba khả năng đó**, và tôi không
chọn một trong ba.

### Phần D, một cách đọc tôi đã hình thành rồi tự bác bỏ trong cùng một lượt

Phần A cho thấy ca bỏ sót AMP và AUG tập trung vào bộ gen mang `blaCARB-2`. Tôi
đi tìm lý do và tìm thấy một tương quan rất gọn:

| allele | số bộ gen mang | dòng lớn nhất giữ | fold giữ nhiều nhất | fold đó giữ | còn lại cho train | ca bỏ sót mang nó, ở fold đó |
|---|---|---|---|---|---|---|
| `blaCARB-2` | 73 | 0,822 | 3 | **66** | **7** | **30 trong 30** |
| `sul1` | 98 | 0,643 | 3 | 71 | 25 | 30 trong 40 |
| `sul2` | 109 | 0,550 | 2 | 72 | 34 | 5 trong 10 |
| `aadA2` | 79 | 0,608 | 3 | 55 | 22 | **0** |

Cách đọc tôi định viết là: panel không học được một allele khi dòng mang nó bị
giữ ra, nên con số 0,9466 của AMP **thấp hơn** khả năng thật của panel.

**Cách đọc đó sai, và đây là phép đo đã giết nó.** Chia đường cong theo từng fold:

| thuốc | fold | n | n dương | AP | F1 | recall |
|---|---|---|---|---|---|---|
| AMP | 0 | 411 | 20 | 0,6584 | 0,7097 | 0,5500 |
| AMP | 1 | 272 | 11 | 0,7276 | 0,7000 | 0,6364 |
| AMP | 2 | 162 | 77 | 0,9966 | 0,9868 | 0,9740 |
| AMP | **3** | 161 | 75 | **0,9945** | 0,8889 | 0,8000 |
| AMP | 4 | 161 | 16 | 1,0000 | 0,9697 | 1,0000 |

Ở đúng fold giữ gần hết bộ gen mang `blaCARB-2`, average precision vẫn là
**0,9945**. Nghĩa là mô hình **xếp hạng đúng** những bộ gen đó, nó chỉ đặt xác
suất của chúng **dưới 0,50**. Lỗi còn lại ở đó là chuyện **ngưỡng**, không phải
chuyện không học được determinant. Và gộp dự đoán mà bỏ fold 3 ra thì AP của AMP
xuống **0,9193**, thấp hơn con số đã báo là 0,9462, nên **không có cơ sở** nào để
nói con số đã báo thấp hơn khả năng thật. Hai điều đó phải nói cùng nhau.

Bảng per-fold còn cho một điều nữa, và nó xác nhận đúng cái bẫy số 3 trong
`code/gr1_lineage/README.md`: AP theo từng fold bị **tỉ lệ dương của fold đó** chi
phối. Fold 0 và 1 có 11 đến 20 ca dương trên 272 đến 411 bộ gen và AP 0,63 đến
0,73; fold 2 và 3 có 51 đến 77 ca dương trên 161 đến 162 bộ gen và AP 0,94 đến
1,00. Nên AP của hai fold **không so được với nhau**, và đó chính là lý do giao
thức này gộp dự đoán trước rồi mới tính chỉ số. Bảng per-fold là bảng chẩn đoán,
không bao giờ là một kết quả.

---

## 7k. Chỉnh ngưỡng và hiệu chuẩn không cứu được 77 ca bỏ sót (bổ sung A11)

Mục 7j kết thúc bằng một quan sát cụ thể: ở fold khó, panel xếp hạng gần như hoàn
hảo (AP 0,9945) nhưng recall ở ngưỡng 0,50 chỉ 0,8000. Nên lỗi ở đó là lỗi **điểm
làm việc**. A11 thử bốn dụng cụ tiêu chuẩn, trên **đúng một mô hình** là panel 71
cột `C = 1`, nên mọi chênh lệch là chênh lệch của điểm làm việc.

Chỉ số chính **không phải AP**, mà là **số ca kháng thật bắt được**, vì trong lâm
sàng cái đắt là bỏ sót. Quy tắc 43 chốt trước: chỉ được gọi là cải thiện nếu TP
gộp tăng ở từ 3 trong 5 thuốc **và** F1 gộp không giảm ở thuốc nào.

### Kết quả, chia theo dòng (L150v)

| cách | TP tổng 5 thuốc | ca báo nhầm tổng | thuốc có TP tăng | thuốc có F1 giảm | đạt quy tắc 43 |
|---|---|---|---|---|---|
| C0_half, ngưỡng 0,50 | 529 | 10 | mốc | mốc | mốc |
| C1_prevalence | **571** | **147** | 5 | 3 | **không** |
| C2_tuned | 542 | 13 | 2 | 1 | **không** |
| C3_platt | 542 | 13 | 2 | 2 | **không** |
| C4_isotonic | 539 | 13 | 2 | 2 | **không** |

**Không cách nào đạt.** `C1_prevalence` bắt thêm 42 ca kháng thật, nhiều nhất, và
đó đúng là điều hấp dẫn; nhưng nó kéo ca báo nhầm từ 10 lên **147** và làm F1 giảm
ở 3 thuốc, nặng nhất là AXO (0,9635 xuống 0,7684) và CHL (0,9277 xuống 0,7740).
Quy tắc 43 tồn tại để chặn đúng cái bẫy đó, và nó chặn. `C2`, `C3`, `C4` thì gần
như không đổi gì: thêm 10 đến 13 ca TP, thêm 3 ca báo nhầm, và F1 giảm ở một hoặc
hai thuốc.

Theo quy tắc 46, câu phải viết ra là: **vấn đề ngưỡng của panel không sửa được
bằng bốn dụng cụ tiêu chuẩn này trên cohort này, và 77 ca bỏ sót vẫn đứng.** Tôi
không chọn cách tốt nhất trong bốn cách rồi trình bày nó như một cải thiện.

Lý do thì cũng đo được, và nó nhất quán với A4, A6 và A9: tập chọn-val chỉ khoảng
110 bộ gen, với 1 đến 12 ca dương tuỳ thuốc. Một ngưỡng hay một bộ hiệu chuẩn khớp
trên vài ca dương thì không chuyển được sang một dòng chưa từng thấy.

### Phép tự kiểm của quy tắc 44 đã trượt, và đây là chẩn đoán chứ không phải diễn giải lại

Quy tắc 44 chốt trước rằng Platt và đẳng hướng **không được** làm đổi AUROC, vì
một biến đổi đơn điệu không thể xếp lại thứ tự. **AUROC đã đổi** (ví dụ AUG:
0,9888 thành 0,8956 với Platt). Theo đúng quy tắc 44, điều đó có nghĩa là có lỗi
lập trình, không phải có phát hiện. Tôi đi tìm lỗi và tìm ra hai nguyên nhân, cả
hai là **lỗi của quy tắc tôi viết**, không phải lỗi của code:

| | nguyên nhân | bằng chứng |
|---|---|---|
| 1 | **AUROC gộp.** Mỗi fold có **bộ hiệu chuẩn riêng**, nên qua 5 fold là 5 phép biến đổi khác nhau. Năm phép đơn điệu **không phải** một phép đơn điệu. Quy tắc 44 ngầm giả định một phép biến đổi toàn cục | AUROC **trong từng fold** của Platt trùng khít với mốc ở **25 trên 25** ô, trên cả hai lược đồ |
| 2 | **Đẳng hướng còn làm đổi AUROC ngay trong một fold.** Hồi quy đẳng hướng đơn điệu nhưng **không đơn điệu ngặt**: nó dồn nhiều điểm khác nhau về cùng một giá trị, và các giá trị bằng nhau làm AUROC giảm. Quy tắc 44 chỉ cho phép AP xê dịch vì chuyện này; phần đó cũng sai | đẳng hướng cắt **trung vị 20 giá trị điểm phân biệt xuống còn 4**, và AUROC trong fold chỉ còn trùng ở **6 trên 25** ô (`R150`: 11 trên 25) |

Platt có mất vài giá trị phân biệt ở 4 trong 50 ô, nhưng đó là hàm sigmoid **bão
hoà trong float64** ở hai đầu, nó **không làm mất một chút AUROC nào**, và nó khác
hẳn về bản chất với chuyện của đẳng hướng.

Không nguyên nhân nào trong hai là một phát hiện về dữ liệu. Quy tắc 44 viết dở,
và nó được ghi lại ở đây **đúng như đã viết, đã trượt, và đã được chẩn đoán**, kèm
bảng số ở `operating_rule44_diagnosis.csv` và hai kiểm tra đơn vị canh đúng hai
nguyên nhân đó.

---

## 7l. Kiến trúc tập gene so trực tiếp với panel: kém 0,0799 AP (bổ sung A12)

Đây là câu hỏi mà một người đọc phản biện hỏi ngay sau mục 7g, và báo cáo phải
trả lời nó về chính đóng góp mà luận văn trình bày: **kiến trúc tập gene có hơn
71 cột chú giải đi kèm sẵn bộ dữ liệu không.**

Không khớp lại mô hình nào. Dự đoán từng bộ gen của cả hai phía đã có trên đĩa,
trên **đúng cùng phép phân fold**, nên mục này chỉ ghép cặp và kiểm định. Phía
kiến trúc dùng `readout = best`, đúng readout mà quy tắc chốt trước của giai đoạn
1 chỉ định và mục 3 của báo cáo này báo cáo; một kiểm tra đơn vị khẳng định AP của
kiến trúc trong mục này **trùng khít** với bảng `pooled_metrics_L150v_R150.csv`.

Trong kế hoạch tôi đã viết trước khi chạy rằng **tôi dự đoán panel thắng**, vì
kiến trúc chỉ ngang mốc tuyến tính còn mốc tuyến tính kém panel 0,0500 AP.

### Kết quả, chia theo dòng (L150v, readout best)

| thuốc | kiến trúc | panel | chênh | khoảng tin cậy | Holm p |
|---|---|---|---|---|---|
| AMP | 0,8584 | **0,9466** | −0,0868 | [−0,1302; −0,0470] | 0,0000 |
| AUG | 0,8459 | **0,9545** | −0,1101 | [−0,1712; −0,0499] | 0,1742 |
| AXO | 0,9357 | **0,9700** | −0,0336 | [−0,0656; −0,0087] | 0,0039 |
| CHL | 0,7925 | **0,9188** | −0,1257 | [−0,1816; −0,0765] | 0,0000 |
| FOX | 0,9054 | **0,9494** | −0,0433 | [−0,0924; 0,0019] | 0,0000 |

Chênh trung bình **−0,0799**. **Bốn trong năm thuốc** có khoảng tin cậy loại trừ
0 theo chiều kiến trúc kém hơn (chỉ FOX chứa 0). **Không thuốc nào** kiến trúc
hơn. Dự đoán viết trước khi chạy **đúng**.

Và chỉ số quan trọng hơn AP, số ca kháng thật bắt được ở ngưỡng 0,50:

| | AMP | AUG | AXO | CHL | FOX | tổng |
|---|---|---|---|---|---|---|
| kiến trúc | 131 | 115 | 59 | 96 | 53 | **454** |
| panel | 169 | 119 | 66 | 109 | 66 | **529** |

Panel bắt thêm **75 ca kháng thật**. Phép thử độ bền bằng `readout = final` cho
chênh −0,0516, vẫn cùng chiều, nên kết luận không phụ thuộc cách chọn checkpoint.
Trên lược đồ ngẫu nhiên `R150` chênh là −0,0475, cũng cùng chiều.

### Câu phải viết ra, và cảnh báo bắt buộc đi kèm

Theo quy tắc 49: **kiến trúc tập gene không vượt được một panel 71 cột chú giải có
sẵn trong bộ dữ liệu, dưới phép chia theo dòng.** Phải viết ra, kể cả khi nó làm
xấu phần đóng góp của luận văn.

Nhưng phải đọc đúng, và quy tắc 30 vẫn áp dụng: đây là phép so về **đầu vào**.
Panel được cấp một nguồn thông tin mà kiến trúc **chưa bao giờ được cấp**, tức chú
giải determinant từ trình tự. Kiến trúc chỉ nhìn ma trận hiện diện gene của Roary.
Nên câu này **không** đọc thành "kiến trúc được thiết kế tồi"; nó đọc thành
**"trên cohort này, chọn đầu vào quan trọng hơn chọn kiến trúc, và khoảng cách
giữa hai đầu vào lớn hơn mọi khoảng cách giữa các kiến trúc mà dự án đã đo"**.

---

## 7m. Một lỗi đo lường tìm ra từ một kiểm tra chéo bị trượt (audit A13)

Chi tiết đầy đủ ở `../AUDIT_AP_20261117.md`, bảng 442 ô ở `audit_ap.csv`, code ở
`code/gr1_lineage/audit_ap.py`.

Khi viết kiểm tra chéo cho A12, kiểm tra đó **trượt**: chênh AP trong bảng kiểm
định không khớp hiệu hai AP trong bảng gộp, lệch 0,0013. Đi tìm nguyên nhân thì ra
một lỗi nằm sẵn trong `metrics.py` **từ giai đoạn 1**.

`metrics.py` có **hai** hàm tính average precision. `curve_metrics` sắp thứ tự
bằng `np.argsort(-p)`, tức quicksort **không ổn định**, và nó dựng mọi bảng gộp.
`average_precision` sắp bằng `kind="mergesort"`, tức **ổn định**, và nó dựng mọi
cột `delta_ap`. Vì average precision phụ thuộc thứ tự của những điểm **bằng
nhau**, **cả hai hàm đều phụ thuộc thứ tự dòng của dữ liệu vào**.

Phép kiểm trực tiếp trên ô `R150 / AMP / LINEAGE_ONLY`:

| cách tính | AP |
|---|---|
| con số đã báo | 0,755800 |
| `curve_metrics` theo **đúng thứ tự dòng của tệp CSV** | 0,755772 |
| `curve_metrics` sau khi sắp theo `genome_id` | 0,753488 |
| `curve_metrics` trên **200 thứ tự dòng ngẫu nhiên** | 0,741780 tới 0,760523 |
| định nghĩa xử lý đúng điểm bằng nhau | **0,745231** |

Con số đã báo khớp **đúng thứ tự dòng tình cờ của tệp CSV**.

### Phạm vi, đo trên toàn bộ 442 ô của giai đoạn 2

Chia theo **số giá trị điểm phân biệt**, vì đó mới là biến quyết định:

| số giá trị điểm phân biệt | số ô | khoảng lệch lớn nhất | khoảng lệch trung vị |
|---|---|---|---|
| 2 tới 3 | 10 | **0,1923** | 0,1295 |
| 4 tới 10 | 19 | 0,0633 | 0,0183 |
| 11 tới 50 | 16 | 0,0699 | 0,0166 |
| 51 tới 200 | 130 | 0,0487 | 0,0023 |
| **trên 200** | **267** | **0,0103** | **0,0000** |

**267 ô có trên 200 giá trị điểm phân biệt đều nằm trong 0,0103, trung vị
0,0000.** Đó là mọi mô hình chính của dự án, nên **không kết luận chính nào bị ảnh
hưởng.**

Và một cảnh báo chống lại cách tắt dễ mắc: **chỉ riêng tỉ lệ dòng trùng điểm thì
không quyết định mức thiệt hại.** `P0_panel` của A7 có chín phần mười số dòng
trùng điểm mà khoảng lệch chỉ **0,0089**; `LINEAGE_ONLY` dưới lược đồ R có tỉ lệ
trùng tương tự mà lệch tới **0,0401**. Cái quyết định là **có bao nhiêu cặp trái
nhãn cùng chia một giá trị điểm**, và không con số tóm tắt nào nắm được chuyện đó.
Nên đừng chia nhóm rồi suy ra; hãy tra đúng ô trong `audit_ap.csv`.

### Hai con số đã báo cần ghi chú, và không con số nào đổi kết luận

**`LINEAGE_ONLY` ở kết luận Một.** Đã báo R150 **0,5690** và L150v **0,0664**; xử
lý đúng điểm bằng nhau cho **0,5546** và **0,0796**. Khoảng cách 0,5026 thành
**0,4750**. Kết luận "phép chia ngẫu nhiên rò rỉ rất nặng" **không đổi**.

**`P3_rule` ở mục 7g.** Đây là ô nặng nhất toàn dự án, khoảng lệch theo thứ tự
dòng tới **0,1923** ở AXO, vì quy tắc chỉ sinh hai giá trị điểm. Và bảng với kiểm
định của A7 đang dùng **hai con số khác nhau cho cùng một mô hình** (AXO: 0,3659
trong bảng, 0,4731 trong `delta_ap`). Xử lý đúng cho 0,3680, nên chênh của quy tắc
so với panel ở AXO là **−0,6020**, **âm hơn** con số −0,4962 đã báo: kết luận của
A7 không đổi và **còn mạnh hơn**.

**Và chính con số đầu của mục 7g cũng phải xem cả hai cách**, vì `P0_panel` chỉ
sinh khoảng 116 giá trị điểm phân biệt (71 cột nhị phân thì chỉ có hữu hạn mẫu
allele):

| lược đồ | C1 như đã báo | C1 xử lý đúng điểm bằng nhau | C2 như đã báo | C2 xử lý đúng điểm bằng nhau |
|---|---|---|---|---|
| L150v | +0,0503 | **+0,0470** | −0,0404 | **−0,0370** |
| R150 | +0,0256 | **+0,0236** | −0,0187 | **−0,0167** |

Cùng dấu, cùng độ lớn, cùng câu chuyện: **kết luận quan trọng nhất của đêm nay
không phụ thuộc cách tính AP.** Bảng ở `audit_ap_a7_sensitivity.csv`.

**A11 không bị ảnh hưởng ở phần kết luận**, vì chỉ số chính của nó là số ca kháng
bắt được và F1, cả hai tính ở một ngưỡng nên không phụ thuộc thứ tự dòng.

### Đã làm gì, và cố ý không làm gì

**Không sửa hai hàm cũ.** Chúng phải giữ trùng từng chữ số với giai đoạn 1, có
kiểm tra đơn vị khẳng định; sửa chúng sẽ làm mọi con số đã công bố không còn so
được với nhau, mà phạm vi ảnh hưởng không đáng cái giá đó.

**Đã thêm `average_precision_tie_aware`**, ghi rõ nó không phải bản sao và không
phải bản thay thế. Nó khớp `sklearn` tới `1,1e-16` trên 400 trường hợp ngẫu nhiên
cố tình nhiều điểm bằng nhau, và tới `1e-9` trên **442 trên 442** ô thật, và có
kiểm tra khẳng định nó **không nhích một chút nào** khi đảo thứ tự dòng, trong khi
hai hàm cũ thì nhích.

**Quy tắc từ nay:** khi báo AP của một mô hình sinh ra ít giá trị điểm phân biệt,
phải dùng hàm xử lý điểm bằng nhau hoặc phải ghi kèm khoảng lệch theo thứ tự dòng;
khi so AP hai mô hình, dùng **cùng một hàm cho cả hai phía**; và **AP không phải
chỉ số để báo cho một mô hình nhị phân**, hãy báo precision, recall và F1.

---

## 7n. Panel không có cấu trúc tương tác mà mô hình tuyến tính bỏ sót (bổ sung A14)

Mục 7l để lại một câu hỏi mở: cấp panel **làm đầu vào** cho kiến trúc tập gene thì
sao. Mục này **không** trả lời câu đó, và quy tắc 55 cấm trình bày nó như một phép
đo về kiến trúc. Nó trả lời câu cơ chế đứng sau, rẻ hơn và trả lời được ngay:
**panel có cấu trúc tương tác giữa các allele mà một mô hình tuyến tính bỏ sót
không.**

Câu hỏi có thật, vì chính A10 đã đo được một cơ chế: `blaTEM-1` là penicillinase
nên gây kháng AMP mà không gây kháng cephalosporin, `blaCMY-2` là
cephalosporinase nên gây kháng cả bốn. Một mô hình tuyến tính học trọng số riêng
cho từng allele nhưng không học được **tương tác**.

Bốn mô hình trên cùng 71 cột panel, cùng fold, **siêu tham số cố ý không dò** (lý
do viết trước khi chạy: bốn lần trước trong dự án này, dò siêu tham số trên một
tập chọn khoảng 110 bộ gen đều thất bại hoặc tự bác bỏ). AP báo theo hàm xử lý
đúng điểm bằng nhau, theo quy tắc mới của audit A13.

### Kết quả, chia theo dòng (L150v)

| | AMP | AUG | AXO | CHL | FOX | chênh AP trung bình | ca kháng bắt được |
|---|---|---|---|---|---|---|---|
| N0_lr, hồi quy logistic | 0,9414 | 0,9481 | 0,9685 | 0,9168 | 0,9476 | mốc | **529** |
| N1_lr_pairs, thêm mọi tích đôi | 0,9453 | 0,9389 | 0,9667 | 0,9139 | 0,9523 | −0,0011 | 508 |
| N2_forest, rừng ngẫu nhiên | 0,9459 | 0,9285 | 0,9771 | 0,9149 | 0,9544 | −0,0003 | 528 |
| N3_boost, boosting | 0,9271 | 0,9465 | 0,9557 | 0,9115 | 0,9398 | −0,0083 | 525 |

**Không mô hình nào đạt quy tắc 53.** Chi tiết: `N1_lr_pairs` có đúng một thuốc
khoảng tin cậy loại trừ 0 theo chiều có lợi (FOX +0,0047) nhưng **bắt ít ca kháng
hơn ở cả 5 trên 5 thuốc** (508 so với 529), nên bị loại. `N2_forest` gần như trùng
mốc (−0,0003), không thuốc nào có lợi rõ. `N3_boost` kém hơn (−0,0083). Trên lược
đồ `R150` rừng ngẫu nhiên nhích lên +0,0012 nhưng vẫn bắt ít ca kháng hơn ở một
thuốc, nên cũng không đạt.

Theo quy tắc 54, câu phải viết ra: **panel không có cấu trúc tương tác đủ lớn để
một mô hình phi tuyến với tham số mặc định tìm thấy.** Dự đoán viết trước khi chạy
là đúng, và lý do cơ chế đã viết sẵn trong kế hoạch: kháng thuốc do determinant
thu nhận gần như **cộng tính trong log odds**, mang determinant thì kháng, mang
hai cái thì vẫn kháng.

**Hai điều phải kèm.** Một, **siêu tham số không được dò**, nên một mô hình cây có
thể đang dưới sức của nó; đây là giới hạn, không phải điểm mạnh. Hai, theo quy tắc
55, kết quả này **không** phải phép đo về kiến trúc tập gene, và câu hỏi của mục
7l vẫn mở. Nó chỉ làm **mỏng đi lý do để kỳ vọng** một mô hình phi tuyến thắng
trên panel.

Một ghi chú kỹ thuật từ audit A13 mà mục này dùng ngay: mô hình cây sinh ra 68 tới
100 giá trị điểm phân biệt trên 1.167 bộ gen, còn hồi quy logistic trên panel sinh
104, nên đây đúng là vùng mà AP cần hàm xử lý điểm bằng nhau. Vì vậy mọi AP ở bảng
trên tính bằng `average_precision_tie_aware`, và cột `curve_metrics` vẫn ghi kèm
trong `nonlinear_pooled.csv` để so với các bảng cũ.

---

## 7o. Cấp panel làm đầu vào cho kiến trúc: vẫn không thắng (bổ sung A15)

Đây là câu hỏi mà mục 7l để mở và mục 11 gọi là việc đáng làm nhất còn lại về phía
kiến trúc. **Mô hình là đúng lớp `GeneSetModel` của giai đoạn 1, không sửa một
dòng nào**; mọi siêu tham số giữ nguyên; cái duy nhất đổi là ma trận đầu vào.

Hai sai lệch bắt buộc, khai báo trước khi chạy. Một, **thêm một cột mốc**
`no_determinant`, vì `pool` là softmax hoặc trung bình trên thành viên của tập và
cả hai **không định nghĩa được trên tập rỗng**, mà 919 trong 1.167 bộ gen không
mang allele nào. Hồi quy logistic không cần cột này vì hệ số chặn đã xử lý hàng
toàn 0, nên sai lệch này **có lợi cho kiến trúc**. Hai, **từ vựng là mọi cột có
phương sai khác 0 trên tập huấn luyện trong**, không phải dải 1% tới 99%, vì trên
một panel determinant thì chính allele hiếm là tín hiệu.

Thí nghiệm có nghĩa vì **93 tới 99 phần trăm ca kháng của mỗi thuốc có mang ít
nhất một allele**, nên nhánh tập hợp hoạt động đúng trên gần như toàn bộ ca dương;
919 bộ gen tập rỗng thì gần hết là ca nhạy. Kích thước tập là 1 tới 16.

### Cả năm bậc, không chọn bậc (quy tắc 58)

| | AMP | AUG | AXO | CHL | FOX | AP trung bình | ca kháng bắt được | ca báo nhầm |
|---|---|---|---|---|---|---|---|---|
| **`P0_panel`, hồi quy logistic** | 0,9414 | 0,9481 | **0,9685** | **0,9168** | **0,9476** | **0,9445** | 529 | **10** |
| `A1_shuffle` (ablation) | 0,9410 | **0,9558** | 0,9632 | 0,9034 | 0,9450 | 0,9417 | **557** | 26 |
| `G2_wide` | 0,9364 | 0,9305 | 0,9551 | 0,9173 | 0,9484 | 0,9375 | 531 | 12 |
| `G3_wide_attn` | 0,9159 | 0,9534 | 0,9529 | 0,8957 | 0,9164 | 0,9269 | 546 | 31 |
| `G1_attn` | 0,9119 | 0,9525 | 0,9479 | 0,8943 | 0,9129 | 0,9239 | 546 | 38 |
| `G0_mean` | 0,9304 | 0,9404 | 0,9370 | 0,9027 | 0,8945 | 0,9210 | 539 | 32 |

**Hồi quy logistic đứng đầu cả sáu dòng.** AP tính bằng hàm xử lý điểm bằng nhau,
theo quy tắc của audit A13, vì mọi mô hình ở đây chỉ sinh khoảng 104 tới 108 giá
trị điểm phân biệt.

### Bốn phép so, và không phép nào đạt quy tắc 57

**E1, `G3_wide_attn` so với `P0_panel`: −0,0176 AP.** 0 trên 5 thuốc có khoảng tin
cậy loại trừ 0 theo chiều có lợi. Theo quy tắc 60, câu phải viết ra là: **kiến
trúc tập gene không vượt hồi quy logistic kể cả khi được cấp đúng đầu vào tốt**,
và vì vậy đóng góp về kiến trúc của dự án là parity hoặc kém, trên **cả hai** đầu
vào.

**E3, `G2_wide` so với `P0_panel`: −0,0069 AP.** `G2_wide` chỉ có đường rộng, tức
nó **gần như chính là** hồi quy logistic trên panel, chỉ khác bộ tối ưu và số
epoch. Nên theo quy tắc 61: trong 0,0176 thiếu hụt của kiến trúc, khoảng **0,0069
là chuyện tối ưu hoá**, không phải chuyện kiến trúc, và phần còn lại khoảng 0,011
là nhánh tập hợp **làm xấu đi**.

**E2, `G1_attn` so với `G0_mean`: +0,0029 AP.** Attention so với pooling đều, trên
cùng nhánh tập hợp, không có đường rộng. Hai thuốc có khoảng tin cậy loại trừ 0
theo chiều có lợi (AUG, AXO) nhưng **AMP thì ngược lại và cũng loại trừ 0**
(−0,0185). Nên **không có hiệu ứng rõ**, và 2 trên 5 dưới ngưỡng 3 trên 5.

**E4, và đây là điều đáng nói nhất của mục này.** `A1_shuffle` giữ nguyên đám mây
nhúng nhưng **hoán vị xem allele nào sở hữu vector nào**. Nó cho **+0,0148 AP so
với `G3_wide_attn`**, tức bản bị phá **nhúc nhích lên trên** bản thật, và nó bắt
557 ca kháng so với 546. Không thuốc nào loại trừ 0, nên đây không phải một phát
hiện có ý nghĩa thống kê. Nhưng chiều của nó kích hoạt quy tắc 59: **mọi phần mà
nhánh tập hợp đóng góp đều không đến từ việc biết allele nào là allele nào.** Nếu
danh tính allele có giá trị cho nhánh đó thì phá nó phải làm xấu đi, và nó không
làm xấu đi.

### Một chỗ dễ đọc sai, và quy tắc 43 của A11 đã chặn sẵn

Kiến trúc bắt **nhiều** ca kháng hơn hồi quy logistic: 546 so với 529, và
`A1_shuffle` tới 557. Nếu chỉ đọc cột đó thì tưởng kiến trúc tốt hơn. Nhưng ca báo
nhầm đi từ **10 lên 31** và lên 26. Đó là một **điểm làm việc lỏng hơn**, không
phải khả năng phát hiện tốt hơn, và đó đúng là cái bẫy mà quy tắc 43 của A11 được
viết ra để chặn. F1 cho thấy rõ: panel giữ F1 tốt nhất ở AXO (0,9635), FOX
(0,9635) và CHL (0,9277), còn kiến trúc chỉ hơn ở AMP.

Readout `final` báo kèm làm phép thử độ bền và cùng chiều: `G3_wide_attn` 0,9288
trung bình, vẫn dưới panel.

### Hai sai sót của tôi trong mục này, và cả hai bị phép canh bắt

Tôi ghi ra vì chúng đổi số trong kế hoạch. **Một**, tôi dựng cột mốc một lần cho
toàn cohort; phép canh trong `prepare_fold` bắt ngay ở fold 1 rằng vẫn còn 1 bộ gen
có tập rỗng, vì một allele chỉ bộ gen bị giữ lại mang thì bị loại khỏi từ vựng.
Cột mốc phải là lượng **theo từng fold**, nghĩa là "không mang gì trong từ vựng của
fold này". **Hai**, `A1_shuffle` hoán vị trên `len(data.vocab)` tức 66 allele,
nhưng nhúng có 67 hàng vì có cột mốc, nên đường rộng bị cấp sai kích thước và
torch báo lỗi ngay. Cả hai đã sửa; từ vựng thực tế là **60 tới 67 cột** mỗi fold,
không phải 72 như câu chữ ban đầu của kế hoạch.

---

## 7p. Kết luận panel bền ở cả bốn điều kiện, và một dự đoán của tôi sai (bổ sung A16)

Mọi kết luận ở mục 7g tới 7o đứng trên **một mức phân cụm** (`cluster_K150`) và
**một hạt giống** cho phép chia trong. A16 kiểm chính kết luận quan trọng nhất ở
hai chiều đó, bằng cách chạy lại **đúng** `run_panel.py` không sửa một dòng logic
nào, ở mức phân cụm mịn hơn (`L300` và `R300`, fold đã có sẵn) và ở hạt giống
`seed = 7` cho phép chia trong.

### Sáu ô điều kiện

| điều kiện | C1, panel trừ pangenome | C2, cả hai trừ panel |
|---|---|---|
| `L150v`, seed 42 (A7) | **+0,0500** | −0,0400 |
| `R150`, seed 42 | +0,0257 | −0,0187 |
| **`L300`** | **+0,0866** | −0,0748 |
| `R300` | +0,0457 | −0,0388 |
| `L150v`, seed 7 | +0,0478 | −0,0387 |
| `R150`, seed 7 | +0,0262 | −0,0201 |

**Quy tắc 63 đạt: C1 dương ở mọi điều kiện. Quy tắc 64 đạt: C2 không dương ở mọi
điều kiện.** Đổi hạt giống gần như không đổi gì (+0,0500 thành +0,0478), đúng như
dự đoán, vì hồi quy logistic ở đây không dùng validation để chọn gì cả.

### Dự đoán của tôi về `L300` sai, và tôi nói ra

Tôi đã viết trong kế hoạch, trước khi chạy: "trên `L300` tôi dự đoán C1 **vẫn dương
nhưng nhỏ hơn** +0,0500, vì phép chia mịn hơn thì dễ hơn". **Sai.** Nó **nở ra**
tới +0,0866, gần gấp đôi.

Nguyên nhân thì đo được, và nó làm kết luận **mạnh hơn** chứ không yếu hơn. Tách
thiệt hại do chia theo dòng cho từng đầu vào, tức AP ngẫu nhiên trừ AP theo dòng:

| | thiệt hại ở K150 | thiệt hại ở K300 |
|---|---|---|
| **panel 71 allele** | **−0,0036** | **+0,0006** |
| pangenome 18.125 cột | +0,0211 | **+0,0426** |

**Panel gần như miễn nhiễm với phép chia theo dòng ở cả hai mức phân cụm**: thiệt
hại của nó bằng 0 trong sai số, và ở K150 còn hơi âm, tức nó làm **tốt hơn** một
chút khi dòng kiểm thử chưa từng thấy. Pangenome thì trả giá thật, và **giá đó gần
gấp đôi khi phân cụm mịn hơn**. Khoảng cách nở ra chính vì vậy.

**Vì sao thiệt hại của pangenome lại lớn hơn ở mức mịn hơn thì phép đo này không
xác định được**, và tôi không bịa ra lời giải. Một giả thuyết, ghi rõ là giả
thuyết: ở K300 các cụm nhỏ hơn, nên một fold rời cụm lấy đi đúng những bộ gen gần
trùng khít mà một mô hình 18.125 cột dựa vào, trong khi vẫn để lại cấu trúc dòng
thô trong tập huấn luyện; panel chưa bao giờ dùng cấu trúc đó nên nó không mất gì.
Kiểm giả thuyết này cần một thí nghiệm khác và chưa ai làm.

### Một ghi chú về cách thay đổi được làm

`run_panel.py` nay có tham số `--inner-seed`, **mặc định vẫn 42**, nên mọi con số
của A7 tái lập y nguyên; có kiểm tra đơn vị khẳng định giá trị mặc định không đổi.
Và theo quy tắc 66, A16 **không ghi đè** tệp nào của A7: kết quả mới mang hậu tố
`_L300_R300` và `_seed7`.

---

## 8. Kiểm tra độ bền ở mức phân cụm mịn hơn

Với `cluster_K300` (cụm lớn nhất 29,6%, nhưng 237 cụm chỉ có một thành viên nên
phép giữ lại nhẹ hơn hẳn), mọi mô hình gene đều chênh rất ít:

| Mô hình | AP ngẫu nhiên | AP theo dòng | Chênh |
|---|---|---|---|
| `G3_wide_attn` | 0,8841 | 0,8732 | 0,0108 |
| `G2_wide` | 0,8845 | 0,8485 | 0,0360 |
| `LR18125_full` | 0,9183 | 0,8764 | 0,0418 |
| `LR18125_matched` | 0,9044 | 0,8618 | 0,0426 |
| `LINEAGE_ONLY` | 0,6182 | 0,1159 | 0,5023 |

K300 là phép thử nhẹ hơn K150, nên không dùng nó để tuyên bố kiến trúc bền hơn.
Điều đáng lấy từ bảng này là `LINEAGE_ONLY` vẫn sụp y như vậy ở mọi mức phân cụm,
tức kết luận về rò rỉ không phụ thuộc cách chọn K.

---

## 9. Kiểm chứng

143 kiểm tra trong `code/gr1_lineage/test_lineage.py` đều đạt, gồm:

- Hàm đo **trùng khít từng chữ số** với `code/gr1_geneset/geneset_model.py`, đối
  chiếu trên 50 bộ dữ liệu ngẫu nhiên có ép giá trị trùng nhau.
- Phép chia fold là một phân hoạch, không cụm nào bị cắt ngang giữa hai fold.
- Fold ngẫu nhiên có **đúng cùng kích thước** với fold theo dòng.
- Train trong, validation trong và fold giữ lại đôi một rời nhau.
- Với `L150v`, **cụm của fold giữ lại vắng mặt khỏi toàn bộ dữ liệu huấn luyện**,
  cả train trong lẫn validation trong. Đây là kiểm tra quan trọng nhất, vì nó
  khẳng định bổ sung A1 không làm yếu phép đánh giá.
- `LINEAGE_ONLY` có đúng 0 thông tin dưới lược đồ L và có thông tin dưới R.
- Hiệu chỉnh Holm khớp ví dụ tính tay.
- Mỗi bộ gen được dự đoán đúng một lần trong mỗi ô mô hình và lược đồ.
- **Phép chia để chọn `k` nằm hẳn bên trong train trong**: không chạm fold giữ
  lại, không chạm validation trong, hai nửa rời nhau và phủ kín train trong, tỷ
  lệ đúng khoảng 0,15. Đây là kiểm tra then chốt của bổ sung A4.
- Mọi `k` được chọn đều thuộc lưới đã chốt, và số cột thực dùng khớp với `k`.
- Phép đo chiều chứa của bổ sung A5 khớp một ví dụ tính tay, và bảng lớp thuốc
  không rơi vào nhánh `other` với những allele mà nó có nhiệm vụ phân loại.
- Hai hàm trong `colmerge.py` là **bản sao trùng từng bit** của `build_vocabulary`
  và `ppmi_embedding` trong `code/gr1_geneset/geneset_data.py`, nạp cả hai dưới
  `.venv-gr1` rồi so bằng `np.array_equal`. Bản sao tồn tại vì bản gốc cần torch
  còn phần gộp cột cần scikit-learn, và không môi trường nào có cả hai.
- Phép gộp là **phép hợp thật**: khớp ví dụ tính tay, ba cột loại trừ nhau thành
  một đặc trưng phủ cả ba, nhóm rỗng trả về cột toàn 0 chứ không mất cột, và cột
  mang nhãn −1 không vào nhóm nào.
- Phép nhóm theo allele **chỉ theo chiều chứa**: cột nằm trọn trong một allele thì
  vào allele đó, cột trải trên hai allele thì không vào đâu, và nâng sàn số bộ gen
  mang lên trên mọi allele thì không còn nhóm nào.
- Đối chứng âm **giữ nguyên từng kích thước nhóm**, có thật sự đổi chỗ cột, và tái
  lập được.
- Mọi `k` của A6 thuộc lưới đã chốt, một lựa chọn cho mỗi ô, và **`k` đã chọn
  đúng là argmax của đường cong chọn-val**, tức bảng lựa chọn không bị sửa sau khi
  thấy kết quả.
- F2, F3 và F4 **chỉ thêm đặc trưng vào F0, không bao giờ bớt**, và số đặc trưng
  thêm vào khớp đúng `k` đã chọn.
- Quy tắc không tham số của A7 **vẫn là quy tắc hiện diện**: danh sách phenicol
  đúng như A7 đã chốt, quy tắc beta lactam dùng đúng mọi allele `bla`, đầu ra chỉ
  gồm 0 và 1 nên không có gì được khớp, và bốn thuốc beta lactam dùng chung một
  quy tắc.
- `P2_both` chứa đúng số cột panel cộng số cột thô, và cả bốn mô hình A7 dự đoán
  đúng cùng tập bộ gen giữ lại.
- **Panel của A7 đúng là bản giải mã cột `Resistance Determinants` của bảng mẫu
  NARMS**: kiểm tra dựng lại bảng đó từ `source_samples.csv` rồi so **từng ô**.
  Đây là kiểm tra nền của toàn bộ mục 7g.
- **Panel không phải nhãn kiểu hình viết lại**: bất đồng kiểu gen so với kiểu hình
  phải xuất hiện ở cả hai chiều, và nó xuất hiện. Nếu cột determinant chỉ là nhãn
  thì kiểm tra này trượt.
- **Không script nào của giai đoạn 2 đọc `Resistance Pattern` hay
  `Predictive Resistance Pattern`**, hai cột của bảng NARMS có thể rò rỉ kiểu
  hình.
- Mọi `C` và mọi `k` của A9 thuộc lưới đã chốt, `C` đã chọn đúng là argmax của
  đường cong chọn-val, và mô hình xếp tầng ghi lại hai trọng số kết hợp ở mọi lượt.
- **A9 so `S2_both_tuned` với `S3_panel_tuned`, không bao giờ với `S0_panel`**, và
  đúng ba phép so đã chốt được chạy, không thêm không bớt. Đây là quy tắc 35.
- `S0_panel` và `S3_panel_tuned` thấy **đúng cùng số cột**, nên phép so của A9 chỉ
  phản ánh việc đổi `C`, và `S4` thêm đúng `k` cột thô vào panel.
- **Hiệu chỉnh Benjamini và Hochberg** của A10 khớp ví dụ sách giáo khoa năm giá
  trị, giữ đúng thứ tự đầu vào, cho `q` luôn không nhỏ hơn `p` của chính nó, đơn
  điệu theo thứ hạng, không bao giờ vượt 1, và **không bao giờ khắt khe hơn Holm**.
  Hàm này do giai đoạn 2 tự viết, không phải bản sao, nên nó được kiểm riêng.
- Phần B của A10 **giữ nguyên ngưỡng 0,90 đã chốt**, và kết luận ghi trong tệp đúng
  là hệ quả của tỉ lệ ghi trong tệp.
- **Đối chứng âm của phần C cho 0 hit trên toàn bộ 20 lượt của cả bốn thuốc**, nên
  một hit thật sẽ có nghĩa.
- Ca bỏ sót có xác suất dưới 0,5 và ca báo nhầm có xác suất từ 0,5 trở lên, tức
  bảng lỗi đúng là bảng lỗi.
- **Fold giữ dòng mang `blaCARB-2` vẫn có AP của AMP trên 0,95.** Nếu kiểm tra này
  trượt thì cách đọc "chuyện ngưỡng" ở mục 7j sai và phải viết lại.
- Ba điểm làm việc đầu của A11 (`C0`, `C1`, `C2`) dùng **đúng cùng một cột điểm**,
  nên AUROC và AP của chúng phải **trùng tới 1e-12**, và chúng trùng. Nếu một phép
  đổi ngưỡng làm đổi một chỉ số đường cong thì có lỗi.
- Mọi ngưỡng dò được nằm trên lưới đã chốt, và tỉ lệ dương ghi trong tệp là tỉ lệ
  của tập huấn luyện chứ không phải của fold giữ lại.
- **Chẩn đoán cho quy tắc 44 bị canh bằng hai kiểm tra:** AUROC trong từng fold của
  Platt phải trùng khít ở **mọi** ô (nếu trượt thì code Platt thật sự sai và mục 7k
  phải viết lại), còn đẳng hướng phải dồn giá trị điểm mạnh hơn Platt rõ rệt.
- **Không điểm làm việc nào đạt quy tắc 43**, và kiểm tra này sẽ trượt nếu một
  lượt chạy sau cho kết quả khác, buộc mục 7k phải viết lại.
- **A12 không được âm thầm tính lại kiến trúc theo cách khác.** AP của kiến trúc
  trong A12 phải **trùng khít** với `pooled_metrics_L150v_R150.csv` cho cùng cấu
  hình, readout và thuốc, và AP của panel phải trùng khít với bảng của A7. Nếu
  trượt thì A12 đang so với một thứ khác và kết luận của nó vô giá trị.
- Dấu của chênh trong A12 đúng chiều kiến trúc trừ panel, và hai cách tính AP lệch
  nhau **dưới 0,005**, đúng biên mà audit A13 đã đo. Nếu lệch hơn thì audit A13
  phải làm lại.
- **Hàm xử lý điểm bằng nhau của audit A13**: khớp định nghĩa thường khi không có
  điểm trùng, cho đúng tỉ lệ nền khi mọi điểm trùng hết, trả `nan` khi không có ca
  dương, và **không nhích một chút nào khi đảo thứ tự dòng**, trong khi một kiểm
  tra riêng khẳng định hai hàm cũ **thì nhích** (nếu chúng ngừng nhích thì audit
  A13 đã lỗi thời).
- **Mọi con số đầu bảng trích vào mục 7f tới 7o phải còn khớp với tệp.** Một kiểm
  tra chép lại **42 con số** từ văn bản rồi tính lại từ các tệp `*.csv`. Nếu một
  lượt chạy sau làm một kết quả nhích thì kiểm tra này trượt và văn bản phải sửa,
  đó chính là lý do viết chúng ra hai lần.
- A14: ba mô hình chỉ dùng panel thấy đúng cùng số cột, khối đặc trưng nhân **không
  rỗng** (nếu rỗng thì A14 chẳng kiểm gì), kết luận ghi trong tệp đúng là hệ quả
  của các số đếm, **không mô hình phi tuyến nào thắng** (nếu có thì mục 7n phải
  viết lại), AP của A14 đúng là AP xử lý điểm bằng nhau, và mô hình cây thật sự
  sinh nhiều điểm trùng, tức đúng vùng mà audit A13 áp dụng.
- **`run_panel.py` giữ nguyên mặc định sau khi A16 thêm tham số `--inner-seed`**, nên
  mọi con số của A7 tái lập y nguyên, và A16 không ghi đè tệp nào của A7.
- **C1 dương và C2 không dương ở cả sáu ô điều kiện của A16.** Nếu một ô đảo dấu thì
  kết luận Tám phải viết lại, và kiểm tra này trượt.
- A15: **không bộ gen nào có tập rỗng ở bất kỳ fold nào** (nếu có thì pooling cho
  `NaN` và cả mục 7o vô giá trị), cột mốc đúng là một cột thêm trên số allele của
  fold, chiều nhúng đúng là 64 hoặc bằng từ vựng khi từ vựng nhỏ hơn, và đủ 125 lượt
  chạy.
- A15 dùng **đúng thang bậc đã chốt của giai đoạn 1**, kiểm bằng đẳng thức số tham
  số: bậc attention thêm đúng một điểm cho mỗi mục từ vựng, đường rộng thêm đúng
  một trọng số cho mỗi mục, bậc chỉ có đường rộng bằng số mục cộng một, và ablation
  có đúng hình dạng của bậc nó phá. Nếu một bậc bị cấp hình dạng khác thì các đẳng
  thức này vỡ.
- Hàm đó khớp `scikit-learn` trên **442 trên 442** ô, mọi ô điểm gần liên tục nằm
  trong 0,006 theo thứ tự dòng, và thiệt hại thật sự tập trung ở các ô nhiều điểm
  trùng, cao hơn 10 lần. Đó là ba phát biểu trung tâm của audit A13, và chúng được
  canh bằng kiểm tra.

---

## 10. Giới hạn

1. Một hạt giống cho mỗi cấu hình, như giai đoạn 1.
2. `cluster_K150` là một định nghĩa dòng, không phải chân lý. Ở K20 phép đánh giá
   không chạy được, ở K300 nó quá nhẹ. Kết luận chính dựa vào một mức ở giữa.
3. Luật bốn gene ở mục 7 là phát hiện hậu nghiệm, chưa được chốt trước.
4. Chưa kiểm trên serovar khác. Toàn bộ vẫn là Typhimurium.
5. Các mô hình torch vẫn huấn luyện trên 85% phần train vì cần validation để chọn
   checkpoint, còn `LR18125_full` dùng 100%. `LR18125_matched` tồn tại chính để
   phép so sánh ghép cặp không bị lệch vì chuyện này.
6. Năm cột ở mục 5 vẫn **chưa được định danh bằng trình tự**. Nay đã biết chúng
   nằm trọn trong tập bộ gen mang `blaCMY-2`, và chỉ trong allele đó, nhưng đó là
   định danh bằng **đồng hành**, không phải bằng trình tự. Câu đúng mức là "đánh
   dấu đúng những bộ gen mang `blaCMY-2`", không phải "là gene `blaCMY-2`".
7. Phép đo chiều chứa ở mục 5 chỉ định vị được **nguyên tố**, không tách được
   gene khỏi các gene nằm cùng nguyên tố. Cột `floR` chẳng hạn nằm đồng thời
   trong `floR`, `tet(A)`, `sul2` và hai allele aminoglycoside, tức cả một đảo
   đa kháng. Riêng với cassette beta lactam thì nó rơi vào đúng một allele, nên
   ở đó phép đo đặc hiệu.
8. Đối chứng dương của phép đo chiều chứa (cặp `floR` với `floR`) **tôi đã xem
   trước khi viết bổ sung A5**, nên nó không còn sức chứng minh, chỉ còn bắt lỗi
   lập trình. Phần chưa biết trước kết quả là đối chứng đặc hiệu và quy tắc 19.
9. Bổ sung A4 dùng một tập chọn-val khoảng 128 bộ gen, quá nhỏ để chọn `k` ổn
   định. Kết luận "không xác nhận" vì vậy đúng với giao thức này, nhưng không
   chứng minh được rằng không có cách cắt cột nào có lợi; nó chỉ nói cách cắt
   **này** không có lợi.
10. Bổ sung A6 dùng đúng một toán tử gộp (hợp) và đúng một cách nhóm không cần
    chú giải (KMeans trên nhúng PPMI). Kết quả 0,0000 nói **cách này** không lấy
    được mức trần, không nói mọi cách gộp đều vô ích. Một phép gộp theo tương
    đồng trình tự vẫn chưa thử được, vì repo không có trình tự theo cột.
11. Mức trần A6 là +0,0053 AP đo trên một lược đồ fold và một mô hình tuyến tính.
    Nó không nói mức trần sẽ vẫn vậy với mô hình khác.
12. Panel 71 allele ở mục 7g **không** đến từ ma trận Roary, nên C1 và C2 là phép
    so về **đầu vào**, không phải về mô hình. Panel cũng chỉ phủ những gene đã có
    tên trong catalog, nên nó không thể phát hiện cơ chế mới; đó là cái giá của
    nó, và pangenome vẫn là nơi duy nhất một cơ chế chưa biết tên có thể xuất
    hiện, dù mục 7g cho thấy trong cohort này nó không xuất hiện.
13. Mục 7h đọc một bảng do người khác công bố. Chú giải trong bảng S3 là chú giải
    của họ, dự án này không tự xác nhận bằng trình tự.
14. Panel ở mục 7g chỉ chứa những allele đã có **tên trong catalog của NCBI**.
    Nó không thể phát hiện một cơ chế chưa có tên, và nó thừa hưởng mọi giới hạn
    của catalog đó, kể cả ngưỡng phát hiện và khả năng bỏ sót allele mới.
15. Tập chọn-val của A9 chỉ khoảng 110 bộ gen, nên `C` và bộ kết hợp xếp tầng được
    khớp trên rất ít ca dương. Bằng chứng là `S3_panel_tuned` không hơn
    `S0_panel`. A9 vì vậy chưa loại trừ được rằng với tập chọn lớn hơn thì một
    trong ba cách sẽ ăn.
16. Phần C của A10 có cỡ nhóm 12 và 14 bộ gen, nên kết quả null của nó **không**
    chứng minh không có cơ chế bị bỏ sót; nó chỉ nói phép sàng lọc này, ở cỡ mẫu
    này, không thấy. Và nó chỉ xét **một cột một lần**, nên một cơ chế cần hai
    gene cùng lúc sẽ lọt qua.
17. A11 chỉ thử **bốn** dụng cụ, và chúng khớp trên một tập chọn khoảng 110 bộ gen
    với 1 đến 12 ca dương. Kết quả "không sửa được" vì vậy đúng với bốn dụng cụ này
    ở cỡ mẫu này; nó không nói không có cách đặt điểm làm việc nào tốt hơn.
18. Phần D của A10 là **đếm, không phải kiểm định**, và bảng per-fold trong đó là
    bảng chẩn đoán. AP theo từng fold bị tỉ lệ dương của fold chi phối nên hai fold
    không so được với nhau.
19. A12 so **đầu vào**, không so kiến trúc trên cùng đầu vào. Panel được cấp chú
    giải determinant mà kiến trúc không được cấp. Câu hỏi "nếu cấp panel cho kiến
    trúc thì sao" **chưa được trả lời**, và nó là một câu hỏi đáng làm.
20. A14 dùng **tham số mặc định của thư viện** cho rừng ngẫu nhiên và boosting,
    cố ý không dò. Kết quả "không có tương tác tìm được" vì vậy đúng với tham số
    mặc định; một mô hình cây được dò tử tế có thể khác, dù bốn lần dò trước trong
    dự án này đều thất bại trên tập chọn nhỏ.
21. A14 chỉ xét tương tác **đôi** ở phần đặc trưng nhân, và cây thì xét tương tác
    bất kỳ nhưng theo kiểu chia trục. Một tương tác ba chiều dạng khác vẫn có thể
    lọt.
22. A16 chỉ kiểm độ bền cho **C1 và C2 của A7**, không kiểm lại A6 hay A9 tới A15 ở
    mức phân cụm hay hạt giống khác. Những mục đó vẫn đứng trên một điều kiện.
23. Giả thuyết ở mục 7p về vì sao thiệt hại của pangenome lớn hơn ở K300 **chưa
    được kiểm**, và nó được ghi rõ là giả thuyết.
24. A15 chạy **một hạt giống** và **một lược đồ** (`L150v`), như mọi lượt torch
    khác của dự án. Và nó cấp cho kiến trúc một đầu vào mà 79% bộ gen chỉ có cột
    mốc, nên nhánh tập hợp thực chất chỉ hoạt động trên 248 bộ gen; kết luận của
    A15 đúng trong chế độ đó, không nói gì về một panel lớn hơn.
25. `A1_shuffle` nhúc nhích lên trên bản thật ở A15 nhưng **không thuốc nào loại
    trừ 0**, nên đó là một chỉ dấu về chiều, không phải một kết quả có ý nghĩa
    thống kê. Câu đúng mức: danh tính allele **không chứng minh được là có giá
    trị** cho nhánh tập hợp, chứ không phải "phá nó thì tốt hơn".
26. Audit A13 **không sửa** hai hàm AP cũ, nên mọi bảng gộp đã có vẫn mang con số
    phụ thuộc thứ tự dòng. Phạm vi đã đo là 0,005 cho mọi mô hình thật, nhưng điều
    đó là một **phép đo**, không phải một bảo đảm cho dữ liệu mới.
27. Mọi kết luận của A6, A7 và A9 đo trên **hồi quy logistic**, không đo lại trên
    kiến trúc torch. Lý do là để cái khác nhau duy nhất giữa các dòng là đặc
    trưng; cái giá là chưa biết một mô hình phi tuyến có đổi bức tranh hay không.

---

## 11. Việc nên làm tiếp

1. ~~Kiểm trên 8 serovar ngoài~~ **đã làm, mục 7b, 10 trên 11 kiểm tra đạt.**
2. ~~Chốt trước việc chọn `k` bằng CV lồng nhau~~ **đã làm, mục 7d, và nó bác bỏ
   phần cải thiện.**
3. ~~Định danh năm cột cassette~~ **làm được một nửa, mục 5: chúng nằm trọn
   trong tập mang `blaCMY-2`.** Phần còn lại vẫn là **BLAST** để nói "là gene
   blaCMY-2" chứ không chỉ "đi cùng blaCMY-2". Cần trình tự, catalog hiện không
   có.
4. **Mở rộng độ phủ đầu vào bằng catalog trình tự**, không qua bộ lọc homology
   STRING, vì nay đã biết bộ lọc đó loại đúng phần tín hiệu.
5. ~~Gộp các cột của cùng một gene thành một đặc trưng, việc đáng làm nhất còn
   lại~~ **đã làm, mục 7f, và nó tự hạ cấp.** Mức trần chỉ +0,0053 AP, và cách
   gộp không cần chú giải lấy được 0,0000. Đừng gọi đây là việc đáng làm nhất
   nữa.
6. ~~Định danh cassette bằng chú giải~~ **đã làm, mục 7h: bảng S3 của chính bài
   báo gốc gọi tên hai trong năm cột.** Phần còn lại vẫn là BLAST nếu muốn một
   phép xác nhận trình tự do dự án tự làm.
7. ~~Kiểm xem kết luận "pangenome không thêm gì" có phải chỉ là hiệu ứng chuẩn
   hoá~~ **đã làm, mục 7i, bổ sung A9: cả ba cách cho pangenome cơ hội công bằng
   đều trượt.**
8. **Việc đáng làm nhất còn lại, sau đêm 17/11: mở rộng panel determinant, không
   mở rộng pangenome.** Mục 7g đo được rằng panel 71 allele hơn 18.125 cột
   0,0500 AP và pangenome không thêm gì vào panel. Hướng có giá trị vì vậy là
   chạy catalog determinant trên nhiều bộ gen hơn và nhiều serovar hơn, không
   phải tinh chỉnh biểu diễn pangenome.
9. ~~Panel sai ở đâu~~ **đã mổ, mục 7j, bổ sung A10.** Phần còn lại đáng làm từ
   mục đó: ~~chỉnh ngưỡng hoặc hiệu chuẩn xác suất cho panel~~ **đã thử, mục 7k,
   bổ sung A11, và cả bốn dụng cụ đều trượt**; còn lại là lặp phép sàng lọc của
   phần C trên cohort lớn hơn, vì ở 12 và 14 ca thì nó không có lực.
10. Câu hỏi còn mở mà panel không trả lời được: **có cơ chế nào chưa có tên trong
   catalog không.** Mục 7g, 7i và 7j nói trong cohort này thì không thấy, và phần
   duy nhất pangenome thêm được chỉ hiện ra dưới phép chia ngẫu nhiên, tức là
   dòng. Nhưng đó là kết luận về cohort này ở cỡ mẫu này, và nó đáng kiểm lại trên
   cohort có tỉ lệ kháng cao hơn.
11. ~~Panel có tương tác mà mô hình tuyến tính bỏ sót không~~ **đã thử, mục 7n,
    bổ sung A14: không, cả ba cách đều trượt.**
12. ~~Cấp panel làm đầu vào cho kiến trúc rồi so với hồi quy logistic trên cùng
    panel~~ **đã làm, mục 7o, bổ sung A15: kiến trúc vẫn kém 0,0176 AP, và ablation
    hoán vị nhúng còn nhúc nhích lên trên bản thật.**
13. Nếu còn muốn theo kiến trúc: nó không thắng mốc tuyến tính ở cả hai giao thức
   đánh giá, và mốc tuyến tính lại thua panel 71 cột, nên lý do để tiếp tục phải
   là cái khác, ví dụ khả năng chuyển serovar khi từ vựng gene đổi.

---

## 12. Tệp

| Nội dung | Tệp |
|---|---|
| Kế hoạch chốt trước, bổ sung A1 tới A7 và A9 tới A16, ghi chú A8 và audit A13, đính chính nguồn gốc panel | `PLAN.md` |
| Cấu trúc cohort, trùng lặp gần | `DIAGNOSTICS_VI.md` |
| Gene quyết định và điểm mù của đồ thị | `DETERMINANTS_VI.md` |
| Phân fold và báo cáo fold | `folds.csv`, `fold_report.txt` |
| Dự đoán từng bộ gen | `predictions_*.csv`, `linear_predictions_*.csv` |
| Chỉ số gộp | `pooled_metrics_*.csv` |
| Chênh ngẫu nhiên trừ theo dòng | `random_minus_lineage_*.csv` |
| Kiểm định ghép cặp | `paired_tests_*.csv` |
| Theo từng fold | `per_fold_*.csv` |
| Trọng số và attention | `lr18125_top_weights.csv`, `geneset_top_genes.csv`, `attention_zscores.csv` |
| Luật bốn gene | `gene_rule_vs_published.csv` |
| Đường cong số cột cần thiết | `parsimony_curve.csv`, `parsimony_k500_vs_full.csv`, `parsimony_selected_k20.csv` |
| Đồng mang của nguyên tố | `cassette_cocarriage.csv` |
| Chọn `k` lồng nhau (A4) | `nested_k_choices.csv`, `nested_k_pooled.csv`, `nested_k_tests.csv`, `nested_k_predictions.csv` |
| Định danh bằng đồng hành (A5) | `annotation_cocarriage.csv`, `annotation_specificity.csv`, `annotation_fragmentation.csv`, `annotation_curve_link.csv` |
| Chốt trước cho cohort ngoài | `PREREGISTRATION_external.md` |
| Kết quả cohort ngoài | `external_rule_check.csv`, `external_prereg_verdicts.csv`, `external_per_serovar.csv` |
| Gộp cột, bổ sung A6 | `merge_pooled.csv`, `merge_tests.csv`, `merge_choices.csv`, `merge_select_curve.csv`, `merge_groups.csv`, `merge_runs.csv`, `merge_predictions.csv` |
| Vì sao gộp không cần chú giải thất bại | `merge_why.csv` |
| Panel 71 allele so với pangenome, bổ sung A7 | `panel_pooled.csv`, `panel_tests.csv`, `panel_runs.csv`, `panel_predictions.csv` |
| Cơ hội công bằng cho pangenome, bổ sung A9 | `fair_pooled.csv`, `fair_tests.csv`, `fair_choices.csv`, `fair_select_curve.csv`, `fair_runs.csv`, `fair_predictions.csv` |
| Độ bền của kết luận panel, bổ sung A16 | `panel_pooled_L300_R300.csv`, `panel_tests_L300_R300.csv`, `panel_pooled_seed7.csv`, `panel_tests_seed7.csv` |
| Kiến trúc trên panel, bổ sung A15 | `panelarch_pooled.csv`, `panelarch_tests.csv`, `panelarch_verdicts.csv`, `panelarch_predictions.csv`, `panelarch_runs.csv` |
| Panel với mô hình phi tuyến, bổ sung A14 | `nonlinear_pooled.csv`, `nonlinear_tests.csv`, `nonlinear_verdicts.csv`, `nonlinear_runs.csv`, `nonlinear_predictions.csv` |
| Kiến trúc so với panel, bổ sung A12 | `arch_vs_panel_tests.csv`, `arch_vs_panel_pooled.csv` |
| Audit average precision, A13 | `audit_ap.csv`, `audit_ap_a7_sensitivity.csv`, `../AUDIT_AP_20261117.md` |
| Điểm làm việc và hiệu chuẩn, bổ sung A11 | `operating_pooled.csv`, `operating_verdicts.csv`, `operating_choices.csv`, `operating_predictions.csv`, `operating_rule44_diagnosis.csv` |
| Giải phẫu lỗi của panel, bổ sung A10 | `panel_error_cases.csv`, `panel_error_pharmacology.csv`, `panel_error_screen.csv`, `panel_error_screen_control.csv`, `panel_error_lineage.csv`, `panel_error_per_fold.csv` |
| Đối chiếu bảng S3 của bài báo gốc, ghi chú A8 | `PAPER_S3_VI.md`, `paper_s3_crosscheck.csv` |
| Đính chính về accuracy của bài báo gốc | `../CORRECTION_20261117.md` |
| Mã nguồn | `code/gr1_lineage/` |
