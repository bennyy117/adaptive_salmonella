# Đêm thứ hai mươi tám (15/12/2026): mở thang MIC ra xem, đợt EI tới EL

> **Hiệu chỉnh, thêm vào cùng đêm sau khi đã viết xong phần dưới.** Bản chốt trước định nghĩa "lưới MIC quan sát được" trên các ô **có nhãn dự án**, mà
> dự án bỏ ô trung gian. Bốn thuốc (AUG, CHL, FOX, TET) vì thế mất hẳn một bậc khỏi lưới, nên hai giá trị thực ra cách nhau hai bậc bị đếm thành kề nhau.
> CHL mất đúng bậc 16, và CHL chính là thuốc duy nhất mà phần dưới gọi là ngoại lệ.
>
> Tính lại trên **lưới đầy** (`part_ei_luoi_day.py`), tức kể cả giá trị chỉ mang ô trung gian: CHL có trung vị **2** và **0,0000** cặp kề nhau, không phải
> trung vị 1 và 0,5522. Gộp bảy thuốc, tỉ lệ kề nhau là **0,0014** chứ không phải 0,0362, và **không một thuốc nào** có trung vị dưới 2.
>
> Nghĩa là **không có ngoại lệ nào cả**. Mọi câu dưới đây nói CHL đi ngược đều là em đọc sai chính định nghĩa của mình. Điểm chấm của EI3 vẫn là trượt vì
> luật đọc đã chốt dùng lưới có nhãn, nhưng lý do trượt không phải CHL khác các thuốc kia, mà là định nghĩa lưới của em thiếu một bậc. Kết luận của đêm
> mạnh hơn chứ không yếu đi: trên thang đo thật, sinh đôi lệch nhãn **chưa bao giờ** kề nhau.
>
> Cohort ngoài có cùng lỗi ấy ở mức nhỏ hơn (AXO mất giá trị 2, TET mất giá trị 8, vì có bộ gen có MIC mà không có nhãn), nhưng tính lại
> (`part_el_luoi_day.py`) thì **không đổi gì**: tỉ lệ kề nhau vẫn 0,0040 và không thuốc nào có trung vị dưới 2. Nên mọi con số của đợt EL ở dưới
> đứng nguyên.

Chốt trước: `PREREGISTRATION_EI.md` tới `_EL.md` trong chính thư mục này, viết xong trước khi chạy dòng mã đầu tiên.
**16 dự đoán, 15 phép thử thật, 5 sai.** Độ tin trung bình 63,3 phần trăm, dự báo 5,5 lần trượt.

## Câu hỏi của đêm nay

Mười bốn đêm vừa rồi em đã chốt rằng phần sai còn lại của luật tra gene là chuyện **nhãn không lặp lại**: hai bộ gen cùng serovar và cùng đúng tập allele
vẫn được gọi khác nhau. Nhưng chưa đêm nào mở **chính giá trị MIC** ra xem. Nếu hai sinh đôi lệch nhãn chỉ vì MIC của chúng nằm hai bên vạch, cách nhau
một bậc pha loãng, thì cái em gọi là nhãn không lặp lại thật ra là nhiễu đo ở sát vạch, và quy trình giao của đêm thứ hai mươi bảy nên thay bằng một luật
rẻ hơn nhiều: đánh dấu mọi ô có MIC sát vạch.

Câu trả lời là **không**. Sinh đôi lệch nhãn cách nhau rất xa trên thang.

## Đợt EI: cặp lệch nhãn cách nhau ba bậc lưới, không phải một

Trên 29.906 cặp sinh đôi lệch nhãn của cohort nội bộ, trung vị khoảng cách là **3 bậc trên lưới MIC quan sát được** (5 lần nhân đôi), và chỉ **3,62 phần
trăm** số cặp kề nhau trên lưới. Ở AXO và TET **không một cặp nào** kề nhau. Bên không kháng nằm ở đáy lưới ở **74,6 phần trăm** số cặp.

| thuốc | lưới MIC | vạch | cặp lệch nhãn | trung vị bậc lưới | tỉ lệ kề nhau |
|---|---|---|---|---|---|
| AMP | 1/2/4/32 | 32 | 10.836 | 3 | 0,0033 |
| AUG | 1/2/4/8/32 | 32 | 923 | 4 | 0,0163 |
| AXO | 0,25/4/8/16/32/64 | 4 | 914 | 3 | 0,0000 |
| CHL | 2/4/8/32 | 32 | 1.820 | 1 | 0,5522 |
| FIS | 16/32/64/128/256 | 256 | 6.369 | 3 | 0,0011 |
| FOX | 1/2/4/8/32 | 32 | 913 | 3 | 0,0230 |
| TET | 4/16/32 | 16 | 8.131 | 2 | 0,0000 |

- **EI1 đạt** (tin 85): trung vị gộp 3,0, cần từ 2.
- **EI2 đạt** (tin 70): tỉ lệ kề nhau 0,0362, cần dưới 0,25.
- **EI3 trượt** (tin 60): em đoán cả bảy thuốc đều có trung vị từ 2; sáu thuốc đạt, **CHL thì không** (trung vị 1, và 55 phần trăm số cặp kề nhau). CHL
  là thuốc duy nhất mà lệch nhãn trông giống nhiễu đo ở sát vạch.
- **EI4 đạt** (tin 60): bên không kháng nằm ở đáy lưới 0,7459 số cặp, cần trên 0,60.

### Phần làm sau: nhãn là hàm của MIC, trừ đúng hai ô

Đợt EI thấy 14 cặp FIS lệch nhãn mà **khoảng cách bằng không**, tức cùng đúng một giá trị MIC. Phần làm sau (`part_ei_cung_mic.py`) đi tìm hết: trong cả
bảy thuốc và 1.167 bộ gen, chỉ có **một** giá trị MIC mang cả hai nhãn, là FIS ở 256, nơi 207 bộ gen được gọi kháng và **2** bộ gen được gọi không kháng.
Không tách được theo năm (cả hai nhóm đều có 2015 và 2022). Vạch của sáu thuốc còn lại đứng yên suốt tám năm; AXO và TET thì vạch quan sát được nhảy theo
năm vì có năm không có ca nào ở giá trị thấp.

Nghĩa là nhãn dự án gần như đúng bằng một phép so MIC với một ngưỡng cố định, và **toàn bộ** chuyện sinh đôi lệch nhãn là chuyện MIC đo ra khác nhau, trừ
hai ô. Chủng đem đo thật sự có MIC khác, cách nhau nhiều lần nhân đôi. Đó không phải nhiễu đọc đĩa.

## Đợt EJ: cờ MIC sát vạch không thay được cờ sinh đôi

| cờ | ô đánh dấu | tỉ lệ ô | ô sai bắt được | giá (đo lại mỗi ô sai) |
|---|---|---|---|---|
| MIC sát vạch | 3.404 | 0,4214 | 33 | 103,2 |
| sinh đôi (bản hạn chế) | 48 | 0,0059 | 9 | 5,3 |
| hợp hai cờ | 3.422 | 0,4236 | 35 | 97,8 |

- **EJ1 trượt** (tin 72). Em viết "bắt ít ô sai hơn, ở ngân sách không lớn hơn". Cờ MIC bắt **nhiều** ô sai hơn (33 so với 9) nhưng ngân sách lớn gấp
  **bảy mươi lần**, nên mệnh đề như đã viết sai. Câu em định hỏi thì vẫn đúng, và phần làm sau trả lời nó cho đàng hoàng.
- **EJ2 đạt** (tin 70): cờ MIC đánh dấu 42,1 phần trăm số ô.
- **EJ3 đạt** (tin 60): 26 ô sai chỉ cờ MIC bắt được.
- **EJ4 đạt** (tin 30): hợp bắt hơn riêng cờ sinh đôi 26 ô sai, cần từ 3. Đây là dự đoán em tin thấp nhất của đêm và nó đạt dễ dàng, vì cờ MIC rộng quá.

### Phần làm sau: ở đúng cùng ngân sách

Bốc ngẫu nhiên 48 ô từ 3.404 ô mà cờ MIC đánh dấu, 5.000 lần: trung bình bắt được **0,469** ô sai, trung vị 0, phân vị 95 là 2, và **không một lần nào**
trong 5.000 lần bắt được 9 ô sai như cờ sinh đôi. Muốn bắt 9 ô sai, cờ MIC cần chừng **928** lần đo lại, gấp 19 lần cờ sinh đôi.

Lý do nằm ở chỗ NARMS kiểm duyệt thang: TET chỉ còn ba giá trị 4/16/32, nên "sát vạch" ôm 83,6 phần trăm số ô; AXO còn tệ hơn, 94,1 phần trăm. Khái niệm
"sát vạch" gần như mất nghĩa trên một thang đã bị ép lại.

## Đợt EK: ô bị bỏ sót không phải kháng yếu, mà kháng mạnh

- **EK1 trượt** (tin 78) và **EK3 trượt** (tin 65), cả hai vì cùng một lý do cấu trúc: thang MIC bị ép đến mức **mọi** thuốc đều có trung vị hạng của ô bỏ
  sót **bằng đúng** trung vị của ô gọi đúng. Không có độ phân giải để phép so chạy. Đáng lẽ em phải đếm số giá trị MIC mang nhãn kháng trước khi chốt hai
  câu ấy.
- **EK2 không phải phép thử** (tin 62). Con số thô là 0,7368 số ô bỏ sót nằm đúng ở vạch, nghe như đạt. Nhưng **năm trên bảy** thuốc chỉ có **đúng một**
  giá trị MIC mang nhãn kháng, nên câu "nằm ở vạch" là tất yếu, không phải phép thử. Em không chấm nó là đạt. Và nếu chỉ chấm trên hai thuốc mà câu hỏi
  còn nghĩa (AXO và TET) thì nó **trượt**: **0 trên 10** ô bỏ sót nằm ở vạch, còn **9 trên 10** nằm ở **đỉnh** thang.
- **EK4 đạt** (tin 55): ô báo nhầm nằm ở giá trị không kháng cao nhất 0,4545, so với 0,3831 ở mọi ô không kháng.

Phần có nội dung là chỗ EK2 bị loại: ở hai thuốc mà thang còn phân giải, chín trên mười ô mà luật bỏ sót nằm ở **giá trị MIC cao nhất**. Chúng là chủng
kháng mạnh mà luật không tìm thấy cơ chế, không phải chủng kháng yếu nằm sát vạch.

## Đợt EL: cohort ngoài, tám serovar, cùng một kết luận

Dùng 19.210 bản ghi MIC đo thật của cohort ngoài, 2.970 cặp sinh đôi lệch nhãn có MIC cả hai bên:

- **EL1 đạt** (tin 70): trung vị khoảng cách bậc lưới **3,0**, đúng kết luận của đợt EI, lần này trên tám serovar.
- **EL2 trượt** (tin 55): em đoán cohort ngoài có nhiều cặp kề nhau hơn; thực tế **0,0040** so với **0,0362** của nội bộ, tức ít hơn chín lần.
- **EL3 đạt** (tin 60): 2.970 cặp, cần từ 500.
- **EL4 đạt** (tin 60): bỏ điều kiện serovar làm tỉ lệ cặp lệch nhãn **tăng** từ 0,00862 lên 0,00983, nên điều kiện ấy đáng giữ. Nhưng phải nói cho đúng
  mức: nó chỉ tăng 14 phần trăm tương đối, và bỏ serovar thì số cặp phải xét tăng thêm 538.627. Điều kiện serovar đáng giữ, nhưng không phải vì nó gánh
  phần lớn công việc.

CHL và AUG không có **một** cặp lệch nhãn nào ở cohort ngoài. CHL lại đúng là thuốc duy nhất mà cohort nội bộ cho thấy lệch nhãn kiểu sát vạch.

## Em đoán sai ở đâu

- **EK1 và EK3**: em chốt hai phép so trung vị trên một thang mà em chưa đếm xem nó còn mấy bậc. Thang bị kiểm duyệt đến mức ô bỏ sót và ô gọi đúng có
  cùng trung vị hạng ở **cả bảy** thuốc. Đây lại là lỗi "đếm số đơn vị trước khi chốt" lần thứ tư, và lần này đơn vị không phải số ca mà là **số bậc của
  thang đo**.
- **EJ1**: em viết một mệnh đề nối hai điều kiện bằng "và", rồi một điều kiện đúng còn điều kiện kia sai. Mệnh đề nối phải được chốt sao cho mỗi vế trả
  lời được riêng.
- **EI3**: em đoán cả bảy thuốc cùng một chiều; CHL đi ngược.
- **EL2**: em đoán cohort ngoài nhiễu hơn; nó sạch hơn chín lần.

## Kết luận của đêm

Nhãn dự án gần như đúng bằng MIC so với một ngưỡng cố định, lệch đúng hai ô trong 8.078 ô. Sinh đôi lệch nhãn lệch nhau **ba bậc lưới**, không phải một,
ở cả hai cohort. Ô mà luật bỏ sót là ô kháng **mạnh**, không phải kháng yếu. Cộng với đêm thứ hai mươi sáu (ca bỏ sót thiếu 10 kb DNA so với sinh đôi),
cách đọc còn lại chỉ có một: **chủng đem đo không phải chủng đã giải trình tự**, hoặc bản lắp ráp thiếu đoạn mang gene.

Quy trình giao của đêm thứ hai mươi bảy không đổi. Cờ MIC sát vạch rẻ hơn về mặt dữ liệu nhưng đắt hơn 19 lần về số lần đo lại, và điều kiện serovar
trong định nghĩa sinh đôi vẫn đáng giữ.

## Phép tính lại độc lập

`code/gr1_catalog/verify.py` nay chạy **818 phép kiểm** và in `TAT CA KHOP`. Khối của đêm này đọc MIC thẳng từ `source_samples.csv` và tự ánh xạ khóa,
không qua `common.load()`, rồi đếm cặp sinh đôi bằng cách liệt kê từng cặp cho ba thuốc ít cặp nhất thay vì nhân hai bảng đếm. Nó cũng kiểm lại phần hiệu
chỉnh: bốn bậc bị mất đều chỉ mang ô trung gian. Console: `results/gr1_era_20261215/verify_console.txt`.

Một việc sửa trong chính công cụ: hàm `check` trước đây chỉ trừ được số, nên một phép kiểm so chuỗi làm cả lượt chạy chết giữa chừng mà không in dòng kết
quả nào. Nay nó rơi về phép bằng khi không trừ được.
