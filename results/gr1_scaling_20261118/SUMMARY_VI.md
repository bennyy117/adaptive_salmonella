> **Đính chính 29/11/2026:** các kết quả trên "toàn bộ nhãn" của cohort ngoài trong tệp này dùng nhãn mà 75,9% là dự đoán của mô hình XGBoost của BV-BRC, không phải đo; nhóm "(unknown)" / "nhãn trộn phương pháp" chính là nhóm đó. Kết quả trên nhãn broth không bị ảnh hưởng. Xem `results/SUMMARY_20261129_VI.md`.

# Mở rộng cohort có đáng không: đường cong trả lời, và nó bác bỏ một nửa khuyến nghị của chính em

Chạy ngày 18/11/2026 theo `PREREGISTRATION.md` chốt trước, kèm hai bổ sung cũng
viết trước khi khớp mô hình lần nào. Kết quả chính đã công bố ở
`../gr1_gcn/geneset_20261115/` và `../gr1_gcn/lineage_20261116/` **không bị thay
thế**; đây là một câu hỏi khác, báo cáo riêng.

Câu hỏi: `lineage_20261116/SUMMARY_VI.md` mục 11 điểm 8, do chính em viết, nói
*việc đáng làm nhất còn lại là mở rộng panel determinant trên nhiều bộ gen hơn và
nhiều serovar hơn*. Đó là một phát biểu về lợi tức của việc thu thêm dữ liệu, nên
đo được bằng một đường cong, **trước khi** anh bỏ công thu dữ liệu thật.

---

## 1. Chín kết luận

**Một. Nửa "thu thêm bộ gen" của khuyến nghị bị bác bỏ.** Trên 39 ô giữ lại một
serovar, dùng **toàn bộ 2.334 bộ gen** huấn luyện chỉ hơn dùng **700 bộ gen** đúng
**0,0078 AP**, khoảng tin cậy 0,0018 tới 0,0174. Dự đoán P1 của em là dưới 0,02 và
nó đúng. Đường cong gần như phẳng từ mốc 700 trở đi.

**Hai. Nửa "thu thêm serovar" thì sống, và sống mạnh.** Ở **ngân sách bộ gen cố
định N = 200**, lấy từ **7 serovar** cho AP **0,9285**, lấy từ **1 serovar** cho
**0,8657**. Chênh **0,0628**, khoảng tin cậy 0,0341 tới 0,0941, p 0,0002. Dự đoán
P2 của em là ít nhất 0,05 và nó đúng.

**Ba. Và đây là con số đáng nhớ nhất: đa dạng thay thế được số lượng.** **175 bộ
gen rút từ 7 serovar** đạt AP 0,9214, tức **96,9 phần trăm** mức mà **2.334 bộ
gen** đạt được (0,9509). Còn **200 bộ gen rút từ 1 serovar** chỉ đạt 91,0 phần
trăm. Nói cách khác, mười ba lần dữ liệu mua được 3 phần trăm AP, còn đổi từ một
serovar sang bảy serovar mua được 6 phần trăm với **ít dữ liệu hơn**.

**Bốn. Nhưng bão hoà chỉ đúng cho xếp hạng, không đúng cho ngưỡng quyết định.**
Đi từ 175 lên toàn bộ dữ liệu chỉ thêm 0,0295 AP, nhưng thêm **0,1249 F1** và
giảm **VME 0,1655**, từ 0,3027 xuống 0,1372. Nghĩa là **chỉ số lâm sàng tốn dữ
liệu gấp mấy lần chỉ số xếp hạng.** Ai đọc kết luận Một thành "dữ liệu thêm là vô
dụng" thì đã đọc sai: với lỗi bỏ sót ca kháng, dữ liệu thêm vẫn mua được nhiều.

**Năm. Đặc trưng determinant gần như bất biến theo serovar.** Trần đo bằng CV 5
lần **bên trong chính serovar bị giữ lại** là AP 0,9519; mô hình **chưa từng thấy
serovar đó** đạt 0,9509. Chênh **0,0010**, khoảng tin cậy −0,0079 tới 0,0109,
p 0,85. Dự đoán P4 đúng, và đúng mạnh hơn mức em dám đoán: mất mát khi ra ngoài
serovar không phải là nhỏ, mà là **không đo được**. Bỏ CHL và FIS ra thì chênh còn
−0,0037, tức là ngoài serovar còn nhúc nhích tốt hơn trong serovar.

**Sáu. Mô hình học hơn luật tra catalog 0,1600 AP, nhưng 60 phần trăm phần hơn đó
đến từ hai thuốc có vấn đề về chú giải và về nhãn.** Bỏ CHL và FIS ra thì phần hơn
tụt từ 0,1600 xuống **0,0647**. Phải nói kèm điều này mỗi lần nhắc con số 0,1600.

**Bảy. Cohort ngoài có hai chỗ catalog không nhìn thấy ca kháng, và hai chỗ đó
khác bản chất nhau.** FIS: độ nhạy catalog **0,2032** trên toàn bộ nhãn và
**0,0000** trên tập con nhãn broth MIC, tức là **lỗ hổng phát hiện thật**, khớp
đúng kết luận đã chốt ở `../NEWGAP_DARKMATTER.md`. CHL: **0,4867** trên toàn bộ
nhãn nhưng **1,0000** trên nhãn broth MIC, dồn hết vào Anatum (0,036 trên 112 ca)
và Enteritidis (0,055 trên 73 ca), tức là **artifact nhãn trộn phương pháp**, cùng
dạng với artifact Anatum NAL mà dự án đã bắt được một lần. Đây là phát hiện mới:
trước đây CHL được báo là 0,976, nhưng con số đó đo trên tập broth 41 ca.

**Tám. Lỗ hổng phát hiện ở cohort HUẤN LUYỆN truyền thành lỗi bỏ sót ở cohort
ĐÍCH, và đo được bằng trọng số.** Mô hình huấn luyện ở cohort ngoài gán cho họ
`sul` trọng số **0,493**; mô hình huấn luyện trên chính Typhimurium gán
**5,063**, gấp hơn mười lần. Vì ở cohort ngoài `sul` chỉ được gọi tên ở 4,7 phần
trăm bộ gen, còn nội bộ là 17,3 phần trăm. Hệ quả: mô hình học từ ngoài vẫn **xếp
hạng** tốt trên Typhimurium (AP 0,9399 cho FIS) nhưng **bỏ sót 82,1 phần trăm ca
kháng** ở ngưỡng 0,5. Một lỗ hổng chú giải trong dữ liệu huấn luyện không làm hỏng
thứ tự, nó làm hỏng ngưỡng.

**Chín. Chiều ngược lại cũng chạy, và đây là phát biểu về giá trị ngoại của chính
cohort bài báo gốc.** Một mô hình **chưa từng thấy một bộ gen Typhimurium nào**,
huấn luyện trên 2.675 bộ gen của 8 serovar khác, đạt AP trung bình **0,9623** trên
cả 1.167 bộ gen Typhimurium, so với **0,9699** của CV 5 lần **bên trong** chính
cohort đó. Trần trong cohort chỉ mua thêm **0,0076 AP**.

---

## 2. Một lỗi dữ liệu bắt được trước khi khớp mô hình lần nào

Ba bảng cohort ngoài được đọc bằng `pd.read_csv(..., index_col=0)` ở mọi script
của nhánh trình tự. Khoá `genome_id` vì vậy bị phân tích thành `float64`, nên
`149539.349` và `149539.3490` **sập vào cùng một khoá**. Có **13 lần sập, 26
dòng**, và chúng là những bộ gen **thật sự khác nhau**: khác MLST, khác vùng địa
lý, khác năm, khác hồ sơ determinant.

Em đã kiểm xem lỗi này có làm lệch con số **đã công bố** ở mục 7b của
`lineage_20261116/SUMMARY_VI.md` hay không, bằng cách tính lại toàn bộ 15 ô
determinant nhân thuốc theo cả hai cách đọc khoá:

**Không lệch một chữ số thập phân nào**, cả precision lẫn recall, cả 15 ô. Lý do:
ba tệp được ghi từ cùng một danh sách khoá nên hai bản sao nằm cùng thứ tự ở cả ba
tệp, và phép `.loc` tình cờ vẫn khớp hàng. Lỗi là **lỗi ngủ**, không phải lỗi đang
cắn. Chỗ duy nhất nó đã cắn là **số đếm**: `external_check.py` in ra 2.662 bộ gen
trong khi cohort thật có **2.675**.

Lượt chạy này đọc khoá bằng `dtype=str` nên không còn sập, và
`code/gr1_scaling/cohort.py` có một `assert` chặn khoá trùng. Em **không sửa** các
script cũ của nhánh trình tự, vì sửa chúng là thay đổi đường chạy của kết quả đã
công bố; việc đó cần anh quyết.

---

## 3. Đường cong, số đầy đủ

Nhánh B, mỗi mức đều dùng **cả 7 serovar cho**, chỉ đổi số bộ gen. Trung bình trên
39 ô, 5 hạt giống mỗi ô.

| số bộ gen huấn luyện | AP | F1 | VME |
|---:|---:|---:|---:|
| 175 | 0,9214 | 0,7442 | 0,3027 |
| 350 | 0,9336 | 0,8345 | 0,1919 |
| 700 | 0,9431 | 0,8463 | 0,1724 |
| 1.400 | 0,9496 | 0,8602 | 0,1522 |
| 2.334, tất cả | 0,9509 | 0,8691 | 0,1372 |

Nhánh A, **ngân sách cố định 200 bộ gen**, chỉ đổi số serovar cho.

| số serovar cho | số bộ gen | AP | F1 | VME |
|---:|---:|---:|---:|---:|
| 1 | 200 | 0,8657 | 0,6631 | 0,3696 |
| 2 | 200 | 0,8729 | — | — |
| 4 | 200 | 0,9279 | — | — |
| 7 | 196 | 0,9285 | 0,7800 | 0,2658 |

Đa dạng **cũng bão hoà**, và bão hoà sớm hơn: gần như toàn bộ phần lợi đã có ở
**K = 4**, từ 4 lên 7 serovar chỉ thêm 0,0006.

Ba mốc tham chiếu, cùng 39 ô:

| mốc | AP | F1 | VME |
|---|---:|---:|---:|
| trần CV bên trong serovar giữ lại | 0,9519 | 0,9043 | 0,1190 |
| luật tra catalog, không huấn luyện | 0,7908 | 0,7899 | 0,2073 |
| chứng âm theo tỉ lệ nền | 0,2334 | 0,0581 | 0,9231 |

**Một phép tự kiểm:** hai nhánh chồng nhau ở một góc, vì nhánh A ở K = 7 lấy 196
bộ gen từ 7 serovar, còn nhánh B ở mức 175 lấy 175 bộ gen cũng từ 7 serovar. Hai
con số là 0,9285 và 0,9214, lệch 0,0071 đúng theo chiều số bộ gen. Hai nhánh được
dựng độc lập nên đây là một phép kiểm tra chéo, không phải trùng lặp.

---

## 4. Dự đoán nào của em sai

**P3 sai một nửa.** Em đoán luật tra catalog sẽ **thắng** mô hình học ở FOX và
AMP. Thực tế: ở FOX hai bên **hoà** (0,9954 so với 0,9956, chênh −0,0002), ở AMP
luật **thua** 0,0940. Phần đúng là FIS: luật thua 0,6285, và thua vì đúng cái lý
do em viết trước, lỗ hổng `sul`.

Đây là lần dự đoán sai thứ ba của em trong giai đoạn 2, cộng với hai lần ở
`lineage_20261116`.

**Một chỗ phép thử của em không đủ lực, và em không nới biên cho nó qua.** Quy tắc
chốt trước đòi khoảng tin cậy loại trừ 0 **và** Holm trên 7 thuốc. Theo đúng quy
tắc đó, **không thuốc nào** có phần hơn được chứng minh, kể cả FIS với chênh
0,6285. Nguyên nhân là phép đảo dấu ghép cặp trên 4 tới 8 ô có **sàn**: với 4 ô p
không thể nhỏ hơn 0,125, với 8 ô không thể nhỏ hơn 0,0078, nên Holm trên 7 thuốc
gần như không thể vượt qua. Em ghi sàn đó thành một cột `p_floor` trong
`per_drug_rule.csv` để người đọc thấy ngay, và kết luận đúng là **chưa chứng minh
được ở mức từng thuốc**, không phải **bằng nhau**. Lực nằm ở phép so gộp 39 ô.

**Một lựa chọn kỹ thuật em đã sửa giữa đường, và vì sao.** Phép đảo dấu ban đầu
bốc dấu ngẫu nhiên 10.000 lần; với 4 tới 8 ô thì p dao động quanh giá trị đúng và
có thể **tụt xuống dưới sàn**, tức báo một mức ý nghĩa không tồn tại. Đã đổi sang
**liệt kê đủ** mọi tổ hợp dấu khi số ô không quá 20. Một kiểm tra đơn vị canh
đúng chỗ này.

---

## 5. Phép thử độ bền

**Hai không gian đặc trưng cho cùng kết luận.** Chạy lại toàn bộ hai nhánh trên
31 cột họ và trên 59 cột lớp thô: cả bốn phán xử P1, P2, P4 và phép so học với
luật **trùng dấu và trùng kết luận** ở cả hai không gian. Theo quy tắc chốt trước,
nếu hai không gian lệch nhau thì phải gọi là chưa chứng minh được; chúng không
lệch.

**Bỏ các ô nghi ngờ thì phán xử vẫn sống.** Bỏ 2 ô nhãn bẩn (CHL ở Anatum và
Enteritidis): P1 0,0084, P2 0,0545, P4 0,0010. Bỏ hẳn cả CHL và FIS, còn 28 ô:
P1 0,0046, P2 0,0701, P4 −0,0037. Không phán xử nào đổi chiều.

**CIP không đánh giá được ngoài serovar trong cohort này, và đó là một kết luận
chứ không phải một lỗi.** Cả 84 ca kháng CIP đều thuộc Kentucky, nên giữ Kentucky
lại thì tập huấn luyện không còn một ca kháng nào. 46 lượt bị bỏ đều thuộc CIP và
một lượt NAL, không lượt nào thuộc 7 thuốc chính.

**14 kiểm tra đơn vị đạt**, trong đó có kiểm tra rằng khoá không sập thành float,
rằng không bộ gen nào vừa ở tập huấn luyện vừa ở tập kiểm thử, rằng mốc luật đọc
từ cùng một không gian ở cả hai lượt, và rằng lỗi khoá trùng không đổi con số đã
công bố.

---

## 6. Phép thử phụ: cohort nội bộ làm serovar thứ chín

**Cảnh báo bắt buộc:** Typhimurium nội bộ dùng pipeline chú giải NARMS, 8 serovar
ngoài dùng NDARO. Mọi con số dưới đây vì vậy **lẫn "thêm một serovar" với "thêm
một pipeline khác"**, nên không phải phép đo về serovar.

**(a) Thêm 1.167 bộ gen Typhimurium vào tập cho: +0,0014 AP**, âm ở 12 trong 39 ô.
Khớp với kết luận Một: cohort đã bão hoà, thêm một serovar nữa không đổi gì. Chỗ
xấu nhất là FIS, −0,0202, vì Typhimurium mang chú giải `sul` dày hơn nên trộn vào
làm lệch trọng số theo hướng ngược.

**(b) Giữ Typhimurium lại hoàn toàn, huấn luyện trên 8 serovar ngoài:**

| thuốc | n | ca kháng | AP chuyển vào | AP luật | AP trần trong cohort | F1 chuyển vào | VME chuyển vào |
|---|---:|---:|---:|---:|---:|---:|---:|
| AMP | 1.167 | 199 | 0,9476 | 0,9450 | 0,9515 | 0,7078 | 0,4523 |
| AUG | 1.099 | 71 | 0,9746 | 0,9341 | 0,9799 | 0,9635 | 0,0704 |
| AXO | 1.167 | 71 | 0,9710 | 0,9597 | 0,9831 | 0,9481 | 0,0986 |
| CHL | 1.156 | 115 | 0,9811 | 0,9765 | 0,9778 | 0,9780 | 0,0348 |
| FIS | 1.167 | 207 | 0,9399 | 0,9539 | 0,9679 | 0,3033 | 0,8213 |
| FOX | 1.159 | 63 | 0,9700 | 0,9700 | 0,9700 | 0,9839 | 0,0317 |
| TET | 1.163 | 195 | 0,9522 | 0,9522 | 0,9589 | 0,9711 | 0,0513 |
| **trung bình** | | | **0,9623** | **0,9559** | **0,9699** | | |

Đọc bảng này phải đọc **cả hai cột cuối**. Xếp hạng chuyển vào gần như không mất
gì, nhưng **ngưỡng 0,5 thì chuyển vào rất tệ ở FIS (VME 0,82) và ở AMP (VME
0,45)**. Đây chính là kết luận Tám: lỗ hổng chú giải ở cohort huấn luyện phá
ngưỡng chứ không phá thứ tự.

Và một cảnh báo thứ hai về cột `AP luật` là 0,9559 trên cohort nội bộ: determinant
nội bộ lấy từ cột `Resistance Determinants` của **chính bảng mẫu NARMS đã cho ra
nhãn**. Hai cột khác nhau, nhưng do cùng một phòng thí nghiệm sinh ra, nên con số
gần hoàn hảo này có thể phản ánh **chất lượng chú giải của bảng đó** chứ không chỉ
sinh học. Đây cũng là một lời giải thích khả dĩ cho việc panel 71 allele hơn
18.125 cột pangenome 0,0500 AP ở mục 7g của `lineage_20261116`: panel có thể là
một **đáp án đã được chú giải sẵn**.

---

## 7. Khuyến nghị thay cho mục 11 điểm 8 của báo cáo 17/11

Câu cũ: *mở rộng panel determinant trên nhiều bộ gen hơn và nhiều serovar hơn.*

Câu mới, theo đúng những gì đo được:

1. **Đừng thu thêm bộ gen của serovar đã có.** Từ 700 lên 2.334 bộ gen mua được
   0,0078 AP. Nếu mục tiêu là VME thì vẫn còn mua được một ít, 0,0352 từ mốc 700,
   nên câu chính xác là "thu thêm bộ gen chỉ đáng khi chỉ số đích là lỗi bỏ sót,
   không đáng khi chỉ số đích là xếp hạng".
2. **Thu thêm serovar thì đáng, nhưng chỉ tới khoảng bốn serovar.** Từ 1 lên 4
   serovar mua được 0,0622 AP; từ 4 lên 7 mua được 0,0006.
3. **Việc đáng làm nhất bây giờ không phải thu thêm bộ gen mà là chạy lại chú giải
   determinant.** Nút cổ chai đo được là `sul` bị gọi tên ở 4,7 phần trăm bộ gen
   ngoài so với 17,3 phần trăm nội bộ, và hệ quả là VME 0,82 khi chuyển mô hình.
   `../NEWGAP_DARKMATTER.md` đã chỉ sẵn cách chữa, đếm số copy DHPS hoặc chạy lại
   AMRFinderPlus bản mới. Đây là việc **sửa chú giải**, không phải việc **thu dữ
   liệu**.
4. **Và trước khi báo bất cứ con số nào trên cohort ngoài, phải lọc nhãn theo
   phương pháp AST.** CHL ở Anatum và Enteritidis là nhãn bẩn, không phải sinh
   học.

---

## 8. Những phát biểu KHÔNG được nói từ lượt chạy này

- **Không** được nói "dữ liệu thêm là vô ích". Nó vô ích cho AP từ mốc 700, nhưng
  nó vẫn giảm VME, và VME là lỗi quan trọng trên lâm sàng.
- **Không** được nói "mô hình học hơn luật tra catalog 0,1600 AP" mà không nói
  kèm rằng bỏ CHL và FIS ra thì phần hơn còn 0,0647.
- **Không** được nói "mô hình học hơn luật ở thuốc X". Theo quy tắc chốt trước,
  không thuốc nào đạt, và lý do là thiếu lực chứ không phải bằng nhau.
- **Không** được nói "thêm Typhimurium vào không giúp gì, vậy serovar thứ chín là
  vô ích". Phép đó lẫn với pipeline chú giải.
- **Không** được nói "determinant bất biến theo serovar" mà bỏ cột VME. Xếp hạng
  bất biến; ngưỡng thì không.
- **Không** được dùng lượt chạy này để nói gì về kiến trúc tập gene hay nhánh đồ
  thị. Lượt này không chạy mô hình nào trong hai nhánh đó.

---

## 9. Tệp và cách chạy lại

Mã nguồn ở `code/gr1_scaling/`, đều chạy bằng `.venv-string`:

| bước | câu lệnh |
|---|---|
| mô tả cohort | `.venv-string/bin/python code/gr1_scaling/cohort.py` |
| hai nhánh, không gian họ | `.venv-string/bin/python code/gr1_scaling/run_scaling.py family` |
| hai nhánh, không gian thô | `.venv-string/bin/python code/gr1_scaling/run_scaling.py raw` |
| tổng hợp và phán xử | `.venv-string/bin/python code/gr1_scaling/summarise.py` |
| đường cong VME | `.venv-string/bin/python code/gr1_scaling/vme_curve.py` |
| độ bền khi bỏ ô nghi ngờ | `.venv-string/bin/python code/gr1_scaling/sensitivity.py` |
| cohort nội bộ, mục 6 | `.venv-string/bin/python code/gr1_scaling/run_internal.py` |
| chẩn đoán FIS | `.venv-string/bin/python code/gr1_scaling/diagnose_fis.py` |
| nhãn bẩn hay lỗ hổng thật | `.venv-string/bin/python code/gr1_scaling/check_label_artifact.py` |
| audit lỗi khoá trùng | `.venv-string/bin/python code/gr1_scaling/audit_dup_ids.py` |
| kiểm tra đơn vị | `.venv-string/bin/python code/gr1_scaling/test_scaling.py` |

Bảng số ở `results/gr1_scaling_20261118/`: `curve_family.csv`, `curve_raw.csv`,
`reference_family.csv`, `reference_raw.csv`, `curve_summary.csv`, `verdicts.csv`,
`per_drug_rule.csv`, `vme_curve.csv`, `vme_curve_diff.csv`, `sensitivity.csv`,
`internal_secondary.csv`, `catalog_sensitivity.csv`, `family_weights.csv`,
`label_artifact_check.csv`, `audit_dup_ids.csv`, `summary_console.txt`.
