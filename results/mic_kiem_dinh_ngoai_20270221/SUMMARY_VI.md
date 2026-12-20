# Đợt HAG: kiểm định ngoài, mù, trên mười serovar mà cohort chưa từng thấy

Viết 19:24 ngày 14/12/2026 (giờ máy), sửa tới 19:45 sau chẩn đoán hậu nghiệm (ghi ở cuối tệp). Đêm 91.
Chốt trước: `PREREGISTRATION_HAG.md`, viết 19:14, trước
khi có bất kỳ con số nào của mô hình trên bộ gen serovar mới. Bảng chấm: `cham_hag.txt`. Kiểm số
độc lập: `verify_hag.py`, in `TAT CA KHOP`.

## Câu trả lời ngắn

Đợt này nhắm vào giới hạn thứ nhất của bản thảo thứ hai, "một cohort, tám dòng". Em khớp đường ống
khuyến nghị trên đủ tám serovar rồi đem áp, không sửa gì, cho mười serovar nó chưa từng thấy: 82 ô
serovar nhân thuốc, 11.764 quan sát đo chính xác.

1. **Độ phủ chuyển được.** Trung bình theo ô là **0,9264**, gần như trùng con số của chính nó khi bỏ
   một serovar trong cohort (0,9304 qua khung này, 0,926 ở đợt HY). Chia đôi chuẩn tụt xuống
   **0,8758**. Chỉ 3 trên 82 ô nằm dưới mức thấp nhất mà chính thuốc ấy từng có khi bỏ một serovar
   trong cohort (cột `phu_rong` của đợt HR).
2. **Bỏ sót không chuyển nguyên vẹn.** Gộp lại là 49 trên 1.065 ca kháng, tức **0,0460**, đạt vạch
   0,05. Nhưng đạt là **nhờ Typhimurium**: bỏ Typhimurium thì còn 34 trên 302, tức **0,1126**, gấp
   gần năm lần mức 0,0238 của chính đường ống khi bỏ một serovar trong cohort. Khoảng cách với chia
   đôi chuẩn cũng co lại: 49 so với 60 ca, trong khi ở cohort là 0,0122 so với 0,1167.
3. **Dám quyết rơi.** 0,6826, dưới vạch 0,70. Phần rơi tập trung ở Typhimurium (0,5083; bỏ
   Typhimurium thì 0,8039). Chẩn đoán hậu nghiệm chỉ ra thủ phạm: **mảnh trọng số tỉ số mật độ**. Tắt
   riêng nó thì dám quyết lên 0,7919 mà bỏ sót chỉ thêm đúng một ca (50 so với 49). Cái nó mua được là
   độ phủ: tắt nó thì độ phủ theo ô còn 0,9078, và ở Typhimurium tụt từ 0,9344 xuống 0,8534.

Chấm: **11 đạt, 2 trượt**, không cái nào "không phải phép thử", trên 13 dự đoán. Dự kiến sai 4,75,
sai thật 2. Đợt này em **dè dặt quá**: độ tin trung bình 63,5, tỉ lệ đạt 0,8462.

## Dữ liệu, và hai cái bẫy đã chặn

- Lấy `genome_amr` của BV-BRC, taxon 590, `evidence` đúng bằng `Laboratory Method`, đơn vị mg/L,
  **lọc ngay trong câu truy vấn**, giữ cột `evidence` trong tệp (`hag_amr_lab_raw.csv`). Được
  **83.241** bản ghi, đúng bằng `numFound`, 83.241 mã bản ghi duy nhất, phân trang có `sort(+id)` và
  đối chiếu số dòng từng trang, nên một lần đọc rỗng không thể cắt cụt dữ liệu mà không ai biết.
- **5.276** bộ gen, không bộ gen nào thiếu metadata. 91 cặp (bộ gen, thuốc) có bản ghi mâu thuẫn, bỏ
  cả 182 bản ghi ấy; giữ 46.970 cặp. 1.450 bộ gen đã nằm trong cohort cũ, 2.413 thuộc tám serovar cũ,
  169 trùng biosample: đều bỏ khỏi tập mới.
- **Gộp serovar**, quyết trước khi đếm: Typhimurium gộp var. 5- và var. Copenhagen (cùng serovar,
  chỉ mất kháng nguyên O5); ba cách viết của Typhimurium một pha gộp thành `I 4,[5],12:i:-`.
- **Sàn**: 60 bộ gen có MIC trên ít nhất năm thuốc nghiên cứu. Qua sàn có mười nhóm: Typhimurium,
  Hadar, Reading, Schwarzengrund, Derby, `I 4,[5],12:i:-`, Agona, Senftenberg, `IIIa 18:z4,z23:-`
  (phân loài arizonae) và Muenchen. Mbandaka có 56, dưới sàn.
- **Đối chứng**: bộ gen của Kentucky, Heidelberg, Enteritidis có trong BV-BRC nhưng không có trong
  cohort, tức serovar đã thấy, bộ gen chưa thấy. 25 ô.
- Đếm trước khi chốt: 1.065 ca kháng trên 14.683 quan sát của bảy thuốc có ngưỡng CLSI (amoxicillin
  clavulanic 435, cefoxitin 351, gentamicin 199, chloramphenicol 69, nalidixic 10, ciprofloxacin 1,
  sulfisoxazole 0). **763 ca là của Typhimurium.** Sulfisoxazole không có ca kháng nào vì theo quy tắc
  của bản thảo ca ghi "> 256" nằm dưới ngưỡng 512.

## Đặc trưng: phát hiện ngoài dự kiến về sul

AMRFinderPlus không cài ở máy này, nên 30 cột họ gene phải dựng lại từ `sp_gene` NDARO của BV-BRC
(39.397 bản ghi, 6.379 trên 6.385 bộ gen có ít nhất một bản ghi), **cho cả tập huấn luyện lẫn tập
test**, để hai phía cùng một nguồn. Quy tắc dựng và quy tắc loại thuốc được chốt ở
`QUY_TAC_DAC_TRUNG_HAG.md` lúc 19:07, trước khi đo độ đồng thuận nào.

- Bộ tách cũ của dự án (`external_fetch.fam`) chỉ giữ một bản ghi khi trường `gene` có chữ hoặc khi
  sau `=>` có tên. Bản ghi sul của BV-BRC phần lớn ghi tên **trong văn bản sản phẩm**
  ("Sulfonamide resistance protein") với `gene` trống, nên bộ tách cũ bỏ hết. Trên 1.677 bộ gen huấn
  luyện, bộ tách cũ cho sul **0,0006**, đọc văn bản sản phẩm cho **0,1604**, ma trận X của
  AMRFinderPlus cho **0,1598**, kappa **0,9845**. Tệp cũ `seqgraph_data/external_determ.csv` có sul
  0,0475 chỉ từ token `sul1` và `sul2` của trường `gene`.
- **Hệ quả cho dự án**: câu cũ rằng chạy lại AMRFinderPlus làm tỉ lệ mang sul tăng vọt so với chú giải
  BV-BRC là **sai nguyên nhân**. BV-BRC có sul; bộ tách cũ đánh rơi nó. Sulfisoxazole vì thế **không**
  bị loại như dự kiến. Em không dựng lại được con số 19,78 phần trăm của đề bài trên mẫu số nào em có:
  X cho 0,1598 trên 1.677 bộ gen huấn luyện và 0,1763 trên cả 2.518 bộ gen ngoài.
- Ngược lại, một sản phẩm `ANT(3'')-Ia (AadA family)` có ở **6.296** bộ gen, gần như mọi bộ gen, nên
  là bản sao nhiễm sắc thể chứ không phải gene thu nhận. Theo cách đọc văn bản, cột aadA thành 1,000
  so với 0,1849 ở X, kappa 0. Quy tắc loại **streptomycin** vì thế (kappa chỉ số cấp thuốc 0,0).
- Quy tắc chọn cách đọc văn bản sản phẩm không lọc identity (P1a): 9 thuốc qua ngưỡng kappa 0,80, so
  với 7 cho bản có lọc và 6 cho bộ tách cũ. Nalidixic và ciprofloxacin qua sát nút, kappa **0,8871**.

## Kết quả từng dự đoán

R là đường ống khuyến nghị (`BoDuDoanMIC` nguyên bản). S là chia đôi chuẩn.

| mã | tin | điều đoán | đo được | kết cục |
|---|---|---|---|---|
| HAG1 | 70 | độ phủ R theo ô từ 0,88 | 0,9264 | đạt |
| HAG2 | 80 | R hơn S | 0,9264 so với 0,8758 | đạt |
| HAG3 | 60 | R hơn S ít nhất 0,03 | 0,0506 | đạt |
| HAG4 | 55 | ít nhất 80% ô có độ phủ R từ 0,85 | 0,8659 (71 trên 82) | đạt |
| HAG5 | 60 | bỏ sót gộp của R không quá 0,05 | 0,0460 (49 trên 1.065) | đạt |
| HAG6 | 80 | bỏ sót R nhỏ hơn S | 0,0460 so với 0,0563 | đạt |
| HAG7 | 60 | bỏ sót gentamicin của R không quá 0,10 | 0,1156 (23 trên 199) | **trượt** |
| HAG8 | 65 | dám quyết gộp của R từ 0,70 | 0,6826 | **trượt** |
| HAG9 | 85 | dám quyết R nhỏ hơn S | 0,6826 so với 0,8307 | đạt |
| HAG10 | 65 | không quá 10% ô dưới min bỏ một serovar | 0,0366 (3 ô) | đạt |
| HAG11 | 55 | ít nhất 70% ô nằm trong [min, max] | 0,8049 | đạt |
| HAG12 | 60 | đối chứng phủ ít nhất bằng ô mới | 0,9450 so với 0,9264 | đạt |
| HAG13 | 30 | IIIa thấp nhất trong mười nhóm | IIIa 0,8563, thấp nhất | đạt |

Quy tắc rỗng không chặn cái nào. Quan sát chính xác nằm ngoài lưới huấn luyện chỉ có 1 trên 11.764,
nên cách đưa mức test về lưới không ảnh hưởng gì.

## Em sai ở đâu, và vì sao

**HAG7, bỏ sót gentamicin, trượt.** 23 trên 199. Một mình Senftenberg góp 15 trên 34 ca kháng của nó;
bỏ Senftenberg thì là 8 trên 165, tức 0,0485. Mẫu hình rất gọn (hậu nghiệm, mô tả): **cả 23 ca bỏ sót
đều không mang aac lẫn ant**. Trong 24 bộ gen kháng gentamicin như thế, R bỏ sót 23; trong 175 bộ gen
kháng mang aac hoặc ant, R không bỏ sót ca nào. Ở Senftenberg, 13 trên 15 ca bỏ sót không mang họ nào
trong ba họ aminoglycoside, 2 ca chỉ mang aph, họ mà bảng ánh xạ của dự án xếp cho gentamicin nhưng
các gene aph hay gặp ở Salmonella không làm kháng gentamicin. Em đã đếm trước rằng gentamicin trải đủ
mười nhóm và chỉ 36 ca thuộc Typhimurium, nhưng không lường được một nhóm có nhiều ca kháng nằm ngoài
không gian đặc trưng đến thế.

**HAG8, dám quyết, trượt.** Em đoán phần giá phải trả cho an toàn ở serovar mới sẽ ngang ở cohort.
Sai, vì em không tính đến việc trọng số tỉ số mật độ **phản ứng theo cả lô**: Typhimurium mang
blaCMY ở 0,431, sul ở 0,847, tet ở 0,839, khác hẳn tập chấm điểm lệch của tám serovar, nên bộ phân
biệt miền tách được lô ấy và ngưỡng có trọng số bị đẩy lên. Dám quyết ở Typhimurium chỉ còn 0,5083 so
với 0,7308 của S.

**Và em đã giải thích sai lần đầu.** Bản đầu của tệp này gán phần rơi cho tập trọn lưới của cefoxitin
(0,7172 số quan sát chính xác cefoxitin của Typhimurium nhận tập hai phía trọn lưới). Kiểm lại thì
sai: ở cefoxitin, R vẫn gọi chắc nhạy 490 trên 866 bộ gen Typhimurium, S gọi 495, vì cận trên một phía
không bị kéo theo tập hai phía. Phần rơi thật nằm ở ciprofloxacin (R gọi 14 trên 864, S gọi 860),
amoxicillin clavulanic (161 so với 434) và chloramphenicol (616 so với 819). Em sửa trước khi giao, và
ghi lại ở đây thay vì xoá đi.

**HAG6 đạt nhưng sai về độ lớn.** Em đoán R ít bỏ sót hơn S, đúng, nhưng em ngầm chờ khoảng cách như
ở cohort (0,0122 so với 0,1167, tức gần mười lần). Trên serovar mới khoảng cách chỉ là 49 so với 60 ca.
Lý do nằm ở bảng mô tả hậu nghiệm dưới đây: phần lớn ca bỏ sót trên serovar mới là ca kháng **không
mang** họ quyết định nào, mà ở đó không phép chữa nào trong bài với tới.

**HAG5 đạt nhưng không đứng được một mình.** Quy tắc đọc đã ghi sẵn: nếu kết luận đổi chiều khi bỏ
Typhimurium thì phải nói. Nó đổi: 0,1126 khi bỏ Typhimurium, trên vạch 0,05. Typhimurium chiếm 763
trên 1.065 ca kháng, gần hết là blaCMY ở amoxicillin clavulanic và cefoxitin, loại ca mô hình bắt dễ
nhất. Con số gộp 0,0460 vì thế đo chủ yếu một cơ chế ở một serovar.

**Về hiệu chuẩn của em:** dè dặt quá ở phần độ phủ (bốn dự đoán độ phủ, tin 55 tới 80, đạt cả bốn) và
ở HAG13 (tin 30, đạt). Hai cái trượt đều nằm ở phần mà cohort đã làm em lạc quan: bỏ sót và dám quyết.

## Mô tả thêm, không chấm

**Theo nhóm** (trung bình theo ô của độ phủ; dám quyết gộp trên thuốc có ngưỡng):

| nhóm | ô | phủ R | phủ S | dám quyết R | dám quyết S | bỏ sót R / ca kháng |
|---|---|---|---|---|---|---|
| Muenchen | 7 | 0,9762 | 0,9417 | 0,8724 | 0,9328 | 3 / 6 |
| Hadar | 9 | 0,9706 | 0,9427 | 0,7943 | 0,9067 | 4 / 48 |
| I 4,[5],12:i:- | 9 | 0,9582 | 0,8679 | 0,7075 | 0,8447 | 1 / 24 |
| Typhimurium | 9 | 0,9344 | 0,7947 | 0,5083 | 0,7308 | 15 / 763 |
| Schwarzengrund | 8 | 0,9289 | 0,8910 | 0,9602 | 0,9613 | 3 / 17 |
| Senftenberg | 9 | 0,9288 | 0,9017 | 0,7684 | 0,8451 | 18 / 64 |
| Agona | 8 | 0,9254 | 0,8730 | 0,6693 | 0,8479 | 3 / 51 |
| Derby | 7 | 0,9040 | 0,8672 | 0,6420 | 0,8852 | 1 / 43 |
| Reading | 9 | 0,8718 | 0,8541 | 0,9271 | 0,9242 | 1 / 30 |
| IIIa 18:z4,z23:- | 7 | 0,8563 | 0,8273 | 0,8972 | 0,9299 | 0 / 19 |

R hơn S về độ phủ ở cả mười nhóm. Khoảng cách lớn nhất ở **Typhimurium** (0,9344 so với 0,7947): đúng
cái lô mà trọng số phản ứng mạnh nhất cũng là cái lô mà chia đôi chuẩn hỏng nặng nhất. Phân loài IIIa
thấp nhất, hai ô của nó (azithromycin 0,6429, chloramphenicol 0,7416) nằm dưới mức thấp nhất của
thuốc ấy trong cohort. Ô thứ ba dưới mức ấy là cefoxitin của Reading (0,8000).

**Độ phủ không chỉ nhờ tập trọn lưới.** 0,0799 số quan sát chính xác của ô mới nhận tập trọn lưới ở R,
0 ở S. Bỏ các quan sát ấy ra (hậu nghiệm, không chốt trước), R vẫn phủ 0,9270, S trên cùng các quan
sát ấy 0,8691. Bề rộng trung bình theo ô 2,6991 mức ở R, 2,1889 ở S. Độ phủ gộp theo quan sát: R
0,9328, S 0,8639.

**Bỏ Typhimurium:** độ phủ theo ô R 0,9254, S 0,8858; bỏ sót R 0,1126, S 0,1391; dám quyết R 0,8039,
S 0,9003. Kết luận về độ phủ không đổi; kết luận về bỏ sót đổi chiều (xem HAG5).

**Ca kháng theo có mang họ quyết định hay không** (hậu nghiệm, mô tả, ánh xạ họ quyết định chốt ở
`QUY_TAC_DAC_TRUNG_HAG.md`): 45 ca kháng không mang họ nào, R bỏ sót 35, S bỏ sót 36; 1.020 ca mang ít
nhất một họ, R bỏ sót 14, S bỏ sót 24. Tức **35 trên 49 ca R bỏ sót là ca nằm ngoài không gian đặc
trưng**, và phép chữa bằng trọng số lớp chỉ cắt được ở nhóm mang cơ chế (24 xuống 14). Đây đúng là mẫu
hình của hình 6 trong bản thảo, giờ thấy lại trên dòng mới. **Lưu ý**: bảng này dùng ánh xạ họ của
`canon.FAM_DRUG`, mà dự án đã ghi là sai cho gentamicin (xếp aph, bỏ sót ant(2'')-Ia). Con số đúng cơ
chế cho gentamicin là phần aac hoặc ant ở mục HAG7.

**Đối chứng** (serovar đã thấy, bộ gen chưa thấy): độ phủ theo ô R 0,9450, S 0,9318; bỏ sót R 15 trên
384, S 19 trên 384; dám quyết R 0,8275. Về **độ phủ**, đối chứng cao hơn ô mới một chút, đúng chiều,
và ô mới không tụt khỏi mức của cohort, nên không có dấu hiệu lệch ở cấp bộ dữ liệu. Về **bỏ sót** thì
không sạch như vậy: đối chứng là 0,0391, cao hơn mức 0,0238 trong cohort nhưng thấp xa mức 0,1126 của
serovar mới ngoài Typhimurium. Nên phần lớn chỗ tụt bỏ sót là của dòng mới, một phần nhỏ có thể là của
bộ dữ liệu; 384 ca kháng không đủ để tách hai phần ấy.

## Chẩn đoán hậu nghiệm: mảnh nào mua gì trên serovar mới

Không chốt trước, không chấm (`hag_chan_doan.py`, `hag_chan_doan.txt`). Tắt từng mảnh một của R, giữ
nguyên tập huấn luyện, đặc trưng, lô test và định nghĩa. Bản đầy đủ chạy lại ra đúng 82 ô của lần chạy
chính, lệch 0.

| biến thể | độ phủ theo ô | bề rộng | dám quyết | bỏ sót |
|---|---|---|---|---|
| R đầy đủ | 0,9264 | 2,6991 | 0,6826 | 49 |
| R tắt trọng số lớp | 0,9230 | 2,5511 | 0,6959 | 54 |
| R tắt trọng số tỉ số mật độ | 0,9078 | 2,2883 | 0,7919 | 50 |
| S, chia đôi chuẩn | 0,8758 | 2,1889 | 0,8307 | 60 |

Đọc theo hàng: trên mười serovar mới, **trọng số tỉ số mật độ mua 0,0186 độ phủ và một ca bỏ sót, trả
bằng 0,1093 dám quyết**. Trọng số lớp mua 5 ca bỏ sót, trả 0,0133 dám quyết. Riêng gộp điểm lệch chéo
dòng (biến thể tắt trọng số tỉ số mật độ) đã đưa độ phủ từ 0,8758 lên 0,9078. Mẫu hình này đúng câu
trung tâm của bài: phép chữa nào nới tập thì mua bằng dè dặt.

## Quy tắc đọc: kiểm cài đặt và đổi nguồn đặc trưng

- **Kiểm cài đặt**: chạy nhánh R trên X, bỏ một serovar, qua đúng khung của đợt này, so với cột
  `phu_11` của đợt HY: 51 ô chung, lệch tuyệt đối trung bình **0,0057**, lớn nhất 0,0939 (nalidixic
  với Saintpaul). Hai khung khác nhau ở vài chỗ đã biết (HY dựng lưới trên toàn bộ dữ liệu của thuốc,
  `BoDuDoanMIC` dựng trên tập huấn luyện; hạt giống tỉ số mật độ khác nhau), nhưng em **chưa truy** ô
  lệch lớn nhất tới cùng. Trung bình dưới vạch 0,02, nên theo quy tắc đã chốt khung được tin.
- **Đổi nguồn đặc trưng không làm hỏng gì**: cùng nhánh R, bỏ một serovar, 67 ô: sp_gene cho độ phủ
  theo ô **0,9325**, X cho **0,9304**, hiệu 0,0022. Bỏ sót 14 trên 589 (sp) so với 13 trên 589 (X); dám
  quyết 0,7920 so với 0,7697. Vậy phần tụt của bỏ sót và dám quyết trên serovar mới **không** do đổi
  nguồn chú giải.
- So với phạm vi bỏ một serovar **cùng đặc trưng sp và cùng nhánh R** (mô tả, không chấm): 0,1220 số ô
  mới dưới min, 0,8171 trong khoảng. Con số 0,1220 gần đúng mức 0,12 mà tính hoán đổi dự báo: về độ
  phủ, serovar mới cư xử như một serovar bị giữ lại trong cohort.

## Bản thảo được nói gì, và không được nói gì

Theo quy tắc đọc đã chốt (HAG1 và HAG10 đạt, HAG2 đạt), giới hạn "tám dòng" **yếu đi ở phần độ phủ**.
Bản thảo được nói: trên mười serovar chưa thấy, cùng cơ sở dữ liệu, cùng kiểu panel, đặc trưng dựng từ
chú giải BV-BRC thay vì AMRFinderPlus chạy lại, độ phủ hai phía của đường ống khuyến nghị giữ ở 0,9264
trong khi chia đôi chuẩn tụt về 0,8758.

Bản thảo **phải** nói thêm hai điều. Một, bỏ sót không chuyển nguyên vẹn: ngoài Typhimurium nó lên
0,1126, và phần lớn ca bỏ sót là ca kháng không mang họ quyết định nào. Hai, giá của an toàn trên dòng
mới có thể lớn hơn nhiều so với trong cohort: ở Typhimurium, dám quyết chỉ còn 0,5083, và phần giá ấy
là của mảnh trọng số tỉ số mật độ (chẩn đoán hậu nghiệm ở trên). Câu trung tâm của bài, "phép chữa nào
nới tập thì mua bằng dè dặt", đúng ở đây theo cách cụ thể nhất: trọng số tỉ số mật độ nới tập đúng ở
chỗ dòng mới khác nhất, và ở đó nó cứu độ phủ (0,8534 lên 0,9344) chứ không cứu bỏ sót.

Bản thảo **không** được gọi đây là kiểm định ngoài độc lập: cùng BV-BRC, chỉ taxon 590, phần lớn là
cùng chương trình giám sát và cùng panel Sensititre. Streptomycin không kiểm được (cột aadA hỏng). Hai
thuốc không có ngưỡng (azithromycin, ceftiofur) và sulfisoxazole không có ca kháng chỉ vào phần độ phủ.

**Nhãn kháng.** Đợt này dùng đúng quy ước của bản thảo, `t >= log2(R)` với mọi dấu, như đã chốt. Một
đợt song song (HAH) đã ghi rằng quy ước ấy gọi các ca "> v" ngay dưới ngưỡng R là không kháng, nên
sulfisoxazole thật ra có ca kháng ("> 256" với R 512) và cefoxitin có thêm vài ca ("> 16" với R 32). Mọi
con số bỏ sót ở đây vì thế là theo quy ước cũ. Nếu bản thảo đổi nhãn thì phải chạy lại cả lần chạy
chính, vì trọng số lớp của R lấy từ nhãn huấn luyện; độ phủ của S không đổi, của R có thể xê dịch chút ở
sulfisoxazole và cefoxitin.

## Đề xuất cho phiên điều phối

- Đính chính câu về sul trong các tóm tắt cũ: 4,75 phần trăm là lỗi bộ tách, không phải lỗi chú giải
  của BV-BRC.
- Giới hạn thứ nhất của bản thảo có thể viết lại thành một đoạn kiểm định ngoài, kèm hai điều phải nói
  ở trên. Đề xuất đó là của em, quyết là của anh.

## Tệp

| tệp | là gì |
|---|---|
| `PREREGISTRATION_HAG.md` | chốt trước, 19:14 |
| `QUY_TAC_DAC_TRUNG_HAG.md` | quy tắc dựng đặc trưng và loại thuốc, 19:07, trước khi đo đồng thuận |
| `hag_amr_lab_raw.csv`, `hag_genome_meta.csv` | dữ liệu tải về, giữ cột `evidence` |
| `hag_mic_sach.csv`, `hag_kha_thi.csv`, `hag_dem.txt` | làm sạch và đếm khả thi |
| `hag_sp_gene_ndaro.csv`, `hag_dac_trung_P0/P1a/P1.csv` | gene NDARO và ba cách dựng 30 cột |
| `hag_dong_thuan_ho.csv`, `hag_dong_thuan_thuoc.csv`, `hag_thuoc_giu.csv` | đồng thuận với X, thuốc giữ |
| `hag_theo_o.csv`, `hag_theo_bo_gen.csv`, `hag_luoi.csv` | kết quả từng ô và từng bộ gen, lưới |
| `hag_kiem_x.csv`, `hag_loso_sp.csv` | bỏ một serovar trên X và trên sp_gene, nhánh R |
| `cham_hag.txt`, `hag_cham_so.csv`, `ledger_rows.csv` | chấm, số chấm, dòng sổ cái |
| `cham_hag_lan1.txt` | lần chấm đầu, giữ lại (xem ghi chú dưới) |
| `hag_chan_doan.txt`, `hag_chan_doan.csv`, `hag_chan_doan_phu.csv` | chẩn đoán hậu nghiệm, tắt từng mảnh |
| `verify_hag.py`, `so_bao_cao.json`, `verify_hag.txt` | kiểm độc lập mọi con số trong tệp này |

Mã: `code/gr1_mic/hag_lay.py`, `hag_dem.py`, `hag_lay_gene.py`, `hag_dac_trung.py`, `hag_chay.py`,
`hag_cham.py`, `hag_chan_doan.py`.

## Ghi chú về các lần chạy

- Lần chạy chính (`hag_chay.py --nhanh chinh`) chạy **một lần**, 19:15 tới 19:18.
- Bộ chấm chạy bốn lần, kết cục mười ba dự đoán **không đổi** qua cả bốn. Lần đầu
  (`cham_hag_lan1.txt`) chạy khi hai lượt bỏ một serovar chưa xong, nên phần quy tắc đọc của nó dùng
  một tệp `hag_kiem_x.csv` cũ chỉ có một ô (ô kiểm cài đặt chạy tay trước khi chốt). Lần hai dùng tệp
  đầy đủ và sửa một dòng in tổng bị lỗi. Lần ba thêm bối cảnh vào cột ghi chú của sổ cái. Lần bốn sửa
  ghi chú của HAG8, vốn gán sai nguyên nhân cho tập trọn lưới của cefoxitin.
- Chẩn đoán hậu nghiệm chạy sau khi chấm, và em ghi rõ nó là hậu nghiệm ở mọi chỗ nhắc tới.
