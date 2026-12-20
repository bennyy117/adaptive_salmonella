# Đêm thứ hai mươi hai: GCN họ gene là bảng tra, và nó hỏng ở gene cơ chế hiếm

Mười hai đợt chốt trước trong `results/gr1_era_20261209/PREREGISTRATION_*.md` (CX, CY, CZ, DA, DB, DC, DD, DE, DF, DG, DH, DI), tất cả viết trước khi chạy
lượt nào. Script ở `code/gr1_era/part_*.py`, `code/gr1_gcn/train_families.py` và `code/gr1_gcn/train_external_loso.py`; console của từng đợt nằm cạnh bảng
số. **54 dự đoán, 2 không phải phép thử, 52 phép thử thật, 17 sai.** Các mục dưới đây xếp theo thứ tự câu chuyện của đêm, không theo thứ tự chữ cái: đợt DF
và DI chạy lâu nên được chấm sau cùng.

Ba chỗ em phải tự đính chính **ngay trong đêm**, đều ghi tại chỗ: cách đo của đợt DA (mục DA2), cách quy nguyên nhân của đợt DE (khối đính chính ở mục DE),
và chuyện chỗ trùng khít 98 trên 98 chỉ đúng ở hạt 42 (mục CY).

## Hai chỗ đọc số phải nói trước

**Hai nhãn trong cùng một bảng.** Diện tích ROC trong tệp này tính trên **nhãn của bài báo** (cột `y` lưu trong `graphs.npz`, gộp trung gian vào kháng ở
AUG, CHL, FOX), còn mọi con số ngân sách và bỏ sót tính trên **nhãn dự án** (bỏ trung gian), đúng như đợt CQ của đêm trước, để so được với các đêm cũ. Vì thế
cùng một thuốc có hai số ca kháng khác nhau: AUG có 28 ca kháng trong tập kiểm theo nhãn bài báo và 15 theo nhãn dự án.

**Phép chia đã công bố cũng phân tầng theo nhãn.** Em kiểm trước khi đọc đợt DC: tỉ lệ kháng của ba phần trong `splits.json` khớp đúng tỉ lệ của năm phép chia
mới (ví dụ AMP 0,1703 huấn luyện và 0,1709 kiểm ở cả hai). Vậy so sáu phép chia là so cùng loại, không lẫn chuyện phân tầng.

## Đợt CX: bỏ hết 810 nút protein thì mất 0,008

Bản chỉ còn nút họ gene giữ đúng kiến trúc của đợt CL và bỏ toàn bộ nút protein cùng mọi cạnh STRING. Mỗi bộ gen thành k nút cô lập, k là số họ trong
30 họ nó mang; 916 trên 1.167 bộ gen không mang họ nào nên gộp ra vector không.

| diện tích ROC, tập kiểm | CF, không họ gene | CL, có nút protein | CX hạt 42 | CX hạt 7 | CX hạt 2026 |
|---|---|---|---|---|---|
| AMP | 0,886 | 0,987 | 0,976 | 0,974 | 0,973 |
| AUG | 0,851 | 0,968 | 0,980 | 0,982 | 0,980 |
| AXO | 0,919 | 1,000 | 1,000 | 1,000 | 1,000 |
| CHL | 0,890 | 0,947 | 0,878 | 0,880 | 0,883 |
| FOX | 0,786 | 0,944 | 0,970 | 0,969 | 0,970 |
| **trung bình** | **0,866** | **0,969** | **0,961** | **0,961** | **0,961** |
| trong dòng k150 | 0,535 | 0,918 | 0,896 | 0,896 | 0,897 |
| bỏ sót ở ngân sách luật | 36,0 | 5,0 | 5,0 | 6,0 | 6,0 |

- **CX1, CX2, CX3, CX5, CX6 đạt.** Bỏ hết nút protein làm trung bình đi từ 0,969 xuống 0,961, trong dòng từ 0,918 xuống 0,896, và ở ngân sách gọi kháng
  của luật vẫn bỏ sót đúng 5 trên 103, bằng bảng tra.
- **CX4 trượt.** Em đoán bỏ nút protein sẽ **khá lên** vì phép gộp trung bình pha loãng tín hiệu họ gene; thực ra tệ đi 0,008.
- Biên độ ba hạt của bản này là **0,0005**, so với 0,007 của CL và 0,022 của bản định danh. Càng ít đầu vào càng vững hạt.
- Chỗ mất dồn ở CHL (0,947 xuống 0,878); AUG và FOX thì **khá lên** (cộng 0,013 và cộng 0,026).

Hai phép thử họ hàng đã có trên đĩa từ tháng 11 nên đêm nay không hỏi lại: bỏ toàn bộ cạnh gần như không đổi gì (readout 14/11), và null đảo cạnh giữ
nguyên bậc cho thấy đồ thị thật không hơn đồ thị đảo (graphfilter 15/11, p thực nghiệm 1,0).

## Đợt CY: tập mô hình gọi trùng khít tập luật gọi, từng bộ gen

Với từng thuốc, k là số bộ gen luật gọi kháng; tập mô hình gọi là k bộ gen điểm cao nhất, đồng điểm phá bằng khóa tăng dần.

| gộp năm thuốc | chồng với tập luật | luật bỏ sót | mô hình bỏ sót | cả hai cùng bỏ sót | chỉ luật | chỉ mô hình | hợp bỏ sót | gọi thêm |
|---|---|---|---|---|---|---|---|---|
| GCN đã công bố | 44 trên 98 (0,449) | 5 | 59 | 5 | 0 | 54 | 5 | 54 |
| CF, định danh | 66 trên 98 (0,674) | 5 | 36 | 4 | 1 | 32 | **4** | 32 |
| CL | **98 trên 98 (1,000)** | 5 | 5 | 5 | 0 | 0 | 5 | 0 |
| CX, chỉ họ gene | **98 trên 98 (1,000)** | 5 | 5 | 5 | 0 | 0 | 5 | 0 |

- **CY1, CY3, CY5 đạt. CY2 và CY4 trượt.** Em đoán hai tập bỏ sót sẽ khác nhau ít nhất một bộ gen; thực ra chúng **trùng khít**. CL và CX gọi đúng cùng
  98 bộ gen mà luật gọi, ở cả năm thuốc, và bỏ sót đúng cùng 5 ca.
- Theo luật đọc đã chốt trước: **CL là một bản dựng lại của bảng tra trên tập kiểm này**, và báo cáo không được trình nó như một đường độc lập.
- Một chỗ đáng ghi: bản **CF** (không có họ gene làm nút) bắt được một ca luật bỏ sót, bộ gen AUG `GCA_008433925.1_PDT000220838.2`, nên hợp của CF và luật
  bỏ sót 4 chứ không phải 5. Giá là 32 lần gọi thêm, nên không đáng, nhưng đó là chỗ bù nhau duy nhất tìm được trong bốn mô hình. CL cho bộ gen ấy điểm
  0,847, cao, mà vẫn có 14 bộ gen khác điểm cao hơn.

**Chỗ trùng khít có đứng qua hạt không** (`part_cy_hat.py`): con số tuyệt đối 98 trên 98 chỉ đúng ở **hạt 42**. Qua tám tổ hợp mô hình nhân hạt đã chạy (CL hạt 42 và 7; CX ba hạt; DG ba hạt), chồng nằm trong khoảng **96 tới 98 trên 98**, và số ô tách hoàn toàn là 3 tới 5 trên 5. Vậy câu đúng là **mô hình dựng lại bảng tra trong phạm vi một hai bộ gen**, không phải trùng khít tuyệt đối ở mọi lần chạy.

## Đợt CZ: chừng bốn trăm bộ gen có nhãn mới bắt kịp

Chỉ cắt nhỏ tập huấn luyện; validation 117 và tập kiểm 234 giữ nguyên. Số báo là trung bình năm thuốc rồi trung bình ba hạt.

| cỡ tập huấn luyện | 50 | 100 | 200 | 400 | 816 |
|---|---|---|---|---|---|
| trung bình ba hạt | 0,692 | 0,946 | 0,933 | 0,957 | 0,961 |
| AMP | 0,928 | 0,976 | 0,954 | 0,976 | 0,975 |
| AUG | 0,518 | 0,973 | 0,979 | 0,980 | 0,981 |
| AXO | 0,608 | 0,936 | 0,895 | 0,979 | 1,000 |
| CHL | 0,736 | 0,896 | 0,888 | 0,883 | 0,880 |
| FOX | 0,669 | 0,948 | 0,947 | 0,969 | 0,970 |

- **CZ1, CZ2, CZ3 đạt. CZ4 và CZ5 trượt.** Đường cong **không đơn điệu**: 100 bộ gen cho 0,946 còn 200 bộ gen cho 0,933. Và cỡ nhỏ nhất nằm trong vòng
  0,01 của bản đủ là **400**, không phải 200 như em đoán.
- Đọc được: bảng tra cần 0 nhãn; mô hình cần chừng bốn trăm bộ gen có nhãn để ngang nó, và ở năm mươi bộ gen thì sụp hẳn (0,692).
- Vì phép lấy mẫu **không phân tầng** (luật đã chốt trước), ở năm mươi bộ gen huấn luyện số ca kháng kỳ vọng chỉ là 3,1 cho AXO và FOX, 5,9 cho AUG
  và 8,5 cho AMP. Đó là lý do AXO rơi xuống 0,608 và AUG xuống 0,518 còn AMP vẫn giữ 0,928. Con số "năm mươi" vì thế nói về số **ca kháng** chứ không
  phải số bộ gen.

**Phần làm sau: đo đường cong ấy bằng số ô bỏ sót, không bằng diện tích ROC** (`part_cz_ngan_sach.py`). Ở đúng ngân sách gọi kháng của luật, trên 103 ca
kháng, bỏ sót kỳ vọng trung bình ba hạt là **30,0** ở 50 bộ gen; **11,0** ở 100; **13,0** ở 200; **7,7** ở 400; **5,7** ở đủ 816. Luật bỏ sót **5** và
không cần nhãn nào. Vậy câu đúng hơn là: bốn trăm bộ gen có nhãn mua được **diện tích ROC**, còn **số ô bỏ sót thì đến đủ 816 vẫn chưa bắt kịp luật**.

## Đợt DA: xếp hạng qua được serovar khác, chỗ cắt thì không

Áp checkpoint của đợt CX hạt 42 vào ma trận họ gene của 2.518 bộ gen ngoài cohort, tám serovar.

| ngoài cohort | n | kháng | diện tích ROC | nội bộ | ngân sách | luật bỏ sót | mô hình bỏ sót |
|---|---|---|---|---|---|---|---|
| AMP | 2.121 | 526 | 0,956 | 0,976 | 523 | **11** | **60,0** |
| AUG* | 428 | 53 | 1,000 | 0,980 | 52 | 1 | 1,0 |
| AXO | 1.807 | 177 | 0,984 | 1,000 | 173 | 8 | 19,0 |
| CHL* | 2.099 | 99 | 0,986 | 0,878 | 105 | 2 | 6,0 |
| FOX* | 1.797 | 159 | 0,992 | 0,970 | 163 | 2 | 2,0 |
| **gộp** | | **1.014** | **0,983** | 0,961 | 1.016 | **24** | **88,0** |

(*) nhãn nội bộ gộp trung gian vào kháng ở AUG, CHL, FOX, nhãn ngoài bỏ trung gian, nên ba ô ấy lệch chính sách nhãn; AMP và AXO không lệch.

- **DA1, DA2, DA3, DA5 đạt. DA4 trượt.** Em đoán diện tích ROC ngoài cohort sẽ thấp hơn nội bộ ở ít nhất bốn thuốc; thực ra nó **cao hơn** ở ba thuốc,
  trung bình 0,983 so với 0,961.
- Nhưng ở đúng ngân sách gọi kháng, luật bỏ sót 24 còn mô hình bỏ sót kỳ vọng 88, và chỗ lệch dồn ở AMP (11 so với 60). **Xếp hạng qua được, chỗ cắt thì
  không.**
- Biên độ theo serovar là 0,413: thấp nhất CHL ở Anatum (0,587), nhiều ô bằng 1,000. Mọi con số cohort ngoài phải báo theo serovar.

### Đính chính cách đo trong chính đêm (đợt DA2)

`part_da.py` lấy danh mục đã sửa **bằng chính nhãn cohort ngoài**, nên cạnh luật có lợi thế trong mẫu. `part_da2.py` chạy lại cạnh luật với danh mục sửa
trên cohort **nội bộ**, ngoài mẫu với cohort ngoài. Hai danh mục chỉ khác ba chỗ (AXO thêm `blaHERA`, CIP bỏ `qnr` thêm `gyrA`, GEN bỏ `ant`). Con số ngoài
mẫu: ngân sách 1.039, luật bỏ sót **24** như cũ, luật báo nhầm 49 thay vì 26, mô hình bỏ sót kỳ vọng **85,0** thay vì 88,0. Kết luận của DA không đổi; em
để nguyên `part_da.py` và `da_ngoai_cohort.csv`, con số đọc theo bản ngoài mẫu.

## Đợt DB: dòng blaCARB vào AUG không kiểm được, và lý do thì sắc hơn cả phép thử

| bộ gen ngoài có nhãn AUG | n | kháng | tỉ lệ | Wilson |
|---|---|---|---|---|
| (a) mang `blaCARB` | **0** | 0 | | |
| (b) beta lactamase khác | 89 | 53 | 0,596 | 0,492 tới 0,692 |
| (c) không họ nào | 339 | **0** | 0,000 | 0,000 tới 0,011 |

- **DB1 trượt** (0 bộ gen, em đoán ít nhất 5), nên **DB2 và DB3 không phải phép thử** theo luật rỗng đã chốt trước. **DB4 đạt.**
- `blaCARB` **có** trong cohort ngoài, 46 bộ gen (Newport 43, Enteritidis 2, Saintpaul 1), nhưng **không bộ gen nào trong 46 ấy được đo AUG**. Chỉ 428 trên
  2.518 bộ gen ngoài có nhãn AUG.
- Chỗ đáng ghi ngoài phép thử: trong 428 bộ gen ấy, mang họ beta lactamase nào thì 53 trên 89 kháng, không mang thì **0 trên 339**. Luật đọc gene không bỏ
  sót ca AUG nào ngoài cohort.

### Phần làm sau: vì sao điều treo số 20 không kiểm được bằng nhãn S/R

Trong cohort nội bộ, `blaCARB` gần như chỉ sống ở nhóm **trung gian**:

| AUG, cột Concl nội bộ | S | I | R |
|---|---|---|---|
| mang `blaCARB` | 5 | **64** | 4 |
| không mang | 1.023 | 4 | 67 |

94,1 phần trăm bộ gen trung gian mang `blaCARB`. Nhãn của bài báo gộp trung gian vào kháng nên `blaCARB` hiện ra như một gene gây kháng AUG (đợt CC, CV).
Nhãn cohort ngoài **bỏ** trung gian, nên nó loại đúng cái ổ mà `blaCARB` nằm. Vì thế điều treo số 20 **không thể** kiểm bằng nhãn S/R ở bất kỳ cohort nào
bỏ trung gian; nó cần **giá trị MIC** của AUG trên 46 bộ gen `blaCARB` ngoài cohort, phần lớn là Newport.

## Đợt DC: biên độ của phép chia gấp gần một trăm lần biên độ hạt

Rút lại năm phép chia mới, cùng cỡ 816 trên 117 trên 234, phân tầng theo nhãn; hạt mô hình giữ 42 cho mọi phép chia.

| diện tích ROC | đã công bố | 2026090 | 2026091 | 2026092 | 2026093 | 2026094 |
|---|---|---|---|---|---|---|
| AMP | 0,976 | 0,951 | 0,974 | 0,972 | 0,965 | 0,963 |
| AUG | 0,980 | 0,998 | 0,949 | 0,999 | 0,962 | 0,999 |
| AXO | 1,000 | 1,000 | 0,999 | 1,000 | 0,869 | 1,000 |
| CHL | 0,878 | 0,920 | 0,960 | 0,880 | 0,909 | 0,981 |
| FOX | 0,970 | 0,969 | 0,833 | 0,938 | 0,963 | 0,969 |
| **trung bình** | **0,961** | 0,967 | 0,943 | 0,958 | 0,934 | **0,982** |

- **DC1, DC2, DC3, DC4 đều đạt.** Biên độ của trung bình qua năm phép chia là **0,0486**, so với biên độ ba hạt **0,0005**, tức gấp gần một trăm lần. Ô
  thuốc lệch nhiều nhất là FOX, 0,137. Và phép chia đã công bố **không** phải phép chia tốt nhất (2026094 cho 0,982).
- Theo luật đọc đã chốt: mọi con số GCN trong báo cáo phải làm tròn hai chữ số thập phân hoặc kèm **biên độ phép chia**, không phải biên độ hạt.

## Đợt DD: phép dò một họ chỉ đúng gene cơ chế, nhưng nhúng không gom theo thuốc

| thuốc | họ đứng đầu theo phép dò | xác suất | trung vị trong danh mục | ngoài danh mục |
|---|---|---|---|---|
| AMP | `blaCMY`, rồi `blaCARB`, `blaTEM` | 1,000 | 1,000 | 0,000 |
| AUG | `blaCMY`, rồi `blaCARB` (ngoài danh mục) | 1,000 | 1,000 | 0,002 |
| AXO | `blaCMY`, rồi `aac` (ngoài danh mục) | 1,000 | 1,000 | 0,000 |
| CHL | `floR`, rồi `cat` | 1,000 | 1,000 | 0,016 |
| FOX | `blaCMY`, rồi `aac` (ngoài danh mục) | 1,000 | 1,000 | 0,000 |

- **DD3 và DD4 đạt** ở cả năm thuốc: bộ gen tổng hợp chỉ mang đúng gene cơ chế thì mô hình cho xác suất 1,000, mọi họ khác gần 0.
- **DD1 và DD2 trượt** (1 trên 5 mô hình, p hoán vị 0,619). Nhúng của các họ cùng danh mục **không** gần nhau hơn các cặp khác.
- **Một chỗ em phải tự ghi:** phép đo cosin gần như **không hỏi được**. Ba trên năm thuốc chỉ có đúng một họ danh mục đủ điều kiện nên **không có cặp nào**;
  cả phép thử chỉ chạy trên 4 cặp (AMP 3, CHL 1). Tệ chốt trước của em không thấy trước điều ấy. Hai dự đoán vẫn tính là trượt, nhưng phải đọc kèm câu này.
- `aac` dò ra 1,000 ở AXO và FOX dù nó là họ aminoglycoside: đó là một thói đi kèm mô hình học được, không phải cơ chế.

## Đợt DE: mô hình bỏ sót vì bộ gen mang **nhiều** gene kháng, không phải vì mang gene lạ (tiêu đề này đã đính chính, xem khối dưới)

| ngoài cohort | bỏ sót | trung vị xác suất dò lớn nhất | tỉ lệ mang họ trong danh mục | họ hay gặp nhất |
|---|---|---|---|---|
| AMP | 60 | 1,000 | 0,850 | `tet` 55 lần (dò 0,000) |
| AUG | 1 | 1,000 | 1,000 | — |
| AXO | 19 | 1,000 | 0,632 | `sul` 15 lần (dò 0,000) |
| CHL | 6 | 1,000 | 0,667 | `dfrA` 5 lần (dò 0,003) |
| FOX | 2 | 0,500 | 0,000 | — |

- **DE2 và DE3 đạt. DE1 và DE4 trượt**, và trượt theo chiều em không ngờ: trung vị xác suất dò lớn nhất là **1,000**, tức phần lớn ca bỏ sót **có** mang một
  họ mà mô hình dò ra 1,000; và các họ giải thích ca bỏ sót **hay gặp hơn** trong tập huấn luyện (trung vị 35 so với 1 bộ gen).
- Ví dụ đọc được: bộ gen Kentucky `192955.369` mang bảy họ gồm `aac` (dò 1,000 khi đứng một mình) mà mô hình cho điểm **0,000** ở cả AXO và FOX.

> **Đính chính trong chính đêm nay (viết sau, khi đã kiểm thêm).** Mục "cơ chế là phép gộp trung bình" ngay dưới đây **sai ở phần quy nguyên nhân**. Em để
> nguyên chữ cũ và nói ở đây điều đúng:
>
> - Tương quan âm là **thật và vững**: tính riêng trong từng serovar, cả **18 trên 18** ô serovar nhân thuốc đủ cỡ đều âm, trung vị âm 0,785
>   (`part_de_tong_hop.py`). Nó không phải hiệu ứng serovar.
> - Nhưng **pha loãng không giải thích được chỗ cắt hỏng**. Phép đo trực tiếp bên trong mô hình: giữ đúng **một** họ cơ chế rồi cộng dần tới 29 họ **ngoài**
>   danh mục, điểm gần như không đổi (AMP 1,0000 còn 0,9977 ở 24 họ; AXO 0,9968 ở 27 họ; AUG 0,9505 ở 30 họ) (`part_de_tong_hop2.py`). Tương quan âm nằm
>   gần hết trong vùng bão hòa 0,95 tới 1,00, nơi nó không đổi được quyết định nào.
> - **Cơ chế thật là họ cơ chế hiếm trong tập huấn luyện** (`part_de_hiem.py`). Trong 526 ca kháng AMP ngoài cohort, 515 ca mang họ danh mục; 44 ca trong số
>   ấy có điểm dưới 0,5, và chúng mang `blaHERA` (22 ca, **1** bộ gen huấn luyện mang họ này) và `blaCTX M` (21 ca, **2** bộ gen huấn luyện). Nhóm điểm cao
>   mang `blaTEM` (328 ca, 33 bộ gen huấn luyện) và `blaCMY` (164 ca, 45). Ở CHL, bốn ca điểm thấp mang `cmlA` (3 bộ gen huấn luyện) và `cat` (5), còn 90 ca
>   điểm cao mang `floR` (77).
> - **Cách giải thích này mạnh nhưng không phủ hết.** Đếm rời rạc theo bộ gen: ở AMP, 50 ca kháng mang họ danh mục hiếm (từ 5 bộ gen huấn luyện trở
>   xuống) và **43** trong số ấy có điểm dưới 0,5, chỉ 1 ca điểm thấp không mang họ hiếm nào; ở CHL là 10 và 4. Nhưng ở **AXO** cả 8 ca mang họ hiếm đều
>   được gọi đúng, và 19 ca bỏ sót của AXO đến từ bộ gen không mang gì chiếm chỗ trong ngân sách (đợt CY phần làm sau). Vậy độ hiếm giải thích chỗ hỏng
>   lớn nhất (AMP, 60 trên 88 ca bỏ sót) nhưng không phải mọi chỗ.
> - Vậy **dự đoán DE4 của em đúng ý nhưng em đo sai**: em đo độ hiếm trên **mọi** họ bộ gen mang, nơi `tet` và `sul` lấn át; đo trên **họ cơ chế** thì nó
>   đứng. DE4 vẫn tính là **trượt** vì em chấm đúng thứ đã chốt trước, nhưng cách đọc đúng là như trên.
> - Hệ quả cho đợt DG: gộp tổng không chữa được vì **pha loãng không phải bệnh**; bệnh là bảng tra có khái niệm "gene này gây thuốc này" còn mô hình chỉ có
>   "họ này tôi đã gặp bao nhiêu lần".

### Phần làm sau: cơ chế là phép gộp trung bình

| | nội bộ | ngoài cohort |
|---|---|---|
| số họ trung bình mỗi bộ gen | 0,86 | 1,77 |
| tỉ lệ mang ít nhất một họ | 0,215 | 0,607 |
| đuôi dài nhất | | 12 họ |

Tương quan Spearman giữa **số họ mang** và **điểm mô hình**, chỉ trên bộ gen kháng ngoài cohort: AMP âm 0,673; AUG âm 0,954; AXO âm 0,748; CHL âm 0,748;
FOX âm 0,595; p gần 0 ở cả năm. Điểm AMP trung bình đi từ 0,999 ở ba họ xuống **0,416** ở mười họ.

Phép gộp **trung bình** chia cho số nút, nên bộ gen mang mười họ thì mỗi họ bị chia mười, và điểm **tụt khi bộ gen mang thêm gene kháng**, đúng chiều ngược
sinh học. Nội bộ gần như không thấy vì 78,5 phần trăm bộ gen không mang họ nào. Đó là lý do xếp hạng qua được serovar khác mà chỗ cắt thì không, và nó dẫn
sang đợt DG.

### Phần làm sau, chặng cuối: cơ chế thật là họ cơ chế hiếm

Script `part_de_hiem.py`. Trong 526 ca kháng AMP của cohort ngoài, 515 ca mang một họ trong danh mục AMP; 44 ca trong số ấy có điểm dưới 0,5.

| AMP, ca kháng mang họ danh mục | số bộ gen | số bộ gen huấn luyện mang họ ấy |
|---|---|---|
| điểm dưới 0,5, mang `blaHERA` | 22 | **1** |
| điểm dưới 0,5, mang `blaCTX M` | 21 | **2** |
| điểm dưới 0,5, mang `blaTEM` | 6 | 33 |
| điểm từ 0,5, mang `blaTEM` | 328 | 33 |
| điểm từ 0,5, mang `blaCMY` | 164 | 45 |

Đếm rời rạc theo bộ gen: 50 ca kháng AMP mang ít nhất một họ danh mục **hiếm** (từ 5 bộ gen huấn luyện trở xuống), và **43** trong số ấy điểm dưới 0,5; chỉ
một ca điểm thấp không mang họ hiếm nào. CHL lặp lại nhỏ hơn: 10 ca mang họ hiếm (`cat` 5 bộ gen, `cmlA` 3), 4 ca điểm thấp, còn 90 ca mang `floR` (77 bộ
gen) thì điểm cao. **Nhưng ở AXO cả 8 ca mang họ hiếm đều được gọi đúng**, nên độ hiếm giải thích chỗ hỏng lớn nhất chứ không phải mọi chỗ.

## Đợt DG: đổi phép gộp sang tổng làm tệ hơn

Chốt trước ở `PREREGISTRATION_DG.md`. Năm dự đoán, **ba trượt** (DG1, DG2, DG4). Script `part_dg.py`.

| bản chỉ có nút họ gene | gộp trung bình | gộp tổng |
|---|---|---|
| tập kiểm nội bộ, trung bình năm thuốc | 0,961 | 0,960 |
| diện tích ROC ngoài cohort, trung bình năm thuốc | 0,983 | 0,953 |
| diện tích ROC ngoài cohort của AMP | 0,956 | 0,839 |
| bỏ sót kỳ vọng ngoài cohort ở ngân sách của luật | 88,0 | 134,7 |
| số thuốc có tương quan số họ với điểm dương | 0 | 2 |

- **DG3 và DG5 đạt.** Nội bộ gần như không đổi (0,9600), và bản gộp tổng vẫn bỏ sót nhiều hơn 24 của luật.
- **DG1 trượt** (chỉ 2 trên 5 thuốc có tương quan dương: AXO cộng 0,633 và CHL cộng 0,608; AUG và FOX vẫn âm mạnh). **DG2 và DG4 trượt**: bỏ sót tăng lên
  134,7 và diện tích ROC tụt xuống 0,9529.
- Đọc theo luật đã chốt trước của DG, và theo phần đính chính ở mục DE: **pha loãng chưa bao giờ là bệnh**, nên phép chữa nhắm vào nó chỉ làm hại. Báo cáo
  nên nêu lỗi và bỏ phép chữa này.

## Đợt DH: tổ hợp họ gene chưa từng thấy giải thích một phần nhỏ

Chốt trước ở `PREREGISTRATION_DH.md`. Bốn dự đoán, **hai trượt** (DH3, DH4). Script `part_dh.py`.

| bộ gen kháng ngoài cohort | kháng | bỏ sót | tỉ lệ bỏ sót |
|---|---|---|---|
| tổ hợp đã thấy khi huấn luyện | 334 | 19 | 0,057 |
| tổ hợp chưa từng thấy | 680 | 69 | 0,102 |

- **DH1 đạt:** 78,4 phần trăm ca bỏ sót có tổ hợp chưa từng thấy. **DH2 đạt:** nhóm tổ hợp đã thấy bỏ sót 5,69 phần trăm.
- **DH3 trượt:** nhóm tổ hợp lạ chỉ bỏ sót gấp **1,78** lần, em đoán ít nhất ba lần. **DH4 trượt:** tập huấn luyện có 56 tới 64 tổ hợp khác nhau (nhiều
  nhất 64), em đoán dưới 60.
- 816 bộ gen huấn luyện chỉ chứa chừng sáu chục tổ hợp vì 78,5 phần trăm trong số chúng không mang họ nào. Đó là giới hạn của cohort huấn luyện.

## Đợt DF: chỗ hơn của nút protein không đứng qua phép chia

Chốt trước ở `PREREGISTRATION_DF.md`. Bốn dự đoán, **cả bốn đạt**. Chạy lại bản CL đầy đủ (có nút protein và cạnh STRING) trên hai phép chia của đợt DC,
2026093 (tệ nhất cho CX) và 2026094 (tốt nhất), hạt 42, 200 epoch. Script `part_df.py`.

| trung bình năm thuốc | CL, có nút protein | CX, chỉ họ gene | chỗ hơn |
|---|---|---|---|
| phép chia đã công bố | 0,9691 | 0,9609 | **cộng 0,0083** |
| chia 2026093 | 0,9579 | 0,9336 | **cộng 0,0243** |
| chia 2026094 | 0,9756 | 0,9822 | **âm 0,0066** |

- **DF1 đạt** (trên 2026093, CL hơn CX). **DF2 đạt** (cả hai chỗ hơn mới nằm trong vòng 0,02 của cộng 0,0083). **DF3 đạt** (trung bình của CL biến thiên
  0,0176 qua ba phép chia). **DF4 đạt**: trên chia 2026094, **CX hơn CL**.
- Theo luật đọc đã chốt trước: **chỗ hơn 0,0083 của 810 nút protein và mọi cạnh STRING không đứng được**; nó đổi dấu khi đổi phép chia. Báo cáo phải nói
  "trong dao động của phép chia", không nói "nút protein góp".
- Lưu ý đã ghi trước: hai phép chia mới được chọn **theo kết quả của CX** (một tệ nhất, một tốt nhất), nên đây là phép soát biên, không phải khoảng tin cậy.

## Đợt DI: cho mô hình một cohort có mang các họ hiếm thì AMP chữa được, CHL thì không

Chốt trước ở `PREREGISTRATION_DI.md`, viết sau khi đợt DE chỉ ra độ hiếm và trước khi chạy lượt nào. Bốn dự đoán, **một trượt** (DI4). Script
`train_external_loso.py` và `part_di.py`. Bỏ một serovar ra ngoài, huấn luyện trên bảy serovar còn lại của cohort ngoài, 100 epoch, hai thuốc AMP và CHL.

| gộp tám serovar bị bỏ ra | n | kháng | luật bỏ sót | mô hình bỏ sót | so với đợt DA (huấn luyện nội bộ) |
|---|---|---|---|---|---|
| AMP | 2.121 | 526 | 11 | **12,0** | 60,0 |
| CHL | 2.099 | 99 | 2 | **26,0** | 6,0 |
| gộp | | 625 | 13 | 38,0 | 66,0 |

- **DI1, DI2, DI3 đạt.** Ở AMP, cho mô hình một cohort huấn luyện **có** `blaHERA` và `blaCTX M` thì bỏ sót đi từ 60,0 xuống **12,0**, gần bằng 11 của luật,
  và số ca mang họ danh mục hiếm có điểm dưới 0,5 đi từ 43 xuống **14**. Đó là xác nhận trực tiếp cho cách giải thích bằng độ hiếm ở mục DE. Và chỗ trùng khít của đợt CY quay lại: ở AMP, bỏ sót của mô hình
  bằng đúng bỏ sót của luật ở bảy trên tám serovar (chỉ Enteritidis lệch, 3 so với 2).
- **DI4 trượt** (trung bình diện tích ROC 0,9359, em đoán ít nhất 0,95), và chỗ kéo xuống là CHL: Infantis 0,579 và Anatum 0,773.
- **CHL đi ngược:** bỏ sót tăng từ 6,0 lên 26,0, trong đó 19 ô là Infantis. Mô hình vẫn thua luật rõ ở thuốc này.

### Phần làm sau: CHL ở Infantis hỏng vì mô hình học cả băng gene

33 trên 33 ca kháng CHL của Infantis mang `floR`, đúng như các serovar khác, nên luật bắt hết. Nhưng trong bảy serovar huấn luyện, `floR` gần như luôn đi
cùng `blaCMY` (tỉ lệ 0,867), còn ở Infantis chỉ 0,378; ngược lại Infantis có `aac` 0,865 và `aadA` 0,865 so với 0,050 và 0,133 (`part_di_bang.py`). Mô hình
học **cả băng gene** chứ không học từng gene, nên nó trượt ở băng lạ; bảng tra đọc từng gene nên không dính chuyện ấy.

**Một chỗ phải nói hẹp lại:** nhánh CHL của đợt DI mỏng. Cả cohort ngoài chỉ có 99 ca kháng CHL, và F1 ở ngưỡng 0,5 kém ở **mọi** serovar (0,000 tới
0,667), kể cả những ô diện tích ROC bằng 1,000. Checkpoint tốt nhất rơi vào epoch 75 tới 96 ở bốn ô, nên không phải chuyện dừng sớm, nhưng cách đọc
bằng băng gene vẫn là cách đọc một bảng nhỏ.

Gộp cả đêm lại, chỗ cắt ngoài cohort hỏng vì hai chuyện, cả hai đều là chuyện **dữ liệu huấn luyện**, không phải kiến trúc: gene cơ chế quá hiếm (AMP) và
gene cơ chế nằm trong một băng lạ (CHL ở Infantis).

## Đợt CY, phần làm sau: chỗ trùng khít là một phép tách thật

Một cách đọc phải loại trước: hai tập có thể trùng khít chỉ vì đồng điểm và luật phá đồng điểm của em may mắn. Không phải vậy
(`part_cy_tach.py`): ở **cả mười ô** mô hình nhân thuốc, điểm **nhỏ nhất** của nhóm mang họ danh mục cao hơn điểm **lớn nhất** của nhóm không
mang, khoảng cách hẹp nhất là 0,0428. Vậy mô hình tách hoàn toàn hai nhóm, và vì ngân sách của luật bằng đúng cỡ nhóm mang, hai tập gọi buộc
phải trùng khít.

## Đợt CY, phần làm sau: chỗ trùng khít vỡ ở đâu

Đợt CY đo trên 234 bộ gen tập kiểm nội bộ, nơi hai tập gọi trùng khít 98 trên 98. Cùng phép đo ấy ở cohort ngoài (`part_cy_ngoai.py`):

| gộp qua năm thuốc | ngân sách | chồng | mô hình gọi bộ gen không mang họ nào | ca luật gọi bị đẩy ra | luật bỏ sót | mô hình bỏ sót |
|---|---|---|---|---|---|---|
| gộp trung bình (CX) | 1.016 | 947 (0,932) | 69 | 69 | 24 | 88 |
| gộp tổng (DG) | 1.016 | 902 (0,888) | 114 | 114 | 24 | 135 |

Mô hình dùng **69 lần gọi** cho bộ gen không mang họ nào trong danh mục, và đúng 69 bộ gen mang họ bị đẩy khỏi ngân sách. 51 trong 69 là AMP. Vậy chỗ
trùng khít nội bộ vỡ theo một cách đo được: không phải mô hình xếp sai bên trong nhóm mang gene, mà nó tiêu ngân sách vào nhóm không mang.

## Những chỗ em sửa script cũ trong đêm nay

Ba tệp mã có sẵn được thêm tham số, **mặc định giữ nguyên hành vi cũ**, nên mọi kết quả đêm trước vẫn chạy lại ra đúng số cũ:

- `code/gr1_gcn/train_identity_amr.py`: thêm `--splits` (rỗng nghĩa là phép chia đã công bố), để đợt DF chạy bản CL trên phép chia khác.
- `code/gr1_gcn/train_families.py` (tệp mới của đêm nay): thêm `--pool sum` sau khi đợt CX đã chạy xong, mặc định `mean`; đợt DD được chạy lại sau khi thêm
  và ra đúng con số cũ.
- `code/gr1_audit/soat_so_deck.py`: đăng ký deck 82 và thư mục nguồn `results/gr1_era_20261209`.

Không tệp kết quả nào của đêm trước bị sửa. `part_da.py` và `da_ngoai_cohort.csv` giữ nguyên dù cách đo có lợi thế trong mẫu; phần đính chính nằm ở
`part_da2.py` và `da2_hai_danh_muc.csv`.
