# Mô hình tuyến tính thật ra dựa vào gene nào

## 1. Chồng lấn giữa các thuốc, top 20 trọng số

| | AMP | AUG | AXO | CHL | FOX |
|---|---|---|---|---|---|
| **AMP** | 20 | 3 | 3 | 1 | 3 |
| **AUG** | 3 | 20 | 9 | 1 | 12 |
| **AXO** | 3 | 9 | 20 | 0 | 12 |
| **CHL** | 1 | 1 | 0 | 20 | 0 |
| **FOX** | 3 | 12 | 12 | 0 | 20 |

AUG, AXO và FOX dùng chung 9 đến 12 trên 20 gene. CHL gần như không chung gene nào với chúng. AMP chỉ chung 3. Tức mô hình đã tách được theo nhóm kháng sinh chứ không học bừa.

## 2. Mang gene đó thì kháng thuốc không

| Gene | Số bộ gen mang | AMP kháng | AUG kháng | AXO kháng | CHL kháng | FOX kháng | Đồ thị protein thấy được |
|---|---|---|---|---|---|---|---|
| `FKE51_24750` | 65 | 1.00 | 1.00 | 1.00 | 0.58 | 1.00 | **không** |
| `EEK86_04735` | 59 | 1.00 | 1.00 | 1.00 | 0.59 | 1.00 | **không** |
| `group_8256` | 62 | 1.00 | 1.00 | 1.00 | 0.61 | 1.00 | **không** |
| `group_2239` | 49 | 1.00 | 1.00 | 1.00 | 0.67 | 1.00 | **không** |
| `floR` | 44 | 0.91 | 0.77 | 0.75 | 1.00 | 0.75 | **không** |
| *toàn cohort* | 1167 | 0.17 | 0.12 | 0.06 | 0.11 | 0.06 | |

Bốn gene đầu: **ai mang thì kháng cả bốn beta lactam, không trừ một mẫu nào**, trong khi nền chung chỉ 6% đến 17%. Đó đúng là dấu hiệu của một AmpC trên plasmid, kiểu blaCMY, vì nó cho đúng tổ hợp cefoxitin cộng ceftriaxone cộng amoxicillin clavulanic cộng ampicillin. `floR` thì ai mang cũng kháng chloramphenicol, đúng sách giáo khoa.

## 3. Vì sao nhánh đồ thị protein không thể thấy chúng

| Thuốc | Số gene trong top 20 ánh xạ được vào STRING | Là gene nào |
|---|---|---|
| AMP | 2 / 20 | `lpfC`, `shdA` |
| AUG | 1 / 20 | `napA` |
| AXO | 0 / 20 | không gene nào |
| CHL | 1 / 20 | `btsT` |
| FOX | 0 / 20 | không gene nào |

**Không một gene quyết định nào trong số đó nằm trong 812 cột mà nhánh đồ thị nhìn thấy.** Lý do có thể nói gọn: STRING dựng trên bộ protein tham chiếu của chủng LT2, tức các gene nhiễm sắc thể của một chủng chuẩn. Gene kháng thuốc ở đây là gene thu nhận, nằm trên plasmid, nên theo định nghĩa không có trong bộ tham chiếu. Bộ lọc homology vì vậy đã loại đúng những gene mang toàn bộ tín hiệu.

Điều này giải thích hai kết quả âm trước đó mà lúc ấy chỉ mô tả được chứ chưa quy được nguyên nhân: đồ thị protein là null, và phần thiếu do độ phủ lớn gấp ba lần phần thiếu do kiến trúc. Không phải đồ thị dở, mà là đồ thị được dựng trên tập gene không chứa câu trả lời.

---

## 4. Năm cột vô danh đó nằm trong tập mang allele nào (bổ sung A3 và A5)

`results/seqgraph_data/determ_allele.csv` có 71 allele kháng thuốc **có tên**
cho đúng 1.167 bộ gen này. ⚠️ Nguồn gốc đã kiểm lại 17/11: đây là cột
`Resistance Determinants` của chính bảng mẫu NARMS, không phải một pipeline chưa
từng thấy ma trận Roary. Đo theo **chiều chứa**, tức trong số bộ gen mang một
cột thì bao nhiêu phần mang một allele:

| Cột | Bộ gen mang | `P(blaCMY-2 \| cột)` | Phủ bao nhiêu phần blaCMY-2 | Số allele chứa cột | Số lớp thuốc |
|---|---|---|---|---|---|
| `FKE51_24750` | 65 | **1,0000** | 0,9848 | 1 | 1 |
| `group_8256` | 62 | **1,0000** | 0,9394 | 1 | 1 |
| `EEK86_04735` | 59 | **1,0000** | 0,8939 | 1 | 1 |
| `group_2239` | 49 | **1,0000** | 0,7424 | 1 | 1 |
| `group_2238` | 25 | **1,0000** | 0,3788 | 1 | 1 |
| `floR` *(đối chứng)* | 44 | — | — | 5 | 4 |
| `GR980_004837` *(top 20 CHL)* | 57 | — | — | 5 | 5 |

Hai dòng cuối là chỗ cho thấy phép đo **không** gán nhãn bừa. Cột `floR` nằm
đồng thời trong `floR`, `tet(A)`, `sul2`, `aph(6)-Id`, `aph(3'')-Ib`, tức bốn lớp
thuốc, và `GR980_004837` nằm trong `sul1`, `aadA2`, `blaCARB-2`, `floR`,
`tet(G)`, tức năm lớp. Đó là **đảo đa kháng**, và phép đo nói đúng như vậy. Năm
cột cassette thì rơi vào **đúng một** allele, **đúng một** lớp thuốc.

Quy tắc 19 của bổ sung A5 chốt trước rằng nếu allele chứa cassette không phải
một beta lactamase thì phải báo cáo là **thất bại** của giả thuyết cơ chế. Allele
đó là `blaCMY-2`. Giả thuyết được củng cố.

Giới hạn, theo quy tắc 13 và 18: đây là định danh bằng **đồng hành**, không phải
bằng **trình tự**. Câu được phép nói là "cột này đánh dấu đúng những bộ gen mang
`blaCMY-2`". Câu "cột này là gene `blaCMY-2`" cần BLAST.

## 5. Mỗi allele bị xé thành bao nhiêu cột

Đếm số cột Roary (từ 5 bộ gen mang trở lên) nằm từ 90% trở lên bên trong tập mang
của từng allele, và cột tốt nhất một mình phủ được bao nhiêu phần allele:

| Allele | Lớp thuốc | Bộ gen mang | Số cột nằm trong | Cột tốt nhất phủ | Hợp các cột phủ |
|---|---|---|---|---|---|
| `sul2` | sulfonamide | 109 | 354 | 0,6972 | 0,9817 |
| `floR` | phenicol | 107 | 106 | **0,4953** | 1,0000 |
| `sul1` | sulfonamide | 98 | 209 | 0,7755 | 1,0000 |
| `tet(A)` | tetracycline | 95 | 321 | 0,9789 | 1,0000 |
| `aph(6)-Id` | aminoglycoside | 82 | 101 | 0,6341 | 0,9878 |
| `aph(3'')-Ib` | aminoglycoside | 81 | 97 | 0,6420 | 0,9877 |
| `aadA2` | aminoglycoside | 79 | 71 | 0,7089 | 0,9367 |
| `blaCARB-2` | beta lactam | 73 | 117 | 0,9863 | 1,0000 |
| `blaCMY-2` | beta lactam | 66 | 92 | **0,9848** | 1,0000 |
| `tet(G)` | tetracycline | 57 | 49 | 0,9298 | 1,0000 |
| `blaTEM-1B` | beta lactam | 46 | 46 | 0,6957 | 0,9130 |
| `tet(B)` | tetracycline | 32 | 40 | 0,9688 | 1,0000 |
| `qnrB19` | quinolone | 23 | 7 | 0,5217 | 0,6087 |
| `aph(3')-Ia` | aminoglycoside | 22 | 7 | 0,3182 | 0,7273 |

Mọi allele đều bị xé. Nhưng `blaCMY-2` có một cột gói được 98% nó, còn `floR`
thì cột tốt nhất chỉ gói được 50%. Mục 7e của `SUMMARY_VI.md` dùng đúng hai con
số này để giải thích vì sao AXO với FOX chỉ cần 5 cột mà CHL cần 500.

Số liệu đầy đủ ở `annotation_cocarriage.csv`, `annotation_specificity.csv`,
`annotation_fragmentation.csv` và `annotation_curve_link.csv`.

---

## 6. Bảng S3 của bài báo gốc đã chú giải sẵn hai trong năm cột (ghi chú A8)

Chi tiết và bảng đầy đủ ở `PAPER_S3_VI.md`, số ở `paper_s3_crosscheck.csv`, code
ở `code/gr1_lineage/annotate_paper.py`.

Mục 4 của tệp này định vị năm cột cassette bằng phép đo chiều chứa trên bảng 71
allele có tên. Phụ lục bài báo gốc, bảng S3, chú giải trực tiếp hai trong năm cột
đó bằng pipeline chú giải của NCBI. Hai con đường độc lập, và chúng khớp nhau ở
mọi cột có tên gene:

| cột | chú giải trong bảng S3 | allele mà mục 4 đo được | `P(allele \| cột)` |
|---|---|---|---|
| `FKE51_24750` | C class beta lactamase CMY-2 | `blaCMY-2` | 1,0000 |
| `EEK86_04735` | IS1380 like element ISEc9 family transposase | `blaCMY-2` | 1,0000 |
| `CKP39_24515` | A class broad spectrum beta lactamase TEM-1 | `blaTEM-1B` | 0,9697 |
| `floR` | Chloramphenicol/Flufenicol efflux MFS transporter FloR | `floR` | 1,0000 |

`EEK86_04735` là transposase họ **ISEc9**, đúng loại nguyên tố vận chuyển
`blaCMY-2`. Đó là lời giải cho điều mục 4 đã đo: không bộ gen nào mang lẻ một
cột. Phân bố chính xác là 1.102 bộ gen mang 0 cột, **0 bộ gen mang đúng 1 cột**,
3 mang 2, 6 mang 3, 44 mang 4, 12 mang cả 5.

Hai cột còn lại của cassette (`group_8256`, `group_2239`, `group_2238`) không có
trong bảng S3 và vẫn là nhóm vô danh của Roary.

Ba cột khác trong bảng S3 của họ đáng ghi lại vì chúng là **hành khách**, không
phải determinant: `merT` và `merA` là gene kháng thuỷ ngân, đứng hạng 3 và 4 cho
AXO, với `P(sul2 | merA) = 0,9512` và `P(blaCMY-2 | merA) = 0,90`, tức nằm trên
cùng một integron. Cùng loại: `HF382_003898` (`P(sul2|cột) = 0,9762`),
`FER41_22475`, `CYN48_22375`, `GY345_004353` (cả ba khoảng 0,98),
`GRX98_004990` (`P(blaTEM-1B|cột) = 0,9688`), `HF382_003966`
(`P(floR|cột) = 1,0000`).
