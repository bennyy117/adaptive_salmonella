> **Đính chính 08/12/2026:** mục D2 ghi `blaHERA` gây **17** trong 27 ô báo nhầm của AXO. Con số đó
> đếm bộ gen mang `blaHERA` và không mang bla nào khác. Định nghĩa đúng cho câu hỏi này là "không
> mang họ nào khác **đang được liệt cho AXO**", và theo đó là **23** bộ gen, cũng kháng 0 trên 23;
> bỏ `blaHERA` khỏi AXO hạ báo nhầm của AXO từ 27 ô xuống 4 ô. Ngoài ra, phép soát hệ thống ngày
> 08/12 (`results/gr1_catalog_20261208/`) tìm thêm hai cặp liệt sai (`gyrA` cho CIP, `aph` cho GEN)
> và một cặp thiếu (`ant` cho GEN); bản bàn giao bốn dòng ở `BAN_GIAO_canon.md` của thư mục đó.

> **Đính chính 07/12/2026:** mốc "giải trình tự muộn" dựng từ số BioSample; dãy GCA độc lập một phần cũng gọi 118 bộ gen năm 2017 là muộn, mà năm đó có 0 bộ gen kháng trống. Câu đúng mức là bất đồng dồn vào **đợt 2015 và 2016**, không phải vào mọi bộ gen giải trình tự muộn. Xem `results/gr1_transfer_20261207/SUMMARY_VI.md` mục 4.

# Đêm 06/12/2026: phần dư mà luật tra gene không giải thích được

Chạy theo ba tệp chốt trước trong thư mục này (`PREREGISTRATION.md` cho Phần A và B,
`PREREGISTRATION_D_lab_mic.md` cho Phần D) và một tệp bổ sung hậu nghiệm (`ADDENDUM_A_posthoc.md`).
Chỉ dùng dữ liệu đã có trong máy, không tải gì, không huấn luyện mạng nào. Mã ở `code/gr1_residual/`.
Đính chính cho deck 54 và cho ngày 29/11 ở mục 5.

## 1. Bảy kết luận

**Một. Bộ gen "kháng mà trống gene" không giống chủng kháng đã mất nguyên tố; chúng giống chủng nhạy
bình thường bị gắn một kết quả kháng sinh đồ không thuộc về nó.** Phép thử chính, chốt trước và chưa
biết kết quả: 11 bộ gen kháng từ hai lớp thuốc trở lên mà không có gene (FN2+) thuộc dòng nào. Nếu
chúng là chủng kháng đã mất plasmid thì dòng của chúng phải giống dòng của bộ gen kháng có gene. Ước
lượng tỉ lệ "giống chủng kháng" là **0,07, khoảng 0,00 tới 0,28**; đối chứng rút từ chủng kháng cho
trung vị 1,00 và rút từ chủng nhạy cho 0,00, nên phép thử có hiệu lực. 10 trong 11 bộ gen nằm ở dòng
của chủng nhạy; trong 10 hàng xóm gần nhất của chúng trung bình chỉ 0,18 bộ gen kháng, bằng mức của
chủng nhạy (0,20), còn chủng kháng thật là 7,83.

**Hai. Bất đồng này là chuyện của đúng một đợt: chủng 2015 và 2016, giải trình tự hồi cứu sau 2 tới 3
năm.** 18 trên 416 bộ gen hồi cứu có ít nhất một ô kháng trống, so với 2 trên 751 bộ gen giải trình tự
ngay (tỉ số chênh 16,9, p 6 × 10⁻⁷). Chiều ngược lại, mang gene mà nhạy, **không** dồn vào đợt đó
(1 trên 416 so với 9 trên 751). Bên trong đợt hồi cứu: 18 so với 1 (p 0,00008, hậu nghiệm).

**Ba. Chúng đi thành chuỗi số mẫu liền nhau, và chuỗi gồm các chủng khác nhau.** 9 trong 20 bộ gen
kháng trống nằm cách một bộ gen kháng trống khác không quá 2 số mẫu; kỳ vọng nếu rải ngẫu nhiên trong
năm là 1,1 (p 0,00005, hậu nghiệm). Bốn chuỗi: 2015AM-0169 tới 0171, 0361 và 0362, 2016AM-1391 tới
1393, 2416 và 2417. Trong 8 cặp liền nhau, 3 cặp là họ hàng gần và 5 cặp là chủng khác hẳn. Mất
plasmid là chuyện của từng chủng, không có lý do đi theo số mẫu.

**Bốn. Vì vậy "sàn bỏ sót khoảng 3 phần trăm" không phải sàn của bài toán, nó là sàn của đợt 2015 tới
2016.** Luật tra gene bỏ sót 29 trên 413 ô kháng ở 2015 tới 2016 (7,0 phần trăm) nhưng 11 trên 508 ở
2017 tới 2022 (2,2 phần trăm), và 9 trong 11 ô đó nằm ở đúng hai bộ gen, một trong hai là ca quần thể
hỗn hợp đã thấy trong read thô ngày 29/11. Tính theo bộ gen: 18 trên 454 so với 2 trên 713.

**Năm. Streptomycin không được đo từ năm 2020, nên con số "báo nhầm 38" của ngày 29/11 sai.** Token
`S` không xuất hiện ở bộ gen nào của 2020, 2021, 2022 (0 trên 295), trong khi 31 bộ gen của ba năm đó
mang gene STR. Chỉ tính 2015 tới 2019: bắt đúng 124, bỏ sót 29, **báo nhầm 7** (0,97 phần trăm). Cặp
`aph(3'')-Ib` cộng `aph(6)-Id` kháng 51 trên 52 và `aadA2` một mình kháng 51 trên 52, không phải 0,77
và 0,80. Trong 29 ca bỏ sót, 12 ca thuộc các bộ gen kháng trống nhiều thuốc ở trên; 17 ca chỉ kháng
STR thì rải đều theo năm (9 trên 416 hồi cứu, 8 trên 456 đo ngay), không đi thành chuỗi, dòng ngẫu
nhiên: đó là hình ảnh của chủng hoang dã đọc sát breakpoint.

**Sáu. Dưới breakpoint có tín hiệu di truyền thật, và em đã đoán sai điều này.** Trong 919 bộ gen
không mang gene nào, MIC nhóm nhạy theo dòng rõ rệt: chủng cụm 98 đọc CHL bằng 8 ở 82 phần trăm, cụm
90 chỉ 42 phần trăm, và cụm 98 cao hơn ở cả tám năm. Cụm 84 đọc FOX từ 4 ở 90 phần trăm (nơi khác 12
tới 22) và AMP từ 2 ở 71 phần trăm (nơi khác 6 tới 10). Dòng thêm 0,11 tới 0,14 AUC so với chỉ biết
năm ở CHL, FOX, AMP (hoán vị trong năm, p 0,005). FIS thì ngược lại, gần như toàn là đợt đo. Nhưng
thứ này chỉ đáng 1,3 tới 1,6 điểm đúng bậc và không đổi EA.

**Bảy. Cohort ngoài có sẵn 19.210 kết quả MIC đo thật mà chưa ai đổi thành nhãn.** Ngày 29/11 chỉ giữ
bản ghi lab có chữ `Resistant` hoặc `Susceptible`. 1.656 bộ gen khác có MIC broth dilution mà cột kiểu
hình bỏ trống, trong đó có toàn bộ 350 bộ gen Saintpaul. Xếp lớp theo CLSI (đối chiếu với 2.613 bản
ghi có cả hai): số bộ gen có nhãn đo tăng **2,7 tới 4,2 lần** ở 6 trên 7 thuốc chính, tỉ lệ ô chỉ có
nhãn máy từ 75,9 xuống 33,2 phần trăm. Trên 1.510 ô kháng mới, luật bỏ sót 2,2 phần trăm và báo nhầm
0,75 phần trăm, không kém trên nhãn cũ.

## 2. Phán xử các dự đoán chốt trước

| mã | dự đoán | đo được | kết quả |
|---|---|---|---|
| A2 | FN2+ gấp 3 lần FP2+ và p dưới 0,05 thì bác tráo đối xứng | 11 so với 3, p 0,057 | không đạt ngưỡng p |
| A3 | π của FN2+ không quá 0,50 | 0,07 [0,00; 0,28], đối chứng 1,00 và 0,00 | đúng |
| A4 | dưới 30 phần trăm FN2+ có hàng xóm trong vòng 10 gene | 0 trên 11 | đúng |
| A5 | không quá 20 phần trăm FN2+ còn backbone | 2 trên 11, tức 18,2 phần trăm | đúng, sát ngưỡng |
| A6b | trong năm 2016, nhóm hồi cứu có tỉ lệ cao hơn | 6 trên 201 so với 0 trên 36, p 0,60 | đúng chiều, không đủ lực |
| B1i | AUC theo năm từ 0,60 ở ít nhất 2 trên 4 thuốc | FOX 0,607 và FIS 0,752 | đúng, sát ngưỡng |
| B1ii | dòng thêm dưới 0,03 AUC ở cả 4 thuốc | CHL 0,141; FOX 0,111; AMP 0,122; FIS 0,023 | **sai** ở 3 trên 4 |
| B2 | tương quan dương ở ít nhất 4 trên 6 cặp, trung bình 0,05 tới 0,25 | 6 trên 6, trung bình 0,131 | đúng |
| B3 | ca CHL trung gian không gene có điểm lệch chung cao hơn | trung vị 1,31 so với −0,09, p 0,005 | đúng |
| B4a | thêm năm tăng đúng bậc 0,01 tới 0,05 | 0,0127 | đúng |
| B4b | thêm dòng tăng ít hơn thêm năm | 0,0158 so với 0,0127 | **sai** |
| D0 | breakpoint học được đạt 0,99 ở ít nhất 8 trên 10 thuốc | 9 trên 10 | đúng, nhưng thuật toán có lỗi |
| D1 | nhãn đo tăng gấp đôi ở ít nhất 5 trên 7 thuốc | 6 trên 7 | đúng |
| D2 | trên ô mới: bỏ sót không quá 0,10, báo nhầm không quá 0,03 | 0,021 và 0,008 | đúng |
| D3 | nhãn máy trùng nhãn đo mới dưới 0,85 ở CHL và GEN | CHL 0,9993; GEN 0,973 | **sai**, và sai có ích |
| D4 | số ô đủ lực từ 32 trở lên | 34 và 35 | đúng |

16 dòng, 12 đúng, 3 sai, 1 không đạt ngưỡng. A2 là dòng em đã ghi trước là biết gần hết kết quả.

## 3. Phần A chi tiết

Định nghĩa chốt trước: kháng là `R`, mức I không tính. Sáu lớp có luật có hoặc vắng gene: beta lactam
(AMP hoặc AXO), CHL, FIS, TET, Gen, Cot. STR báo riêng.

### A1. Kiểm kê
1.137 bộ gen khớp cả sáu lớp. 30 bộ gen bất đồng: 9 bộ có đúng một lớp kháng trống, **11 bộ có từ hai
lớp** (FN2+), 7 bộ có một lớp mang nhạy, 3 bộ có hai lớp. Không bộ gen nào vừa kháng trống vừa mang
nhạy. 17 trong 20 bộ gen kháng trống có cột determinant ghi `No determinants detected`; 3 bộ còn lại
là bộ gen đa kháng thiếu đúng một gene, trong đó một ca là lỗ hổng của luật Gen do em viết
(`aac(6')-IIc` gây kháng gentamicin mà luật không liệt kê).

### A2. Đối xứng
Theo quy tắc chốt trước thì **không bác** được tráo mẫu đối xứng (p 0,057). Nhưng ba bộ gen FP2+ không
phải ảnh gương của FN2+: cả ba chỉ mang gene cassette của integron, nhạy hoàn toàn, thuộc 2017, 2019,
2020. Bên trong đợt hồi cứu (hậu nghiệm): 9 FN2+ so với 0 FP2+, p 0,004.

### A3. Dòng
| cụm K150 | Q, kháng có gene | P, nhạy trống gene | FN2+ | 17 bộ gen kháng trống |
|---|---:|---:|---:|---:|
| 90 | 0,043 | 0,412 | 0,545 | 0,706 |
| 98 | 0,021 | 0,279 | 0,273 | 0,176 |
| 105 | 0,326 | 0,010 | 0,091 | 0,059 |
| 75 | 0,321 | 0,002 | 0,000 | 0,000 |
| cụm khác | 0,289 | 0,307 | 0,091 | 0,059 |

Độ nhạy với tập tham chiếu (A15, hậu nghiệm): bỏ hết bộ gen mang `blaCMY-2` và `blaCARB-2` khỏi Q để
chỉ còn các nguyên tố nhỏ, π của 17 bộ gen kháng trống vẫn là 0,06 [0,00; 0,27], đối chứng 0,83 và
0,07.

Cách nhìn khác cho cùng một điều (A16, hậu nghiệm). Ở 2015 tới 2016, 15 bộ gen kháng trống chia theo
ba nhóm cụm (90 và 98; 75 và 105; còn lại) là **13, 1, 1**. Nếu lỗi rơi ngẫu nhiên lên chủng nhạy thì
kỳ vọng 11,3; 0,2; 3,5 (p đa thức chính xác 0,083, khớp). Nếu là mất nguyên tố với cùng một tỉ lệ ở
mọi chủng kháng thì kỳ vọng 2,5; 9,5; 3,0 (p 9 × 10⁻⁹, bác). Muốn giữ giả thuyết mất nguyên tố thì
phải chấp nhận tỉ lệ mất 43 phần trăm ở cụm 90 và 98 nhưng 1,5 phần trăm ở cụm 75 và 105.

### A4 và A10. Hàng xóm và kiểu hình
Không bộ gen FN2+ nào có hàng xóm trong vòng 10 gene, nên chúng không phải bản giải trình tự lại của
một chủng khác trong cohort. Hàng xóm gần nhất của cả 11 bộ gen đều là bộ gen nhạy trống gene. Kiểu
hình của chúng lại là kiểu hình của **dòng khác**: tập kháng `BL C Su T` có ở 92 bộ gen khớp, 44 ở cụm
75 và 28 ở cụm 105, trong khi hai bộ gen FN2+ mang kiểu hình đó nằm ở cụm 98 và 90. Trong số bộ gen
kháng thật, 73 phần trăm có một bộ gen khớp khác cùng tập kháng ngay trong cụm của nó; ở FN2+ chỉ 3
trên 11 (p 0,002, hậu nghiệm).

### A5. Backbone
Cột đánh dấu dựng được cho 8 trên 11 mốc. Bộ gen kháng thật: 181 trên 187 có điểm từ 0,50. Bộ gen
nhạy: 19 trên 915. FN2+: 2 trên 11, và cả hai đều có lời giải. 2015AM-0170 đạt 0,70 chỉ ở bộ cột của
`sul2`, bộ cột kém đặc hiệu nhất (15 bộ gen nhạy cũng vượt 0,50). 2019AM-1167 đạt 0,50 ở `tet(A)`,
đúng bộ gen mà read thô ngày 29/11 đã thấy integron ở độ sâu thấp. Hai nguồn độc lập cùng chỉ một ca
quần thể hỗn hợp, và 9 ca còn lại không có dấu vết nào của nguyên tố.

### A6 và A9. Thời điểm và số mẫu
| năm | n | hồi cứu | có ô kháng trống | FN2+ | có ô mang nhạy |
|---|---:|---:|---:|---:|---:|
| 2015 | 217 | 214 | 12 | 8 | 0 |
| 2016 | 237 | 201 | 6 | 1 | 1 |
| 2017 tới 2022 | 713 | 1 | 2 | 2 | 9 |

Trong năm 2016, cả 6 ca đều ở nhóm độ trễ 3 năm (6 trên 194), 0 trên 36 ở nhóm đo ngay. Chuỗi
2016AM-2415 tới 2417 đáng ghi riêng: 2415 kháng A, mang `blaTEM-1B`, giải trình tự ngay; 2416 và 2417
kháng A, trống gene, giải trình tự sau 3 năm, và là một chủng khác với 2415.

### Cách đọc chung, và giới hạn
Dấu vết khớp nhất: tế bào được đo kháng sinh đồ và tế bào được giải trình tự không phải cùng một quần
thể, theo một chiều (kháng sinh đồ thấy thêm tính kháng), xảy ra theo lô ở thời kỳ mà hai việc cách
nhau vài năm. Nuôi cấy lẫn, nhiễm chéo lúc đo, hoặc gán nhầm kết quả theo lô đều cho đúng hình ảnh đó.
Em **không** phân biệt được ba cách này.

Thứ chưa loại được: mất plasmid ở vật chủ lạ. Nếu plasmid chỉ kém bền ở các dòng vốn ít mang nó thì
phân bố dòng cũng lệch về cụm 90 và 98. Bằng chứng chống lại cách đọc đó là gián tiếp: kiểu hình thuộc
dòng khác (A10), chuỗi số mẫu gồm các chủng khác nhau (A9), và tỉ lệ mất 43 phần trăm là rất cao. Muốn
chứng minh phải quay lại chủng lưu.

Dấu vết read không dùng được: nhánh read thô chỉ lưu gene phủ từ 30 phần trăm, và 2 trên 12 đối chứng
âm cũng có vết một read.

### A8. Luật không học so với panel có học
Trên 5 thuốc và 1.167 bộ gen, nhãn gộp I như tệp của bài báo: luật sai 44 ô (38 bỏ sót, 6 báo nhầm),
hồi quy logistic trên panel 71 allele dưới L150v sai 87 ô. Luật đúng mà panel sai: **44 ô**; ngược
lại: **1 ô**; cả hai sai: 43 ô (McNemar p 3 × 10⁻¹²). Việc huấn luyện trên panel tốn 44 ô so với chỉ
tra panel, phần lớn là bộ gen mang `blaCARB-2` ở fold giữ dòng của nó (đã mổ ở mục 7j ngày 17/11).

## 4. Phần B và D chi tiết

### B1. Đợt đo hay bộ gen (919 bộ gen không gene, chỉ ô không kháng)
| thuốc | AUC chỉ năm | AUC chỉ dòng | năm cộng dòng | dòng thêm | p hoán vị | năm cộng accessory, giữ trọn dòng |
|---|---:|---:|---:|---:|---:|---:|
| CHL, từ 8 so với tới 4 | 0,564 | 0,664 | 0,705 | 0,141 | 0,005 | 0,597 |
| FOX, từ 4 so với tới 2 | 0,607 | 0,658 | 0,718 | 0,111 | 0,005 | 0,603 |
| AMP, từ 2 so với 1 | 0,564 | 0,661 | 0,685 | 0,122 | 0,005 | 0,651 |
| FIS, từ 32 so với tới 16 | 0,752 | 0,558 | 0,775 | 0,023 | 0,005 | 0,655 |

Tỉ lệ đọc ở nửa trên, theo cụm K150 (trong ngoặc là số bộ gen):

| thuốc | cụm 90 (387) | cụm 98 (254) | cụm 66 (50) | cụm 84 (42) | cụm khác (184) |
|---|---:|---:|---:|---:|---:|
| CHL | 0,421 | 0,823 | 0,140 | 0,619 | 0,565 |
| FOX | 0,116 | 0,216 | 0,200 | 0,905 | 0,234 |
| AMP | 0,061 | 0,103 | 0,080 | 0,714 | 0,126 |
| FIS | 0,554 | 0,599 | 0,760 | 0,405 | 0,522 |

Hiệu ứng đợt đo cũng có thật: FIS từ 32 chiếm 88 phần trăm năm 2015 nhưng 19 phần trăm năm 2020 và 11
phần trăm năm 2022; FOX từ 4 chiếm 47 phần trăm năm 2020, các năm khác 12 tới 27.

Giữ trọn dòng thì tín hiệu còn 0,60 tới 0,65: nó là chuyện của dòng, chuyển sang dòng chưa thấy thì
yếu. Cột "chỉ năm, giữ trọn dòng" cho AUC dưới 0,5 ở CHL và AMP; em không diễn giải con số đó, vì
thành phần dòng đổi theo năm nên năm và dòng lẫn nhau khi chia theo dòng.

### B2 và B3. Lệch chung
Sau khi trừ trung bình theo năm, cả 6 cặp thuốc tương quan dương, mạnh nhất FOX với AMP (0,355). Điểm
lệch chung theo dòng: cụm K300 giải thích 12,8 phần trăm phương sai, hoán vị trong năm cho 1,5. Bảy bộ
gen không gene có CHL bằng 16 có điểm lệch chung **tính từ các thuốc khác** cao hơn hẳn (trung vị 1,31
so với −0,09, p 0,005): chúng là đuôi của một lệch nhiều thuốc, không phải lỗi rời rạc. Chúng rải ở 7
cụm và 6 năm, nên không phải một dòng và không phải một đợt. Bốn bộ gen TET bằng 8 thì không có hình
ảnh đó (p 0,44).

### B4. Trần của đúng bậc (7 thuốc, CV 5 phần lặp 5 lần)
| | sàn | tổ hợp gene | nhân năm | nhân dòng |
|---|---:|---:|---:|---:|
| đúng bậc | 0,701 | 0,814 | 0,826 | 0,830 |
| EA | 0,865 | 0,984 | 0,984 | 0,984 |

Lợi ích dồn vào hai thuốc: FIS nhờ năm (0,602 lên 0,731), CHL nhờ dòng (0,603 lên 0,678).

### D0. Breakpoint, và lỗi trong thuật toán em chốt
Thuật toán chốt trước lấy `S_max` là giá trị lớn nhất từng được ghi S. Sáu bản ghi mức trung gian được
người nộp ghi là `Susceptible`, nên nó học ra `S_max` bằng 16 cho AUG, CHL, FOX và 8 cho GEN: "đạt" ở
9 trên 10 thuốc nhưng xếp sai lớp các giá trị trung gian. Biến thể CLSI khớp mọi bản ghi còn lại: 8
trên 10 thuốc đạt 0,99; AUG được 0,9854 và CIP 0,9887, nên hai thuốc đó **không** được suy nhãn. Mọi
con số từ D1 trở đi dùng biến thể CLSI; bảng của biến thể chốt trước vẫn lưu.

Dấu trống của `measurement_sign` là giá trị chính xác: ở bản ghi Thermo Fisher dấu chỉ được ghi khi bị
chặn, giá trị giữa thang không có dấu, và không bản ghi nào của nhà cung cấp đó ghi dấu bằng.

### D1. Độ phủ (biến thể CLSI)
| thuốc | nhãn lab 29/11 | sau khi thêm MIC | gấp | ô chỉ có nhãn máy, trước | sau |
|---|---:|---:|---:|---:|---:|
| AMP | 826 | 2.275 | 2,75 | 0,691 | 0,150 |
| AXO | 505 | 1.954 | 3,87 | 0,811 | 0,270 |
| CHL | 823 | 2.253 | 2,74 | 0,692 | 0,158 |
| FIS | 423 | 1.761 | 4,16 | 0,842 | 0,342 |
| FOX | 494 | 1.933 | 3,91 | 0,815 | 0,277 |
| TET | 823 | 2.264 | 2,75 | 0,692 | 0,154 |
| AUG | 430 | 430 | 1,00 | 0,839 | 0,839 |
| NAL | 542 | 1.992 | 3,68 | 0,797 | 0,255 |
| GEN | 782 | 2.202 | 2,82 | 0,707 | 0,174 |

Theo serovar, số bộ gen có nhãn đo AMP: Saintpaul 0 lên 350; Heidelberg 68 lên 350; Enteritidis 124
lên 347; Anatum 182 lên 348; Kentucky 167 lên 347; Montevideo 26 lên 134; Newport 100 lên 162;
Infantis 159 lên 237. Ở 262 tới 268 ô có cả kiểu hình ghi sẵn lẫn nhãn suy từ MIC, hai nguồn trùng
nhau 100 phần trăm.

### D2. Luật tra catalog trên nhãn mới (chú giải thống nhất của 20/11)
| tập | ô kháng | bỏ sót | báo nhầm | tỉ lệ bỏ sót | tỉ lệ báo nhầm |
|---|---:|---:|---:|---:|---:|
| ô đã có nhãn lab từ 29/11 | 633 | 21 | 20 | 0,033 | 0,0064 |
| ô mới từ MIC | 1.510 | 33 | 51 | 0,022 | 0,0075 |
| riêng Saintpaul, ô mới | 507 | 12 | 19 | 0,024 | 0,0129 |

Trên toàn bộ nhãn đo gộp: AMP bỏ sót 11 trên 526; AXO 8 trên 177; CHL 2 trên 99; FIS 11 trên 255; FOX
2 trên 159; TET 19 trên 874. Một lỗi của catalog lộ ra: `FAM_DRUG["AXO"]` có `blaHERA`, nhưng 17 bộ
gen chỉ mang `blaHERA` thì kháng AMP 17 trên 17 và kháng AXO **0 trên 17**. Nó gây 17 trong 27 ô báo
nhầm của AXO. Em không sửa `canon.py` (nó là đường chạy của kết quả đã công bố), chỉ ghi lại.

### D3. Nhãn máy so với nhãn đo mới
Trên ô mới, nhãn máy trùng nhãn đo ở AMP 0,981; AXO 0,988; **CHL 0,9993**; FIS 0,988; FOX 0,997; TET
0,979; NAL 0,995; **GEN 0,973**. Dự đoán của em sai. Mổ ra: con số 0,677 và 0,638 của ngày 29/11 đến
gần như toàn bộ từ bộ gen có kiểu hình đo bằng **agar dilution**. Với CHL: Anatum 131 ô máy gọi kháng
mà lab gọi nhạy (129 bản ghi agar dilution nhạy); Enteritidis 77; Infantis 32; Newport 18. Ở các bộ
gen có MIC broth dilution của chính bốn serovar đó, máy trùng 99,6 tới 100 phần trăm. Luật tra gene
đứng về phía lab ở cả hai tập. Vậy mô hình của BV BRC không dở chung ở CHL và GEN; nó sai trên một
nhóm khoảng 250 bộ gen cụ thể, và em **chưa biết** vì sao.

### D4. Đường cong 18/11 trên nhãn đo đầy đủ
Chú giải thống nhất, 2.518 bộ gen, 34 ô đủ lực, mã `run_scaling.py` không sửa một dòng:

| số bộ gen huấn luyện | 175 | 350 | 700 | 1.215 | 1.626 |
|---|---:|---:|---:|---:|---:|
| AP | 0,9508 | 0,9500 | 0,9514 | 0,9522 | 0,9541 |
| tỉ lệ bỏ sót | 0,2107 | 0,1184 | 0,0648 | 0,0615 | 0,0598 |

- P1 (tất cả trừ 700 dưới 0,02): +0,0027 [−0,0022; 0,0085], đạt. Câu "sau 700 bộ gen thêm nữa không
  mua được gì" **đo được trở lại**, lần này trên nhãn đo, và đúng cho cả AP lẫn bỏ sót.
- Câu "175 bộ gen là đủ" đúng cho AP, **sai cho bỏ sót** (0,21 ở 175, 0,065 ở 700).
- P2 (đa dạng serovar ở ngân sách 200): +0,0207 [0,0079; 0,0375], dương nhưng dưới ngưỡng 0,05; K bằng
  1 chỉ gom được trung bình 145 bộ gen nên con số này còn lẫn số lượng.
- Mô hình học trừ luật: AP +0,0255 [0,0017; 0,0545] với luật chưa phá hoà (mốc này thiệt 0,005 tới
  0,011, xem 8q ngày 21/11), nên không phân định. Về bỏ sót: luật 0,030, mô hình học 0,060.
- Với chú giải NDARO cũ (như 18/11 và 29/11), đường cong không phẳng: AP 0,919 lên 0,945 và bỏ sót
  0,26 xuống 0,115. Đó là mô hình dùng thêm dữ liệu để học vật thế thân cho `sul` bị gọi thiếu, đúng
  cơ chế đã mổ ngày 20/11.

## 5. Đính chính và đối chiếu

Chi tiết ở `CORRECTION_deck54.md` và `CORRECTION_cho_20261129.md` cùng thư mục.

**Deck 54** (`slides/54_findings.pptx` và bản tiếng Việt, em dựng tối 06/12):
1. Slide 10 đọc khoá bộ gen bằng số thực nên mất và gộp nhầm một số bộ gen. Con số đúng: 1.615 bộ gen
   thay vì 1.451; đúng ba mức 0,929 thay vì 0,933; luật bắt 135 trên 152 ca R thay vì 120 trên 134;
   95 ca I thay vì 82. Kết luận của slide không đổi.
2. Slide 7 và slide kết luận viết "ca bỏ sót STR nội bộ không phải chủng hoang dã ở MIC 32". Câu đó
   **quá tay**: 17 trên 29 ca chỉ kháng STR rải đều theo năm và theo dòng, đúng hình ảnh chủng hoang
   dã sát breakpoint; 0 trên 26 chủng đo chính xác ở cohort ngoài không loại được một đuôi nhỏ.
3. "Một bảng tra thắng mọi mô hình của dự án" **không mới**. Mục 7 ngày 17/11 đã cho một luật bốn gene
   thắng cả hai mô hình ở AXO và FOX trên đúng 234 mẫu test; mục 7g và 7l cho panel 71 allele hơn kiến
   trúc 0,0799 AP và 75 ca kháng; mục 8f ngày 21/11 cho luật bỏ sót ít hơn mọi mô hình học trên nhãn
   sạch. Phần deck 54 thêm được: luật theo dược lý trên cột determinant thắng ở cả 5 thuốc, và phép so
   luật không học với panel có học ở A8.
4. Bảng tra MIC đạt EA 0,980 gần trùng Exp A ngày 28/09 (RF trên allele: EA 0,969, đúng bậc 0,810).
   Phần mới là hồi quy GCN gốc nằm dưới cả mức sàn.

**Ngày 29/11** (`results/SUMMARY_20261129_VI.md`):
1. STR nội bộ: báo nhầm 7, không phải 38. Mô hình hồi quy logistic 71 allele cho STR (bắt 92, sót 61,
   nhầm 29) huấn luyện với 295 bộ gen không đo bị coi là nhạy, nên con số đó không dùng được.
2. "Saintpaul không có một nhãn lab nào": đúng với cột kiểu hình, nhưng Saintpaul có 4.614 bản ghi MIC
   broth dilution. "Số bộ gen có nhãn đo thật chỉ 423 tới 826 mỗi thuốc" thành 1.761 tới 2.275.
3. "Máy trùng lab chỉ 0,677 ở CHL và 0,638 ở GEN": chỉ đúng trên nhóm đo bằng agar dilution.
4. Đường cong mở rộng cohort: "không còn chỗ dựa" nay đo lại được (D4).

## 6. Không được nói

- Không được gọi 17 bộ gen kháng trống là "tráo mẫu", "nhiễm chéo" hay "mất plasmid" như một sự kiện.
  Các phép đo chỉ dịch xác suất giữa các khả năng; muốn chứng minh phải quay lại chủng lưu.
- Không được nói kết quả này bác bỏ kết luận của ngày 29/11 về read thô. Nó đứng trên cùng hướng: gene
  không có trong DNA, và đây là lời giải thích vì sao.
- Không được suy từ Typhimurium sang serovar khác, cũng không ngược lại.
- Không được nói nhãn suy từ MIC là kiểu hình do phòng thí nghiệm ghi. Nó là MIC đo thật qua một phép
  xếp lớp do em dựng; mọi bảng phải tách hai nguồn (`*_source.csv`).
- Không được dùng AUG và CIP ở bảng nhãn mở rộng: hai thuốc đó không đạt ngưỡng đối chiếu.
- Phần B không nói gì về AXO và TET, vì nhóm nhạy của hai thuốc đó gần như không biến thiên.
- Không được nói "dưới breakpoint có tín hiệu nên mô hình sẽ tốt hơn". Tín hiệu đó đáng 1,6 điểm đúng
  bậc, không đổi EA, và yếu đi khi chuyển sang dòng chưa thấy.

## 7. Việc còn lại

1. Hỏi người giữ cohort xem 2015 và 2016 có được nuôi cấy lại trước khi giải trình tự không, và các số
   mẫu liền nhau có đi cùng một đĩa hay một lô không. Đây là câu hỏi rẻ nhất và đóng được Phần A.
2. Chạy lại mọi con số nội bộ của STR chỉ trên 2015 tới 2019 (đã làm cho luật, chưa làm cho mô hình).
3. Nhãn mở rộng của cohort ngoài mở lại ba việc: LOSO trên nhãn đo cho 8 serovar thay vì 6, nhánh
   Saintpaul lần đầu có nhãn đo, và đo lại các kết luận chuyển serovar cũ.
4. Hỏi BV BRC vì sao mô hình của họ lệch ở nhóm agar dilution.
5. Thêm `aac(6')-IIc` vào luật Gen, và ghi chú `blaHERA` không gây kháng AXO.

## 8. Tệp

| nội dung | tệp |
|---|---|
| Chốt trước Phần A và B | `PREREGISTRATION.md` |
| Bổ sung hậu nghiệm A9 tới A16 | `ADDENDUM_A_posthoc.md` |
| Chốt trước Phần D | `PREREGISTRATION_D_lab_mic.md` |
| Kết quả Phần A | `a1_*.csv` tới `a16_*.csv`, `part_a_console.txt`, `part_a_posthoc*_console.txt` |
| Kết quả Phần B | `b1_*.csv` tới `b4_*.csv`, `part_b_console.txt`, `part_b_rest_console.txt` |
| Kết quả Phần D | `d0_*.csv` tới `d3_*.csv`, `part_d_console.txt` |
| Bảng nhãn đo mở rộng | `external_labels_lab_plus_mic_clsi.csv` và `*_source.csv` |
| Đường cong D4 | `../gr1_scaling_labmic_20261206/{unified,ndaro}/` |
| Mã | `code/gr1_residual/` |
