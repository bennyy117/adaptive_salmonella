# Kiểm toán độc lập bốn đêm trước (08/12/2026, đêm thứ năm)

> **Đính chính đêm thứ mười bốn (08/12/2026).** Hai mục dưới, "Làm thế nào, và làm được bao nhiêu" và
> "Chưa kiểm toán", ghi rằng nhóm các đợt W, Y, Z, AA **không chạy được**. Sai. Kiểm toán viên của nhóm ấy
> đã viết mười hai tệp `code/gr1_audit/audit_thr_yab_*.py` và chạy chín phần (C1 tới C7b) lúc 17:54 tới
> 18:48 ngày 07/12; console nằm ngay trong thư mục này (`thr_yab_*`). Nó hết hạn mức trước khi viết báo
> cáo, và em đã không mở thư mục ra xem. Đêm thứ mười bốn (đợt BQ) em đọc hết, tự tính lại mọi chỗ khác bản
> gốc bằng `code/gr1_audit/xac_minh_bq.py`, và ghi ở đầu và cuối `gr1_era_20261208/SUMMARY_VI.md`. Gọn lại:
> mọi con số đầu đề tái lập; năm cách đọc đổi. X2 có lỗi mã và chấm lại là trượt; "mức phạt biến mất" so
> hai chỗ cắt khác nhau, cùng cắt thì còn +0,0295; "đừng đoán tỉ lệ từ dữ liệu" chỉ đúng với điểm thô, EM
> sau Platt lấy lại 76 phần trăm; "75 phần trăm là chỗ cắt" thành 40 tới 77 tùy cách so; bất đối xứng của
> L2 là đổi bỏ sót lấy báo nhầm, tổng lỗi +40,6 và +46,2 ô. Phép soát từng con số của deck 57 tới 63 đã làm
> ở đêm thứ sáu (cuối tệp này). Mục "Chưa kiểm toán" vì thế nay trống.

## Làm thế nào, và làm được bao nhiêu

Mười hai nhóm luận điểm, mỗi nhóm một kiểm toán viên viết mã **mới** từ dữ liệu thô, không gọi
`cat.py` hay `common.py`, không đọc `verify.py` (vì `verify.py` do chính em viết, nên không phải bằng
chứng độc lập). Mỗi chỗ lệch dự định có hai agent phân xử: một tính lại theo đường thứ ba, một đọc cả
hai mã để tìm chỗ rẽ.

**Làm được tám nhóm trên mười hai**: J tới O cùng V và AB; AC và AD; AE và AF; AG; AH; AI và AJ; AK;
AL. **Bốn nhóm không chạy được** vì hết hạn mức của mô hình chạy agent: các đợt P tới U, các đợt W,
Y, Z, AA, và hai phép soát tài liệu (mọi con số của deck 57, 58, 60 và của deck 61, 62, 63 cùng chỉ
mục). Phần phân xử chéo cũng hỏng gần hết: chỉ hai luận điểm (AH C2 và C3) được hai agent phân xử, cả
hai xác nhận kiểm toán viên đúng và kết luận không đổi.

Nên mọi chỗ **lớn** dưới đây em tự tính lại, bằng mã của em, trước khi sửa bất cứ tệp nào:
`code/gr1_audit/xac_minh_dem5.py` (bộ gen trùng, mức nền theo serovar, nhãn CIP, MIC CIP đo thật) và
`code/gr1_audit/xac_minh_ag_oceania.py` (chạy lại đúng phép chia của đợt AG khi bỏ lô Oceania), cộng
đọc lại mã gốc ở các dòng mà kiểm toán viên chỉ ra. Cột "ai kiểm" ghi rõ chỗ nào chỉ có kiểm toán
viên.

## Kết quả chung

**Mọi con số đầu đề của tám nhóm đều tái lập đúng bằng đường độc lập.** Không chỗ nào sai số học.
Cái sai nằm ở chỗ khác: em suy từ con số ra nhiều hơn con số cho phép, em dùng phép kiểm coi các ô
của cùng một bộ gen là độc lập, và có hai lỗi dữ liệu nền mà chưa đợt nào thấy (131 bộ gen ngoài bị
đếm hai lần; nhãn CIP gộp mức trung gian vào nhạy). Ba khuyến nghị đổi.

## Mười chỗ lớn

| # | điều em đã viết | điều đúng | ai kiểm |
|---|---|---|---|
| 1 | Nhóm nhãn `kieu_hinh` của cohort ngoài có 75,9 phần trăm là dự đoán XGBoost, nên đợt AK loại nó | 0 trên 5.568 ô `kieu_hinh` dựa trên bản ghi máy. Cả hai nhóm là phòng thí nghiệm; 75,9 phần trăm là của bảng nhãn cũ. AUG cũng **có** MIC đo ở cả 1.409 bộ gen nhóm MIC, bị bỏ vì CLSI và chữ ghi chỉ trùng 0,9854 | em tự bắt trước (đợt AM), ba kiểm toán viên xác nhận |
| 2 | Mức nền ngoài cohort 1,12 phần trăm; nội bộ thừa 13,2 bộ gen, p = 3 nhân 10 mũ trừ 8; lô 2015 và 2016 gấp mười sáu lần mức nền; nửa 2017 tới 2022 khớp hệt mức nền | Mức nền ấy không chuyển được sang cohort khác: theo serovar nó chạy từ 0 trên 112 tới 4 trên 17. Nó thấp vì ở nhiều serovar ngoài gần như không bộ gen nào trống họ gene (Heidelberg 1,45 phần trăm, do `fosA` gần như cố định), còn nội bộ 78,5 phần trăm. Tính trên mỗi bộ gen trống họ gene thì ngoài 9 trên 400 = 2,25 phần trăm, đồng nhất giữa serovar (p = 0,11), và nội bộ 16 trên 916 = 1,75 phần trăm, **không thừa** (p = 0,52). "Mười sáu lần" là tỉ số giữa **hai thời kỳ nội bộ** (15 trên 120 so với 1 trên 128), không phải so với mức nền; so với mức nền là 11,2 lần, và chính con số ấy cũng không đứng. Cái còn đứng sau mọi mẫu số: hai thời kỳ nội bộ khác nhau 16 lần (p = 0,00012) hoặc 25 lần tính trên bộ gen trống họ gene (p = 3,6 nhân 10 mũ trừ 6). Cohort ngoài không nói được thời kỳ nào là thời kỳ lệch | em tự tính lại |
| 3 | Dòng thứ năm nên giao: bỏ `qnr` khỏi CIP, đổi 33 báo nhầm lấy 2 bỏ sót; và luật không nên dùng cho CIP và NAL vì danh mục gene thu nhận ở đó chỉ sinh báo nhầm | Nhãn CIP của **cả hai** cohort gộp trung gian vào nhạy: nội bộ, chữ `Cip` chỉ xuất hiện khi kết luận là R (ở bảy thuốc có MIC, 921 trên 921 ô R có chữ, 0 trên 91 ô I có); ngoài, 694 nhãn CIP đều là chữ lab ghi, 0 nhãn từ MIC, và 86 trên 87 bộ gen kháng CIP **rơi mất** khi nối vào ma trận họ (Kentucky 78, Infantis 8). MIC CIP đo thật: mang riêng `gyrA` thì 15 I, 1 R, 1 S; mang riêng `qnr` thì 7 I, 1 R, 0 S; không mang họ nào thì 1.650 S, 2 I. Các "báo nhầm" là bộ gen trung gian. **Rút dòng thứ năm.** Dòng `gyrA` khỏi CIP chỉ đúng nếu mục tiêu là R so với phần còn lại, và chỉ đỡ bởi 93 chữ lab ghi, không có MIC. Khuyến nghị về CIP và NAL sai lý do, và sai hẳn cho NAL (ngoài cohort F1 0,90) | em tự tính lại |
| 4 | Cohort ngoài là 2.518 bộ gen độc lập | 2.518 khóa nhưng **2.387 chủng**: 131 BioSample xuất hiện hai lần, cùng bản lắp ráp, cùng hàng họ gene. Mỗi cặp là một bản mang nhãn MIC và một bản mang nhãn lab. Không kết luận bỏ từng serovar nào đổi (130 trên 131 cặp cùng serovar), nhưng mọi con số đếm ngoài cohort lệch chút ít, và mọi phép chia ngẫu nhiên trong cohort ngoài có thể rò | em tự tính lại |
| 5 | Mức phạt thời kỳ ngoài cohort 0,2109, gần gấp đôi nội bộ; cohort của ta là ca nhẹ | 0,2109 là **đổi nguồn nộp**: nửa muộn của Anatum (và phần lớn nửa muộn của Enteritidis, Infantis) là một lô Oceania đo bằng agar dilution (đợt AQ). Bỏ 265 bộ gen Oceania rồi chia lại đúng như cũ: **0,0850** gộp hai chiều, 0,1222 ở chiều khó, ngang 0,116 của nội bộ. Ngưỡng thần vẫn xóa gần hết (còn 0,0037) | em tự chạy lại |
| 6 | Toàn bộ chỗ tụt AP của đợt AI nằm ở recall từ 0,9, nơi không ai vận hành; ở recall 0,5 tới 0,8 độ chính xác bằng nhau | Bảng của chính em ghi khoảng cách 0,0262 ở recall 0,70 và 0,0417 ở 0,80. Kiểm toán viên tách AP theo dải recall: chừng 37 phần trăm nằm trên 0,9, một phần ba ở 0,8 tới 0,9, phần còn lại ở 0,5 tới 0,8. Luật đứng ở recall 0,93, mô hình khớp ngân sách ở 0,84 tới 0,90, tức đúng vùng vận hành. Khuyến nghị L1 vẫn đứng (với L1 khoảng cách AP chỉ 0,0026) | em đọc lại console, kiểm toán viên tách dải |
| 7 | Vài chục nhãn của nơi triển khai là đủ để chọn ngưỡng, rẻ hơn đường giám sát dịch tễ | Chưa từng được thử: đợt AC chọn ngưỡng trên **nửa** tập kiểm (`g.random(len(y)) < 0.5`), tức 207 tới 227 bộ gen mỗi thuốc. Với 20 tới 50 bộ gen, cách chọn của đợt AC cho L2 tệ hơn ngưỡng 0,5 ở phần lớn lần rút, và L1 tệ hơn ở mọi cỡ. Với L1, giữ 0,5 | em đọc lại mã, kiểm toán viên thử cỡ nhỏ |
| 8 | G3 mất AP ít hơn hồi quy logistic (0,0278 so với 0,042), nên nhiều tham số không có nghĩa là phạt nặng hơn | Hai con số từ hai thiết kế khác nhau: G3 so tập kiểm ngẫu nhiên đã công bố (234 bộ gen, hai thời kỳ trộn) với một thời kỳ, còn 0,042 so cùng một tập bộ gen. Đặt hồi quy logistic vào thiết kế của G3 thì nó mất 0,0233 và 0,0176; trên cùng bộ gen G3 mất ít nhất bằng | em đọc lại mã, kiểm toán viên tính so cùng điều kiện |
| 9 | Một phần tư cuối của mức phạt thời kỳ không phải thời kỳ: hai phần ba là cỡ tập huấn luyện | Chỉ đứng trên 10 hạt đã chốt. Trên 100 hạt, cỡ dữ liệu đáng 0,0138 và phần còn lại 0,0151, tức chừng một nửa mỗi bên, và cả hai dự đoán AC1, AC2 nằm sát ngưỡng. Với L1 thì kết luận vẫn đứng | chỉ kiểm toán viên (chạy lại 100 hạt) |
| 10 | Đặt 34 ô sang một bên thì luật bỏ sót 4 trên 870, mô hình 61 | Mã đặt sang một bên **mọi ô kháng** của 20 bộ gen, tức 51 ô (34 ô bỏ sót cộng 17 ô luật bắt đúng ở bốn bộ gen có mang gene). Bỏ đúng 34 ô thì luật 4 trên 887, mô hình 65. Và mô hình vẫn được huấn luyện trên chính các nhãn bị coi là sai: làm sạch tập huấn luyện thì 47 hoặc 48 (đợt AP). Tỉ lệ bỏ sót của luật nằm giữa 0,0045 và 0,0056, thấp hơn 0,0413 chừng 7 tới 9 lần, không phải mười | em đọc lại mã, đợt AP tính lại |

## Các chỗ nhỏ, không đổi kết luận

| đợt | điều em đã viết | điều đúng |
|---|---|---|
| AH | Fisher p = 8 nhân 10 mũ trừ 22 cho "16 trên 20 so với 0 trên 228" | p ấy là cấu trúc: hai nhóm được chọn bằng chính cột determinant, nên 0 trên 228 là bắt buộc. Con số hợp lệ: 16 trên 17 bộ gen có cột NARMS trống cũng trống họ gene trong ma trận NCBI (hai đường chú giải đồng ý), và 16 trên 248 bộ gen kháng trống họ gene. Hai agent phân xử xác nhận |
| AH | 33 trên 34 ô "kháng hết mức" | Ở năm thuốc bị chặn trên, mọi ô kháng (655 trên 655) đều ở chặn trên, và chặn trên cũng là mức kháng thấp nhất. Chỉ 10 ô (TET 9, AXO 1) phân biệt được "sát ngưỡng" với "xa ngưỡng". Hai agent phân xử xác nhận |
| AH | Mann Whitney p = 8 nhân 10 mũ trừ 16 cho dòng | Phép kiểm đếm 29 và 491 ô như độc lập, trong khi đó là 14 và 125 bộ gen trong 4 và 9 cụm. Theo bộ gen p = 5,5 nhân 10 mũ trừ 7; theo cụm p = 0,12. Dạng thật thà: 12 trên 17 bộ gen nằm trong hai cụm lớn gần như toàn nhạy (174 và 219) |
| AH | 18 trên 20 thuộc 2015 và 2016, p = 3 nhân 10 mũ trừ 6 | So với bộ gen kháng (vốn già hơn cohort) thì p = 6,6 nhân 10 mũ trừ 5; gộp các chuỗi liền số mẫu thì 2 nhân 10 mũ trừ 4 tới 2,6 nhân 10 mũ trừ 3. Hiện tượng vẫn còn |
| AH | Không cột accessory nào làm giàu (AH5) | Đúng, nhưng mã chạy Fisher một phía so với mọi năm, khác phép chốt trước (hai phía, cùng năm). Phép chốt trước cũng cho 0 cột, và trên cả 18.125 cột cũng 0 |
| AH | Không một read nào gióng vào họ gene kỳ vọng | Đúng hơn: không họ kỳ vọng nào phủ quá nửa chiều dài; 3 trên 15 bộ gen có vết một read, ngang mức của đối chứng âm |
| AH | 17 bộ gen mà năm đường đọc đều nói nhạy | 16 bộ gen. Bộ thứ 17 (2016AM-3908) mang `blaCMY-2`, `sul2`, `tet(A)`; ô CHL của nó là thiếu một gene bình thường. Và năm đường không độc lập: cùng một lần giải trình tự |
| AH | Danh sách gửi phòng giữ chủng ở `ah_per_genome.csv` | Tệp ấy có 16 dòng, chỉ thời kỳ cũ: thiếu 2019AM-3554 (7 ô bỏ sót, bộ duy nhất ngoài 2015 và 2016) và có 2016AM-3908. Danh sách đúng: `gr1_catalog_20261208/hoi_lab_bo_gen.csv` |
| AK | AK2 và AK3 đạt | Đạt nhờ một ô: bớt một ô trống họ gene là trượt cả hai. Khoảng bootstrap theo bộ gen cho tỉ phần 25 tới 73 phần trăm |
| AK | AK4 đạt, p = 0,00027 | 10 trên 17 ô là Enteritidis; bỏ Enteritidis thì p = 0,81; một giá trị mỗi bộ gen thì p = 0,023 |
| AK | Con số 0,0046 đã được lặp lại ngoài cohort | Ngoài cohort là 0,0107, gấp 2,3 lần; so cùng định nghĩa thì khác nhau có ý nghĩa. Lặp lại được **chiều**, không lặp lại được **giá trị**. Điều treo số 7 phải mở lại |
| AL | Báo nhầm 511 xuống 97, bỏ sót 87 xuống 67 (trong đoạn nói về bỏ từng serovar) | Đó là cột trong mẫu. Bỏ từng serovar: 95 và **89**, tức bỏ sót tăng 2. Toàn bộ phần lợi là báo nhầm |
| AL | `ant` vào GEN cùng hướng ở hai serovar (17 trên 19, 4 trên 5) | Heidelberg là 3 chủng (2 kháng) sau khi gộp bản trùng; 20 trên 21 ô kháng nằm đúng ở MIC 16, ngưỡng kháng; nội bộ 0 trên 3 bộ gen mang `ant(2'')-Ia` kháng (Fisher p = 0,0087 so với ngoài). Dòng này đứng trên một serovar và một ST (Saintpaul ST27, 2002 tới 2008) |
| AB | Luật bỏ sót 50, mô hình khớp ngân sách 60; "gấp hai lần rưỡi" thành "1,2 lần"; 87 phần trăm chỗ thua là ngưỡng | Danh mục của luật dò trên cả cohort trong khi mô hình bỏ từng serovar. Danh mục bỏ từng serovar: luật 72, mô hình 82 (khoảng cách vẫn 10 ô); 1,75 lần ở ngưỡng 0,5, 1,14 lần ở ngân sách khớp; 81,5 phần trăm là ngưỡng |
| V | Phần hơn +0,019 ở FIS, thang đếm đóng 51 phần trăm | 51,4 phần trăm của +0,0365 (còn +0,0177); +0,019 là đại lượng khác. Tùy quy ước phá hòa, 42 tới 64 phần trăm; Montevideo gánh 75 phần trăm |
| J | `gyrA` cao nhất MIC đúng 1, không vượt ngưỡng kháng; MIC tăng mười sáu lần | Ngưỡng của chính dự án là R từ 1. Mười sáu lần dùng trung vị nền đã chia đôi một giá trị bị chặn; dữ liệu đỡ được "ít nhất tám lần". "Ba cặp liệt sai" là cận dưới: chỉ 15 trên 51 cặp liệt kiểm được |
| AE | 62 phần trăm phần hơn ở FIS là thang đo | Mã chấm luật bằng phá hòa ngẫu nhiên, còn mô hình và thang bằng hòa gộp của sklearn. Một quy ước: 50 hoặc 72 phần trăm; theo quy ước phá hòa của chính dự án thì AE6 trượt. "Bốn bộ gen" là 2 chủng bị đếm đôi, một mang `sul2` cụt |
| AE | AUC 0,557 trong nhóm không mang `sul`, tức tung đồng xu | Gộp điểm của sáu mô hình khác nhau; trong từng ô là 0,83. Kết luận "không có cơ chế thứ hai" vẫn đứng, nhưng trên bằng chứng trực tiếp (7 trên 11 bộ gen kháng không mang họ nào) |
| AE | Thang đếm `sul` làm luật tệ đi | Cũng là lệch quy ước phá hòa; cùng quy ước thì thang ít nhất bằng luật |
| AF | Trên 30 cột họ gene, L1 tệ hơn L2 19 ô | Cả 19 ô là một ô (AMP Infantis, `blaCTX-M` chỉ một bộ gen huấn luyện mang). Ở ngưỡng 0,5 thì L1 **ít** bỏ sót hơn L2 31 ô |
| AF | Mô hình không vớt được cho luật một ô nào | k được chia theo thuốc tỉ lệ với báo nhầm của luật, nên các thuốc giữ 15 trên 29 ô bỏ sót nhận k bằng 0. Chia công bằng thì vớt được 0 tới 2 ô, vẫn vô dụng |
| AG | Lô Anatum 2016 kháng tetracycline 0,77 phần trăm; 143 trên 146 bộ gen kháng mang `tet`; nửa mới 6, 6 và 10 bộ gen | Lô 128 bộ gen năm 2016 là 0 trên 128 (bộ kháng duy nhất là năm 2017); 142 trên 146; các số 6, 6, 10 đếm cả bộ gen thiếu năm |
| AI | 55 phần trăm chỗ tụt AP là xếp hạng | Ba nhánh chấm trên cùng một tập ô kiểm, nên **toàn bộ** chỗ tụt AP là xếp hạng; tỉ số AUC trên AP không phải một tỉ phần, và dao động 0,22 tới 1,74 khi lấy mẫu lại bộ gen kiểm |
| AJ | Số ca kháng huấn luyện là dấu hiệu mạnh nhất, Spearman âm 0,7645 | Chỉ đúng với L2 ở C bằng 1; L1 trên cùng ô cho âm 0,14. Số ca và tỉ lệ kháng huấn luyện tương quan 0,97, không tách được |
| AJ | Luật canh báo nổ đúng 2 trên 24 ô, cả hai Anatum | Con số 24 dùng một bộ lọc đọc nhãn tập kiểm. Bỏ bộ lọc ấy thì nó nổ ở 16 trên 45 ô; luật tra gene vẫn hơn chừng 4 lần (33 so với 137) |
| AJ | Hệ số của phần năm lớn nhất khác 0 (AJ4 trượt) | Dựa trọn vào hai ô Anatum; bỏ chúng thì khoảng chứa 0 |
| AC | Với L1, ngưỡng thật thà cho khoảng cách âm | Âm chỉ theo nghĩa tương đối: ngưỡng thật thà tệ hơn 0,5 ở cả ba nhánh. Với L2, phần lợi về bỏ sót trả bằng 2,4 lần báo nhầm |
| AD | Luật bỏ sót ít hơn G3 ở cả hai chiều (60 so với 66) | 60 so với 66 không phân biệt được (McNemar p = 0,57); trên nhãn chỉ R thì luật hơn rõ (15 so với 53, 7 so với 60). 96,4 phần trăm rất mong manh (86 tới 107 phần trăm khi lệch một ô) |

## Đếm lại dự đoán: mười hai cái không phải phép thử mới

Kiểm toán viên tìm ra mười hai dự đoán mà kết quả **đã nằm trên đĩa** trước khi em viết chúng. Không
có dấu hiệu em đã nhìn (một số trong đó em đoán sai cùng loại), nhưng chúng không phải phép thử trên
dữ liệu mới, và cả mười hai đều đạt:

- **AH3, AH7, AH8, AH9.** AH3 em đã tự khai. AH7: 17 trên 20 đã ghi ở bản tóm tắt 06/12. AH8, AH9:
  phần phụ lục chốt lúc 15:43:51, sau khi `part_ah2` in ra kết quả lúc 15:42:52.
- **AL1, AL2, AL4, AL5.** `part_k_console.txt` và `k2_flags_per_fold.csv` (01:43) đã có 8, 8, 8, 7
  trên 8 lần và dòng "không cặp nào chỉ xuất hiện ở một số lần". Bản chốt AL viết lúc 16:06.
- **AJ1, AJ2, AJ3, AJ6.** Suy được bằng số học từ `ag_external_era.csv` (09:54); bản chốt AJ lúc 15:40.

Bốn đêm có sáu mươi dự đoán và mười tám cái trượt. Bỏ mười hai cái kia đi thì còn **bốn mươi tám
phép thử thật, mười tám trượt**, tức 37,5 phần trăm chứ không phải 30.

## Khuyến nghị nào đổi

- **Bàn giao `canon.py`: ba dòng có MIC đo đỡ, một dòng có điều kiện, không phải năm.** Bỏ `blaHERA`
  khỏi AXO và bỏ `aph` khỏi GEN là chắc. Thêm `ant` vào GEN thì đúng ở Saintpaul nhưng mỏng, và nội
  bộ 0 trên 3. Bỏ `gyrA` khỏi CIP chỉ đúng nếu mục tiêu là R so với phần còn lại. **Rút** bỏ `qnr`
  khỏi CIP.
- **CIP không đánh giá được ở cả hai cohort như nhãn đang có.** NAL thì luật chạy được (ngoài F1 0,90,
  nội bộ 0,61).
- **Ngưỡng:** đường "vài chục nhãn" rút lại. Đợt AC dùng chừng 220 bộ gen mỗi thuốc; với L1 giữ 0,5.
- **L2 sang L1 cho ma trận accessory:** vẫn đứng.
- **Hỏi phòng giữ chủng:** vẫn là việc rẻ nhất, nhưng danh sách phải lấy từ tệp mới, và cái lý do "gấp
  mười sáu lần mức nền ngoài cohort" không được dùng nữa.

## Chưa kiểm toán

Các đợt P, R, S, T, U (chia theo thời kỳ, L2 sang L1), các đợt W, Y, Z, AA (ngưỡng), và hai phép
soát tài liệu: từng con số trên deck 57, 58, 60, 61, 62, 63 và trong chỉ mục. Những con số ấy chưa
có ai ngoài em kiểm.

## Tệp

| nội dung | tệp |
|---|---|
| Mã kiểm toán, mỗi nhóm một tiền tố | `code/gr1_audit/audit_<nhóm>_*.py` |
| Console và bảng của kiểm toán viên | `results/gr1_audit_20261208/<nhóm>_*` |
| Em tự xác minh các chỗ lớn | `code/gr1_audit/xac_minh_dem5.py`, `xac_minh_ag_oceania.py` và hai console cùng tên |
| Bản kiểm lại độc lập của năm đợt mới | `code/gr1_audit/recheck_am.py` tới `recheck_aq.py` |

---

## Bổ sung đêm thứ sáu: soát bằng máy từng con số trên deck 57 tới 64

Một trong bốn nhóm kiểm toán chưa chạy được là phép soát tài liệu. Em tự làm bằng máy
(`code/gr1_audit/soat_so_deck.py`). Đây là **tự soát**, cùng một tác giả, không thay được kiểm toán
độc lập.

- Trích mọi con số trong chữ của các slide (cả hai thứ tiếng), rồi tìm nó trong console và CSV nhỏ của
  **chính các đợt mà deck ấy trình bày**, chấp nhận làm tròn theo số chữ số của slide. Không dùng
  `SUMMARY_VI.md` hay chỉ mục làm nguồn, vì một số sai chép sang cả hai sẽ tự khớp với chính nó.
- Lần chạy đầu dùng một nguồn chung 267 nghìn giá trị và báo 0 số không tìm thấy; em đo lại thì thấy
  phép soát ấy gần như không bắt được lỗi nào (một số bị làm lệch vẫn "tìm thấy" ở 85 tới 100 phần trăm
  trường hợp), nên bỏ. Bản dùng được: mỗi deck chỉ so với nguồn của mình, và chỉ đổi dạng phần trăm khi
  chữ "percent" hay "phần trăm" đứng ngay sau số.
- **Độ nhạy của bản dùng được:** làm lệch mỗi số như một lỗi đánh máy thì phép soát bắt được chừng
  **54 phần trăm** (83 phần trăm ở số bốn chữ số thập phân, 41 phần trăm ở số nguyên). Tức nó bắt được
  quá nửa lỗi đánh máy, không phải mọi lỗi.
- **Kết quả:** 1.454 con số; 132 không tìm thấy trong nguồn của chính đợt (66 ở mỗi thứ tiếng, trùng
  nhau từng số). Em truy tay cả 66: phần lớn là số deck, ngưỡng chốt trước, phép cộng hay chia ngay
  trong câu (ví dụ 274 = 229 + 34 + 11; 109 = 0,2639 nhân 413), hoặc số dẫn từ đợt khác (diện tích ROC
  của GCN đã công bố em tính lại từ tệp lưu: 0,669, 0,649, 0,848, 0,789, 0,835, đúng cả năm).
- **Hai chỗ lệch nhỏ:** deck 58, slide "Không phải hai mươi bộ gen", ghi "dưới 0,0870", đúng là 0,0866
  (một nửa của 0,1732); deck 61, slide "Một trong hai khuyến nghị quá rộng", ghi "trên 4.073 cột L1 giữ
  60 và bỏ 4.006", trong khi 4.006 là tính trên 4.066 cột mà L2 dùng. Không kết luận nào đổi.

Sau khi dựng deck 65, em thêm nó vào cùng phép soát: tổng 1.612 con số, 170 không tìm thấy trong nguồn
của chính đợt. 38 số của deck 65 (19 ở mỗi thứ tiếng) đều truy được: bốn số của ba bài báo (đã đọc lại
nguồn, `Y_VAN_VI.md`), ngưỡng chốt trước 0,90, các số trích từ deck khác và từ chính phép soát ở slide soát
số (phép soát nay tính cả deck 65 nên tổng của nó khác 1.454 và 132 ghi trên slide, vốn chỉ nói về deck
57 tới 64), và hai tổng đếm dự đoán. Độ nhạy của phép soát trên tập mới: 57 phần trăm.

## Bổ sung đêm thứ sáu: một bẫy dữ liệu nữa

Ba bảng QRDR của cohort ngoài (`results/seqgraph_data/external_qrdr_residues.csv`, `external_qrdr.csv`,
`results/external_qrdr_extended.csv`) được ghi ra sau khi khóa bộ gen bị đọc thành số thực. Hệ quả: 263
khóa mất số 0 ở cuối (ví dụ `108619.140` thành `108619.14`) nên không ghép được với bảng nhãn theo khóa
chuỗi, và 13 cặp khóa của bảng nhãn đụng nhau (bảng mở rộng có 13 dòng trùng khóa). Đợt AS chạy lần đầu
với phép ghép lỗi; phép ghép đúng (theo giá trị số thực, bỏ mọi cặp đụng nhau) ở `part_as2.py`. Kết quả
chấm không đổi, số đổi chút ít. Mọi phân tích cũ dùng ba bảng ấy cần soát lại phép ghép.
