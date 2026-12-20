# Sổ cái kết luận sau bốn mươi đêm (28/12/2026)

> **Hiệu chỉnh ngày 21/12/2026, sau khi kiểm tính mới** (`results/tinh_moi_20261221/DANH_GIA_TINH_MOI_VI.md`). Phép hậu kiểm sinh đôi mà các mục từ đêm
> 24 trở đi gọi là "bản giao" **không mới về mục đích và bị thực hành chuẩn áp đảo**: bài NARMS gốc (McDermott 2016) đã đo lại cả giải trình tự lẫn kháng
> sinh đồ ở **mọi** ô kiểu gen gọi khác kiểu hình. Theo đúng chỉ số của dự án, cách ấy bắt trọn ô sai với giá 1,0, còn phép hậu kiểm bắt 6 trên 15 (giá 3,8)
> ở nội bộ và 21 trên 100 (giá 12,6) ở ngoài. Mọi câu bên dưới khuyến nghị phép hậu kiểm như một sản phẩm phải đọc kèm hiệu chỉnh này. Phần giải phẫu chỗ
> lệch (đêm 26, 28, 29, 31, 33) không bị ảnh hưởng và nay là lõi có thể mới của dự án.

Tệp này gom lại, trong một trang, kết luận nào **đang đứng**, kết luận nào **đã nói hẹp lại**, kết luận nào **đã rút**, kèm đợt làm
chứng. Số liệu đầy đủ ở `DEM_20261208_VI.md` và `SUMMARY_VI.md` của từng thư mục; mọi con số đầu đề có một đường tính lại trong
`code/gr1_catalog/verify.py`.

## Ba điều phải đọc trước mọi con số

1. **Định nghĩa nhãn.** "Nhãn dự án" là kháng so với phần còn lại, bỏ mức trung gian. "Nhãn bài báo" gộp trung gian vào kháng (AUG,
   CHL, FOX). Kết luận trung tâm đổi theo cách chọn này ở một thuốc (mục A1).
2. **Dải đo bị chặn.** MIC công khai của NARMS bị chặn ở đỉnh dải với năm trong bảy thuốc nội bộ, nên mọi phép đo "cách ngưỡng bao xa"
   ở cohort nội bộ đều thiếu (đợt BH).
3. **Nguồn nhãn.** Ở cohort ngoài, nhãn chữ phòng thí nghiệm ghi mang chừng gấp đôi sai số của luật so với nhãn từ MIC (đợt CE, CG).

## A. Đang đứng

**A1. Bảng tra gene hơn mô hình học, với nhãn dự án, và nó là TRẦN của cách tiếp cận này.**
Đêm thứ hai mươi ba thêm hai chân cho câu ấy. **Đợt DJ:** rút lại cohort ngoài một nghìn lần và dựng lại danh mục mỗi lần thì luật trên cohort nội
bộ bỏ sót 38 và báo nhầm 11 ở **mọi** lần rút, biên độ bằng không ở bảy thuốc chính (chỗ không vững nằm trọn ở CIP, NAL, GEN). **Đợt DM:** ở nhóm
luật gọi âm, một mô hình huấn luyện trên cohort này và kiểm trên cohort kia cho diện tích ROC 0,481 và bắt được **0 trên 41** ca kháng, nên không có
gì để một mô hình nhặt thêm từ 30 họ gene.
**Đêm thứ bốn mươi.** Bản ghi có bộ gen trái serovar của chính nó dồn vào chỗ luật gọi sai: 5 trên 83 bộ gen có ô sai so với 21 trên
2.435 (tỉ số chênh 7,4), phép mù vẫn đạt; theo quy tắc đa số hậu nghiệm, một phần năm số ô sai ngoài, phần lớn là báo nhầm, nằm ở bản ghi như vậy, và một
cặp bản ghi đứng cạnh nhau có vẻ đã bị tráo bộ gen (suy luận hậu nghiệm), nằm trong một khối bản ghi năm 2012 có vẻ trượt nhau một vị trí. **Đêm thứ bốn mươi mốt** xác định khối ấy: 13 lượt giải trình tự liền nhau của một lô FDA CVM năm 2012 bị xoay một vị trí (bộ gen khớp bản ghi kế tiếp 13 trên 13, vòng về lượt đầu), và mô hình ấy đã đoán đúng trước bộ gen của hai bản ghi chưa mở; MLST đồng ý với phép gọi k-mer; bộ gen dưới 100.000 k-mer là Salmonella phân loài IIIa, không phải loài khác. **Đêm thứ bốn mươi hai** xác nhận phép xoay bằng đọc thô và kháng sinh đồ (bản ghi kế tiếp kháng đúng sáu thuốc mà bộ gen ở lượt trước giải thích), nhưng 22 bản ghi lệch khác không khớp lượt liền kề hơn cơ hội: phép xoay là một sự cố riêng, không phải cơ chế chung. **Đêm 43 và 44**: quét cả dự án FDA (1.730 lượt định được MLST) tìm lại phép xoay và thấy sáu cặp gần nhau đổi serovar cho nhau, nhưng gene của chúng khớp kháng sinh đồ của chính bản ghi: chỉ nhãn serovar bị tráo. Có ít nhất hai kiểu lỗi bản ghi; chỉ kiểu bộ gen lệch khỏi chủng sinh ô sai. **Đêm 46 và 47**: quét cả BV-BRC thấy lệch bộ gen lặp lại; một cặp đổi bộ gen giải thích ô bỏ sót trống allele của 590.12643, một chuỗi giải thích ca báo nhầm 590.12691, và PRJNA817369 là một lô xáo bộ gen. Một phần báo nhầm vì thế có thể cũng là nhầm mẫu (sửa chữ sau phép soát lần ba: tiền đăng ký FU không cho đồng nhất lệch serovar với nhầm mẫu). Bộ gen nhóm A nội bộ đều là Typhimurium.

**Đêm thứ ba mươi tám và ba mươi chín.** Bộ gen gọi đúng của lô hồi cứu **không** mang plasmid dưới mức một bản sao (0 trên 59, so với 8 trên
61 ở bộ gen giải trình tự ngay), nên không có dấu mất plasmid khi lưu trữ; nhầm chủng là cách đọc đứng đầu cho lô 2015 tới 2016. Ở cohort ngoài, đo
trên 200.000 k-mer nhiễm sắc thể, 8 trên 11 bộ gen kháng trống allele nằm giữa chủng nhạy, thay cho kết quả MLST mỏng của đêm 35; một bản ghi
Saintpaul kháng có bộ gen là một Enteritidis nhạy.

**Đêm thứ ba mươi bảy.** Gene ở **mức vết** là dấu riêng của báo nhầm: 190 ô gọi kháng đúng bốc ngẫu nhiên không ô nào ở mức vết (10 ô ở
mức một phần), trong khi báo nhầm nội bộ có 4 ô ở mức vết và 7 trên 11 dưới mức một bản sao (p 6,0 × 10⁻⁶). Ba bộ gen ấy và bộ gen Kentucky blaVIM
không có đọc lạ quá mức đối chứng, nên chưa thấy dấu nhiễm loài khác, dù phép kiểm công cụ FR3 trượt nên chưa loại trừ được; chưa loại được chuyện lẫn một chủng Salmonella khác.

**Đêm thứ ba mươi sáu.** Mọi ô sai của luật ở hai cohort nay đã được soi đọc thô (trừ 11 ô không có lượt đọc). **74 trên 86** ô bỏ sót
không có gene đã biết nào của lớp thuốc; **66 trên 77** ô báo nhầm có gene của luật ở độ phủ một bản sao, nên chỗ sai ở phía kiểu hình hay danh mục
(cả 23 ô AXO của blaHERA). Ngoại lệ đáng ghi: **7 trong 11 ô báo nhầm nội bộ** mang gene ở 12 tới 44 phần trăm độ phủ một bản sao, tức một plasmid
chỉ có ở một phần canh cấy đem giải trình tự, và pipeline của NARMS bỏ qua phần lớn các gene ấy. Một bộ gen Kentucky có blaVIM trong đọc thô mà bản
lắp ráp không gọi, ca đánh rơi duy nhất. Bản thảo Q1 đã qua một phép soát độc lập và được sửa chừng hai mươi chỗ.

**Đêm thứ ba mươi lăm.** Bộ gen ngoài trống allele mà kháng cũng thuộc **dòng của chủng nhạy** ở chỗ MLST phân biệt được (π bằng 0,00,
đối chứng đạt; chủ yếu nhờ hai bộ gen Newport ST118), lặp lại A3 một cách mỏng. Chuyện **lô hồi cứu không lặp lại** được: ở cohort ngoài nhóm
bất thường là chủng cũ và báo nhầm cũng dồn vào chủng cũ, nên lô 2015 tới 2016 vẫn là phát hiện của riêng chương trình NARMS. Khung bản thảo Q1 nay
có đủ bằng chứng cơ chế cũ (C15 tới C20) và bản nháp Kết quả, Bàn luận, ba hình, Bảng 2.

**Đêm thứ ba mươi tư.** Khẳng định trung tâm nay đứng trên **bằng chứng đọc thô ở cả hai cohort**: ở 34 trên 38 ô bỏ sót nội bộ và
21 trên 21 ô bỏ sót ngoài (năm serovar, chốt trước khi thấy kết quả nội bộ), không có gene nào của lớp thuốc trong DNA đã giải trình tự, ở độ phủ bình
thường, không có vết; không ô nào là do lắp ráp đánh rơi, và bốn ô còn lại là lỗ hổng danh mục (blaCARB-2 với AUG). Nhiều bộ gen bị bỏ sót ở nhiều lớp
thuốc cùng lúc (tới bảy thuốc, bốn lớp). NARMS giải trình tự và đo kháng sinh đồ trên hai canh cấy ở hai nơi, và CDC ghi cột "mất kháng khi đo lại".
Dấu hiệu "ngắn hơn sinh đôi" thì **không** lặp lại khi gộp ở cohort ngoài, chỉ đứng ở nhóm không mang allele (khám phá).

**Đêm thứ ba mươi ba.** Câu "cần bao nhiêu bộ gen có nhãn của chính quần thể mình" **không có câu trả lời độc lập với quần thể**. Nó bằng độ
hiếm của họ gene cần bắt: phép soát đòi từ **10** bộ gen mang họ ấy một mình, mà toàn cohort ngoài chỉ có **23** trên 2.518, nên mẫu ngẫu nhiên
cần **1.200** bộ để ăn một nửa số lần và **1.500** để ăn chín phần mười, bám đúng đường siêu bội. Cách lấy mẫu đổi con số ấy gấp sáu: mẫu tích
từ cũ tới mới cỡ **800** ăn **mọi lần** (vì 23 bộ gen ấy nằm ở 2006 tới 2012 và ở Saintpaul với Heidelberg), còn mẫu 200 bộ của đúng serovar
thỉnh thoảng ăn trong khi 200 bộ ngẫu nhiên không bao giờ. Và **9 trên 20** cặp của danh mục **không soát được ở bất kỳ cỡ mẫu nào** trong
cohort này, nên với chúng thì từ đúng là **không biết**.

**Đêm thứ ba mươi hai.** Cần gạt cuối cùng, thu hẹp danh mục, **có lãi nhưng không chuyển được**. Trên cohort ngoài, bỏ đúng một cặp
**(AXO, blaHERA)** xóa **23** trên 71 ô báo nhầm mà **không thêm một ô bỏ sót nào**, và tham lam dừng ngay sau bước ấy (100 ô sai xuống 77).
Nhưng cohort nội bộ lại muốn bỏ **(AMP, blaHERA)**, hai tập **không giao nhau**, và đem tập nội bộ ra ngoài thì ô sai lên **117**. Chạy cả quy
trình: bản chuyển sang kết thúc ở 96 ô sai còn lại, bản soát ngay tại chỗ ở **56** (so với 79 của nền, tốt hơn 29 phần trăm). Câu cho bản giao:
soát danh mục trên chính quần thể sẽ áp dụng nếu có nhãn của nó; nếu không thì dùng danh mục nền và chấp nhận ô báo nhầm.

**Đêm thứ ba mươi mốt.** Không có thứ gì trong dự án bắt được **ô báo nhầm**, và nay đã biết vì sao: **84,5** phần trăm ô báo nhầm nằm trên bộ gen
mà serovar và tập allele của nó **chưa từng xuất hiện** trong kho (ô bỏ sót chỉ 41,4 phần trăm). Mọi công cụ của dự án đều cần kho có bằng chứng,
nên tất cả đều mù ở đúng chỗ ấy: danh mục riêng theo serovar đưa 100 ô sai xuống 98, và một cờ dựng riêng cho loại lỗi này nổ đúng hai lần trên
7.742 ô. Ô báo nhầm tập trung: ba cặp (thuốc, họ gene) chiếm 63,4 phần trăm, đứng đầu là (AXO, blaHERA) với 23 ô. Cần gạt duy nhất còn lại là thu
hẹp danh mục, tức đổi báo nhầm lấy bỏ sót.

**Đêm thứ ba mươi.** Quy trình giao đã chạy trên **tám serovar**, 7.742 ô, 2002 tới 2024, theo đúng thứ tự thời gian và với danh mục soát ở cohort
kia nên không rò rỉ. Nó **chạy được** nhưng cắt **21** phần trăm số ô sai chứ không phải 40, và tốn **12,6** lần đo lại mỗi ô sai chứ không phải
3,8. Nguyên nhân: nó là phép kiểm cho **ô bỏ sót** (bắt 0,586) chứ gần như không bắt **ô báo nhầm** (0,056), mà ở cohort ngoài báo nhầm chiếm 71
trên 100 ô sai so với 11 trên 49 ở nội bộ. Điều kiện serovar đáng giữ: bỏ nó tốn thêm 83 lần đo lại và lấy lại được đúng không ô nào. Ở kho ngoài,
soát lại danh mục hằng năm **có** giúp (94 so với 100 ô sai), và toàn bộ phần hơn đến từ đúng một họ gene, (AXO, blaHERA).

**Đêm thứ hai mươi chín.** Dải trung gian, 91 ô mà dự án vứt đi, là **dải nhạy về kiểu gen** (luật gọi kháng 5 trên 91, và 0 trên 68 ô AUG), là
nơi phép đo thật sự không lặp lại (0,78 phần trăm số cặp nhưng **50,9** phần trăm số cặp lệch ba lớp, và **61,5** phần trăm trong số đó kề nhau
đúng một bậc so với 0,14 phần trăm của cặp đã có nhãn), và là chỗ hai cohort vênh nhau. Vứt như nội bộ thì luật sai **0,61** phần trăm; gộp vào
kháng như cohort ngoài và bài báo thì **1,65** phần trăm, vì **86 trên 91** ô bị gọi nhầm. Quy trình giao sống qua cả hai chính sách, ở chính sách
gộp còn rẻ hơn tính trên mỗi ô sai lấy lại được (1,8 so với 3,8) nhưng tốn gấp đôi tổng số lần đo lại.

**Đêm thứ hai mươi tám.** Nhãn dự án hóa ra đúng bằng một ngưỡng cố định đặt trên MIC, lệch đúng **hai ô** trong 8.078 ô (hai bộ gen FIS ở 256
được gọi không kháng trong khi 207 bộ gen cùng giá trị được gọi kháng). Và sinh đôi lệch nhãn cách nhau **ba bậc lưới MIC**, không phải một, ở cả
cohort nội bộ (29.906 cặp) lẫn cohort ngoài tám serovar (2.970 cặp); chỉ 3,62 và 0,40 phần trăm số cặp kề nhau. Nên lệch nhãn **không** phải nhiễu
đọc ở sát vạch mà là hai phép đo khác nhau nhiều lần nhân đôi. Ở hai thuốc mà thang MIC còn phân giải, **chín trên mười** ô luật bỏ sót nằm ở đỉnh
thang chứ không ở vạch, tức chúng là chủng kháng mạnh. Một cờ "MIC sát vạch" rẻ hơn về dữ liệu nhưng đắt gấp **mười chín** lần về số lần đo lại.

**Đêm thứ hai mươi sáu và hai mươi bảy.** Phần sai còn lại của luật nay có một lời giải thích vật chất: ca luật bỏ sót ngắn hơn **chính sinh đôi
cùng kiểu gen của nó** 10.230 bp và ít hơn 12 contig (Wilcoxon p 0,0148, đợt EA), tức bản lắp ráp sạch của một chủng thiếu đoạn DNA. Và quy trình
giao được đã chạy thử theo đúng thứ tự thời gian: cờ chuyển tiếp bắt 14 trên 16 ca bỏ sót, bằng đúng bản hồi cứu mà rẻ hơn (đợt EE, EF); bảy năm
từ đầu tới cuối cắt ô sai từ 15 xuống 9 với 23 lần đo lại trên 1.379 ô (đợt EG); và soát lại danh mục hằng năm **không** giúp gì (đợt EH).

**Đêm thứ hai mươi lăm (đợt DU):** đổi cả bốn ngưỡng của phép soát danh mục qua 81 tổ hợp vẫn cho luật đúng 38 ô bỏ sót và 11 ô báo nhầm ở mọi tổ
hợp, và chỉ hai danh mục khác nhau; cùng đợt DJ, danh mục bền với cả phép lấy mẫu lẫn ngưỡng.

**Đêm thứ hai mươi tư thêm hai chân nữa. Đợt DQ và DR:** đẩy lên 42 cột allele thì diện tích ROC ấy còn **giảm** xuống 0,455 và vẫn bắt được 0, và
GCN nút allele không hơn mà kém vững hơn năm mươi lần qua hạt. **Đợt DO, DP, DT:** phần sai còn lại của chính luật phần lớn là **nhãn không lặp lại
được** — hai bộ gen cùng serovar và cùng đúng tập allele lệch nhãn 0,0099 số cặp, 81,5 phần trăm ca luật bỏ sót có một sinh đôi lệch nhãn, và bỏ
những ô ấy ra thì luật đi từ 38 ca bỏ sót nội bộ xuống **2** trên 859 ca kháng còn lại.

**A1. Bảng tra gene hơn mô hình học, với nhãn dự án.** Ở cả hai cohort, cả hai thời kỳ, khi bỏ từng serovar và khi so ở cùng ngân sách
gọi kháng (đợt AB, BL, BO, BU, CA). Triển khai từng năm, sáu năm 2017 tới 2022: luật bỏ sót 9 ô, mô hình tốt nhất (L1 trên 30 họ gene)
16, L1 trên accessory 64, L2 84 (đợt BU, CA). **Nhưng** bootstrap theo bộ gen cho hiệu tổng lỗi giữa mô hình họ gene và luật
là +6, khoảng 95 phần trăm từ −1 tới +15: hai bên **ngang nhau trong dao động**; chỉ mô hình accessory thua rõ (+78, từ +52 tới +107) (đợt CU). **Với nhãn bài báo**, luật thua ở amoxicillin clavulanate ở cả hai cohort: nội bộ vì
`blaCARB` (64 trên 68 ca trung gian), ngoài cohort vì `blaTEM` ở Saintpaul; ở bốn thuốc còn lại vẫn thắng (đợt CC, CI). Thêm `blaCARB`
vào dòng AUG thì nội bộ luật lại đứng đầu (43 ô sai so với 49 và 94), nhưng đó là phần làm sau, chưa kiểm ngoài mẫu được, và là **tái phát hiện**: luật AUG
ba mức với `blaCARB` đã có ngày 06/12 (`gr1_newgap_20261206`, 64 trên 68 ca trung gian; `gr1_residual_20261206` mục A8, 44 ô sai so với 87 của panel học). **Đêm thứ hai mươi hai siết thêm:** ở ngân sách gọi kháng, mô hình họ gene và bảng tra gọi
đúng cùng những bộ gen, nên "ngang nhau" ở đây nghĩa là **cùng một phép gọi**, không phải hai đường gặp nhau (đợt CY). Với MIC, bảng tra cũng hơn: hai con số (MIC của nhóm có gene và nhóm không) giải thích 75 tới 94 phần trăm phương sai MIC
tập kiểm, GCN hồi quy của GR1 23 tới 40 (đợt CR).

**A2. Danh mục.** Danh mục máy lấy từ cột `Subclass` của NCBI tái tạo đủ năm dòng sửa tay (đợt AV), chạy đúng trên bảy thuốc chưa dùng để
sửa nó (đợt AW); bản v2 thêm spectinomycin (0 bỏ sót, 0 báo nhầm) và siết macrolide (đợt BP). Dòng `aadA` vào streptomycin đứng; báo
nhầm streptomycin là chuyện ngưỡng của nhãn chữ (đợt CE; chuyện breakpoint đã có từ 29/11 trong `SUMMARY_20261129_VI.md`).

**A3. Mô hình học hỏng ra sao.**
- L2 trên accessory, chiều ngược thời gian: phần lớn là chỗ cắt (tỉ lệ kháng đổi giữa hai thời kỳ); ở chỗ cắt bằng nhau còn chừng
  0,03 và gần đối xứng (đợt Y, BQ).
- L1, mô hình từng được khuyến nghị: mất xếp hạng ở chiều xuôi thời gian (+0,0650 ở chỗ cắt bằng nhau) vì dựa vào cột đánh dấu plasmid;
  thêm 30 cột họ gene thì mất (đợt BR, BT).
- Cắt theo tỉ lệ kháng của nơi triển khai là một cuộc đổi, chừng hai tới ba báo nhầm cho mỗi ca bắt lại, không phải cách chữa (đợt BS).
- Một chuông báo không cần nhãn: tỉ lệ bất đồng giữa mô hình và luật tăng đúng ở chỗ mô hình mục (đợt BY); khi đổi serovar nó kêu đúng
  hai serovar mô hình hỏng nhưng phép thống kê đã chốt không qua (đợt CB). **Cần vài trăm tới hơn một nghìn bộ gen chưa nhãn** ở mức hỏng này: rút lô mới có hoàn lại, ngưỡng tỉ số 1,5 bắt mô hình hỏng 0,66 số lần ở
  400 bộ gen và 0,80 ở chừng 1.500, kêu nhầm 0,165 ở 400; một phép Fisher trên số đếm bắt 0,74 ở 400 và 0,90 ở 800, kêu nhầm dưới 0,07 (đợt CK; phần
  có hoàn lại và phần Fisher là làm sau, sửa trong đêm sau phản biện độc lập).

**A4. GCN của GR1 trên dữ liệu Salmonella.** Đây là kiến trúc GCN của đồ án GR1 chuyển sang dữ liệu của bài báo, không phải mô hình của bài
báo. Đồ thị không chứa gene kháng thu nhận nào (hệ quả của cách chuyển dữ liệu: bước lọc kháng thuốc và độc lực của GR1 không làm được ở
đây); nút không có định danh (thiết kế GR1). **Bản đã công bố có đầu ra sụp** (thí nghiệm `readout_20261114` của tháng 11: 36 tới 41 trên 64 đơn vị
ẩn chết, ba thuốc không gọi kháng được bộ gen nào), nên các con số của em về nó (0,758; ngang năm con số tóm tắt đồ thị 0,741; kém bảng tra dòng
0,872; xếp ngược trong dòng 0,397; ở ngân sách của luật bỏ sót 59 trên 103, luật 5) là về một mô hình hỏng (đợt BV, BW, BZ, CD). Chỉ thêm chuẩn hóa
readout thì diện tích ROC tập kiểm lên 0,8969 và xếp đúng trong dòng (0,661, đợt CN), vẫn kém L1 accessory (0,966). Ở đúng ngân sách gọi kháng của luật, bản chuẩn hóa vẫn bỏ sót 36
trên 103 ca kháng (luật 5), và các ca ấy nằm trong dòng gần như toàn nhạy (trung vị tỉ lệ kháng của dòng 0,040 so với 0,598): nó mù ở ca kháng lạc dòng
(đợt CQ, CS). Ở hai readout khác của tháng 11, bỏ toàn bộ cạnh gần như không đổi
gì, và trong 50 lần hoán vị cạnh bảo toàn bậc không lần nào tệ hơn đồ thị thật (`graphfilter_20261115`): có bằng chứng đồ thị
STRING không mang thêm thông tin đo được. Chỗ sụp đã được ghi từ 25/10 (`results/gr1_gcn/diagnostics/DIAGNOSIS_VI.md`). **Đêm thứ hai mươi:** thêm định danh nút (CF) cho 0,866, hơn bản đã công bố nhưng kém bản chuẩn hóa; thêm cả 30 họ gene kháng làm nút
(CL) cho **0,969**, trong dòng 0,918, và ở ngân sách của luật bỏ sót 5 trên 103, **đúng bằng bảng tra** (đợt CF, CL, CQ). Nhưng một hồi quy L1 trên chính 30 họ
gene ấy đạt 0,965 (đợt CO): phần thắng là thông tin gene kháng, không phải đồ thị. **Đêm thứ hai mươi mốt (đợt CM):** huấn luyện chính lần chạy đã công bố tới khi hội tụ chỉ đưa nó lên 0,799; đơn vị chết không sống lại, và nó vẫn xếp ngược
trong dòng (0,424). Sửa đúng là chuẩn hóa readout, không phải thêm epoch. Đổi hạt gần như không đổi gì (đợt CP: 0,007 ở mô hình họ gene, 0,022 ở mô hình định danh). Bỏ từng nút
họ gene cho thấy mô hình dựa vào đúng `blaCMY` ở bốn thuốc beta lactam và `blaCARB` ở mức trung gian AUG (đợt CV). Nhánh hồi quy cũng chưa hội tụ nhưng thêm
epoch chỉ cho +0,058 R bình phương, còn xa bảng tra (đợt CT). **Đêm thứ hai mươi hai:** mô hình có họ gene không phải một đường thứ hai: ở ngân sách của luật nó
gọi đúng cùng **98 trên 98** bộ gen mà luật gọi, ở cả năm thuốc, và bỏ sót đúng cùng 5 ca, không bộ gen nào chỉ một bên gọi (đợt CY). Con số 98 trên 98 là của hạt 42; qua tám tổ
hợp mô hình nhân hạt, chồng nằm trong khoảng 96 tới 98, nên câu đúng là **dựng lại trong phạm vi một hai bộ gen**. Bỏ hết 810 nút
protein và mọi cạnh STRING chỉ mất 0,008 (0,961; đợt CX), vì nút họ gene chỉ có tự vòng; mà biên độ của **phép chia** là 0,0486 so với 0,0005 của ba hạt
(đợt DC), nên chỗ 0,008 ấy không trích được một mình. **Đợt DF chạy lại bản đầy đủ trên hai phép chia khác và chỗ hơn ấy đổi dấu**
(cộng 0,0243 ở chia 2026093, âm 0,0066 ở chia 2026094), nên nó nằm trong dao động của phép chia. Ngoài cohort, mô hình hỏng ở **họ cơ chế hiếm** trong tập huấn luyện: `blaHERA` (1 bộ gen huấn
luyện) và `blaCTX M` (2) giải thích 43 trên 44 ca kháng AMP mang gene mà mô hình cho điểm dưới 0,5, trong khi `blaTEM` (33) và `blaCMY` (45) thì gọi đúng (đợt
DE, phần làm sau). Tương quan âm giữa số họ mang và điểm là thật (âm 0,595 tới âm 0,954, vững trong từng serovar) nhưng nằm trong vùng bão hòa và **không**
phải nguyên nhân; cách quy cho phép gộp trung bình đã bị chính phép đo bộ gen tổng hợp bác, và gộp tổng làm tệ hơn (đợt DG). Phép dò một họ chỉ ra đúng gene cơ chế ở cả năm thuốc (đợt DD).
**Đính chính đêm thứ hai mươi ba:** câu "mô hình học cả băng gene" ở cuối mục này sai; chỗ hỏng CHL là tương tác `tet` cộng `aac` triệt tiêu `floR`
(đợt DK), và bỏ ngẫu nhiên họ gene khi huấn luyện chữa được nó mà làm AMP tệ đi (đợt DL). Mô hình cần chừng bốn trăm bộ gen có nhãn để vào trong vòng 0,01 của bản đủ (đợt CZ); ngoài cohort nó giữ xếp hạng (0,983) mà mất chỗ cắt (bỏ sót 88 so
với 24 của luật, đợt DA, DA2). **Đợt DI** cho thấy lỗi nằm ở cohort huấn luyện chứ không ở kiến trúc: huấn luyện trên bảy serovar của
chính cohort ngoài, nơi có mang các họ hiếm, thì AMP về 12,0 ca bỏ sót so với 11 của luật và số ca mang họ hiếm điểm dưới 0,5 đi từ 43 xuống 14. CHL thì
ngược, 6 lên 26, vì mô hình học **cả băng gene**: `floR` đi cùng `blaCMY` ở bảy serovar huấn luyện (0,867) mà ở Infantis chỉ 0,378.

**A5. Sai số còn lại của luật** chừng 0,5 phần trăm nội bộ và 1 tới 2 phần trăm ngoài cohort; nhiễu nhãn có sàn 0,0033 (đợt AZ); ô sai dồn
theo bộ gen (đợt BC, tỉ số chênh 33); phần lớn ô bỏ sót nội bộ thuộc 20 bộ gen trống gene ở 2015 và 2016, nằm ở đỉnh dải đo chứ không sát
ngưỡng (đợt AH). `gr1_residual_20261206` (06/12) cho lời giải thích rõ nhất: chúng giống chủng nhạy bị gắn kết quả kháng sinh đồ không phải của mình, dồn ở lô
giải trình tự hồi cứu 2015 tới 2016 (18 trên 416 so với 2 trên 751, tỉ số chênh 16,9) và đi thành chuỗi số mẫu liền nhau. Lời gọi chỉ một phần gần như vô hại: 36 trên 3.446 lời gọi kháng, và gene vắt đầu contig xử sự như gene trọn; riêng gene cụt
giữa contig thì 3 trên 4 ô là báo nhầm, quá ít để kết luận (đợt CJ, phần tách là làm sau).

**A6. Dữ liệu.** Hai phiên bản chú giải trong một bảng: chỗ chênh ô sai là một lô có báo nhầm, không phải phần mềm gọi thêm gene (đợt BX).
Nhãn CIP gộp trung gian vào nhạy ở cả hai cohort, nên CIP không đánh giá được như nhãn đang có (đêm thứ năm).

## B. Đã nói hẹp lại

- "Luật hơn mọi mô hình": chỉ với nhãn dự án (A1).
- "Luật hơn mọi mô hình khi triển khai": ngang mô hình họ gene trong dao động, chỉ hơn rõ mô hình accessory (đợt CU).
- "75 phần trăm mức phạt là chỗ cắt": 40 tới 77 phần trăm tùy cách so (đợt BQ).
- "Mức phạt thời kỳ lớn chỉ ở một tổ hợp": chỉ ở chiều kiểm thời kỳ cũ; L1 có mức phạt ở chiều xuôi (đêm thứ mười bốn).
- "Cắt theo tỉ lệ nơi triển khai": thành một cuộc đổi có giá (đợt BS).
- "Dòng `ant` vào gentamicin": đúng ở Saintpaul nhưng mỏng (đêm thứ năm).
- "Mô hình họ gene ngang bảng tra": nó **là** bảng tra ở mức từng bộ gen, không phải một đường độc lập trùng ý (đợt CY).
- "Nút protein và đồ thị STRING góp một chút": chỗ hơn 0,008 đổi dấu khi đổi phép chia, nên nó nằm trong dao động (đợt CX, DC, DF).
- "Mô hình tổng quát hóa sang serovar khác": diện tích ROC thì có (0,983), chỗ cắt thì không (88 so với 24) (đợt DA).

## C. Đã rút

- X2: ca bỏ sót "không cô lập trong thời kỳ của nó" là lỗi mã (đợt BQ).
- "Biết tỉ lệ thật thì mức phạt biến mất": so hai chỗ cắt khác nhau (đợt BQ).
- "Đừng đoán tỉ lệ từ dữ liệu": EM sau hiệu chỉnh đọc được tỉ lệ (đợt BQ, BS).
- Giải thích bằng việc thiếu cột beta lactamase: thêm cột đổi mức phạt đúng 0 (đợt BN).
- "Phiên bản mới gọi thêm 0,892 allele mỗi bộ gen": trong cùng serovar chỉ 0,198 (đợt BX).
- "GCN của bài báo": là GCN của GR1 (đêm thứ mười bảy).
- "GCN của GR1 xếp ngược trong dòng, chỉ nhận ra dòng" như một câu về kiến trúc: đó là bản đã công bố, đầu ra đã sụp (đêm thứ hai mươi).
- Dòng bỏ `qnr` khỏi CIP; "vài chục nhãn là đủ để chọn ngưỡng" (đêm thứ năm; đã thử ngày 29/09 và 17/10, chỉ có ý nghĩa ở FIS, làm hại AXO).

## D. Việc chờ người khác

- Hỏi phòng giữ chủng về 16 bộ gen nội bộ, 21 bộ gen ngoài cohort và 24 bộ gen lô 4.2.7 có báo nhầm (các tệp `hoi_lab_*.csv`,
  `bx_bao_nham_4_2_7.csv`).
- Chú giải lại toàn bộ bằng một phiên bản AMRFinderPlus; dựng nhãn CIP từ MIC; áp danh mục v2 vào `canon.py`.
- Nhãn streptomycin: khi có cả chữ lẫn MIC thì ưu tiên MIC; nhãn chữ phải ghi chuẩn và năm.
- **Chạy phép hậu kiểm của đợt DS** trước khi công bố bất kỳ con số sai sót nào: đánh dấu ô mà bộ gen của nó có một bản giống hệt mang kết quả khác,
  rồi đo lại. Ngoài cohort nó bắt 81,5 phần trăm ca luật bỏ sót. **Giá (đợt DW):** chạy bản hạn chế, chừng 19 lần đo cho mỗi ô sai ở cohort ngoài và
  5 ở cohort nội bộ; đừng xếp hạng ô bị bật theo tỉ lệ nhãn thiểu số, cách ấy tệ hơn ngẫu nhiên.
- **Giá trị MIC của AUG trên 46 bộ gen `blaCARB` của cohort ngoài** (43 Newport): cách duy nhất kiểm được dòng `blaCARB` vào AUG, vì nhãn S/R của
  cohort ngoài bỏ mức trung gian, đúng cái ổ `blaCARB` nằm (đợt DB, và `part_db2_console.txt`).
- Báo cáo GR1: nói rõ hai phát hiện về GCN thuộc phần nào (chuyển dữ liệu so với thiết kế), nói rằng bản đã công bố có đầu ra sụp và bản chuẩn hóa
  readout chữa được, báo luật với mô hình theo cả hai cách gán nhãn, và so GCN hồi quy với bộ đoán MIC hai mức từ bảng tra (đợt CR).

## E. Độ tin của chính em

Đếm lại từ bảng `results/du_doan_tat_ca.csv` (lập ở đêm thứ hai mươi; em kiểm lại phép tính và một mẫu tám dòng ngẫu nhiên với tệp gốc); bảng chi tiết ở
`gr1_audit_20261208/hieu_chinh_console.txt`. Đêm thứ hai tới sáu mươi lăm: **749 dự đoán đã chấm, 75 không phải phép thử, 674 phép thử thật, 216 trượt**. Đêm thứ hai mươi tư là đêm hiệu chỉnh
sát nhất: độ tin trung bình 65,8 phần trăm dự báo 8,2 lần trượt và em trượt đúng 8. Đêm thứ hai mươi ba là đêm đầu tiên em
**tự tin quá tay**: độ tin trung bình 60,5 phần trăm dự báo 7,9 lần trượt mà em trượt 11. Riêng đêm thứ hai mươi hai: 54 dự đoán,
52 phép thử thật, 17 trượt, độ tin trung bình 59,9 phần trăm so với tỉ lệ đạt 0,673, và độ tin ấy dự báo 20,8 lần trượt, sát nhất từ trước tới nay. Trong đó đã
tính các lần chấm lại của đêm thứ hai mươi: AE6 thành trượt (theo bản kiểm toán đêm thứ năm); BW1 tới BW4, CE2, CQ1, CR1, CR2, CU2 thành không phải phép thử. Đêm
thứ nhất có thêm 45 dự đoán, 11 trượt, độ tin ghi bằng chữ. Con số "88 sai, 84 sai thật" của các đêm trước đã tính X2 của đêm thứ nhất trong khi tổng 311 không
tính đêm ấy; đúng là 87 và 83 trong 311.

| độ tin đã nói | phép thử thật | đạt | tỉ lệ đạt | độ tin trung bình |
|---|---|---|---|---|
| 50 tới 59 | 92 | 53 | 0,58 | 53 |
| 60 tới 69 | 113 | 81 | 0,72 | 62 |
| 70 tới 79 | 54 | 41 | 0,76 | 72 |
| 80 tới 89 | 24 | 24 | 1,00 | 83 |

18 dự đoán dưới 50 phần trăm không đưa vào bảng (10 đạt). Trung bình em nói 61,5 phần trăm, thực tế đạt 68,4 phần trăm: kỳ vọng chừng 205 lần trượt, thấy 168. Em đặt
độ tin quá thấp từ dải 60 trở lên. **Đính chính câu cũ ở mục này:** em từng viết "từ đêm thứ mười bảy em nâng độ tin lên và số sai đã gần kỳ vọng". Số liệu không
ủng hộ vế đầu cho tới đêm thứ hai mươi. Tính cả đêm thứ hai mươi mốt thì độ tin trung bình từ đêm thứ mười bảy là 0,637 so với 0,609 của đêm thứ hai tới mười sáu, và
điểm Brier khá hơn (0,194 so với 0,209); nhưng mức khá ấy chủ yếu đến từ hai đêm cuối, không phải từ đêm thứ mười bảy. Hai dự đoán không chấm được (AS3, BH1) vẫn đang tính là trượt.
