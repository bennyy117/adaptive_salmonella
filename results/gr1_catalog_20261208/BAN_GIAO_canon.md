> **Bổ sung đêm thứ mười ba (08/12/2026). ĐÍNH CHÍNH phần bổ sung đêm thứ mười hai, đọc trước.**
>
> 1. **Điều 1 của phần bổ sung đêm thứ mười hai phải rút.** Đêm ấy em viết rằng thiếu cột beta
>    lactamase là "lần đầu dự án có một lời giải thích cơ chế" cho mức phạt thời kỳ. Đêm nay em kiểm
>    bằng thiết kế chéo và **nó bị bác**: thêm tám cột beta lactamase vào ma trận accessory đổi mức
>    phạt **đúng 0,0000** (bốn thuốc beta lactam +0,1754 trước và sau; gộp bảy thuốc +0,1186 trước và
>    sau). Chỗ nhầm: bốn thuốc beta lactam cũng chính là bốn thuốc **ít ca kháng nhất** ở thời kỳ cũ
>    (FOX 21, AXO 26, AUG 27, AMP 97 so với CHL 49, TET 93, FIS 100), và tương quan hạng với mức phạt
>    của **số ca kháng** (trừ 0,679) mạnh hơn của **số cột cơ chế** (trừ 0,571).
>    Những gì còn đúng: ma trận accessory thật sự không có cột beta lactamase nào; ở không gian **ít
>    chiều**, bỏ chúng đi làm mức phạt bốn thuốc ấy tăng từ 0,0000 lên +0,0409; và ở không gian nhiều
>    chiều L1 vẫn chọn chúng với hệ số lớn (`blaTEM` 6,91 cho AMP, `blaCMY` 5,04 cho FOX).
> 2. **Mức phạt thời kỳ lớn chỉ tồn tại ở đúng một tổ hợp**: cohort nội bộ, không gian accessory nhiều
>    chiều, phạt L2. Đổi bất cứ thứ gì trong ba thứ ấy thì nó xuống dưới 0,04: sang L1 (+0,0218, đợt
>    AY), sang không gian 30 cột (+0,0000, đợt BN), hay sang cohort ngoài cắt theo năm 2013 (+0,0245
>    tới +0,0307, đợt BO). Đây là câu cuối cùng cho chuyện thời kỳ.
> 3. **Luật tra gene hơn mô hình trên trục thời gian của cohort ngoài nữa** (đợt BO): 122 ô sai so với
>    177 tới 180 ở thời kỳ cũ, 34 so với 39 tới 43 ở thời kỳ mới. Cộng với đợt BL (giữ lại serovar)
>    thì câu ấy đã đứng trên cả hai trục chia của cohort ngoài.
> 4. **Danh mục v2 nên thay danh mục v1** (đợt BP), với đúng hai dòng: thêm SPT cho allele có `Subclass`
>    chứa STREPTOMYCIN mà gốc họ là `aadA` hoặc `ant(3'')`; siết AZM còn `Subclass` chứa AZITHROMYCIN
>    hoặc ERYTHROMYCIN. Spectinomycin đi từ **16 ô bỏ sót trên 16 ô kháng** xuống **0 bỏ sót và 0 báo
>    nhầm**: trong 264 bộ gen có nhãn, đúng 16 bộ mang `aadA` và cả 16 là 16 bộ kháng. Azithromycin bớt
>    3 ô báo nhầm (`estX-3` là TYLOSIN, không phải azithromycin). Cột streptomycin không đổi một ô nào.
>    Tính cả spectinomycin, tổng ô sai trên mười bảy thuốc giảm từ 297 xuống **278**.
>    Nói kèm: hai dòng này do kết quả của đợt AW gợi ra, nên phần lợi là chặn trên; phần không biết
>    trước là chi phí báo nhầm, và nó bằng không.
>
> Bảng đầy đủ: mục BN trong `results/gr1_era_20261208/SUMMARY_VI.md`, mục BO và BP trong
> `results/gr1_catalog_20261208/SUMMARY_VI.md`.

> **Bổ sung đêm thứ mười hai (08/12/2026). Đọc phần này trước tiên: nó đổi cách đọc cả nhánh mô hình.**
>
> 1. **Ma trận accessory mà mọi mô hình của dự án được huấn luyện KHÔNG có cột beta lactamase nào**
>    (đợt BK). Trong toàn bộ 18.125 cột có đúng một cột, `blaTEM`, có mặt ở 1 trên 1.167 bộ gen, và
>    phép lọc tần suất loại nó khỏi 4.073 cột được dùng. Với AMP, AUG, AXO và FOX, mô hình **không có
>    gì để nhìn**; nó chọn `merT` và `merA` (kháng thủy ngân, dấu plasmid) cùng các mã locus không tên.
>    Hậu nghiệm, mức phạt thời kỳ tách hoàn toàn theo ranh giới ấy: ba thuốc **có** cột cơ chế phạt
>    trung bình +0,0900 (FIS 0,0700; CHL 0,0816; TET 0,1183), bốn thuốc **không có** phạt trung bình
>    +0,2559 (AMP 0,1340; FOX 0,2857; AUG 0,2963; AXO 0,3077). Sau bốn giả thuyết chết, đây là lần đầu
>    có một lời giải thích **cơ chế**, và nó kiểm được: thêm cột beta lactamase vào ma trận rồi chạy
>    lại. Việc ấy phải chốt trước ở một đêm sau.
> 2. **Luật tra gene hơn mô hình học ở cả hai cohort** (đợt BL). Ở cohort ngoài với tám serovar, giữ
>    lại một serovar mỗi vòng và cho mô hình đúng cùng đầu vào (30 cột họ gene): danh mục máy sai
>    **157 ô**, mô hình tốt nhất sai **257 ô**, danh mục gốc sai 501 ô. Mô hình thua ở cả hai đầu, bỏ
>    sót 0,0702 so với 0,0260 và báo nhầm gần bằng nhau. Nó sụp ở Heidelberg (87 so với 16) và Infantis
>    (60 so với 28), tức đúng các serovar mà tập huấn luyện không dạy đủ.
> 3. **Mô hình không thêm được gì lên trên một danh mục đúng** (đợt BM), nay đã thử với cả L2 (đợt AF)
>    lẫn L1 thưa có C chọn trung thực, và với ba cách gộp. Cộng điểm cho đúng 34 ô sai ở thời kỳ cũ, y
>    hệt luật một mình; ở thời kỳ mới nó **tệ hơn** (25 so với 15). Khi đưa dự đoán của luật vào làm một
>    cột, hệ số của chính cột ấy là hệ số dương lớn nhất ở **7 trên 7** thuốc, độ lớn 7,7 tới 9,5 trong
>    khi cột accessory lớn nhất chỉ 0,15 tới 1,4.
> 4. **Nhưng điều 3 phải đọc cùng điều 1.** "Mô hình không thêm được gì" một phần có thể vì mô hình
>    không được cho thứ cần nhìn. Phép thử đúng cho câu ấy là chạy lại sau khi thêm cột beta lactamase.
>
> Bảng đầy đủ: mục BK và BM trong `results/gr1_era_20261208/SUMMARY_VI.md`, mục BL trong
> `results/gr1_catalog_20261208/SUMMARY_VI.md`.

> **Bổ sung đêm thứ mười một (08/12/2026). Đọc phần này trước tiên.**
>
> 1. **Danh mục máy của đợt AV gần như đã vét hết phần làm được bằng danh mục** (đợt BI). Mở 52 ô bỏ
>    sót ở bộ gen mang allele ra xem: **44 ô** là bộ gen chỉ mang allele của nhóm thuốc khác, **8 ô**
>    là bộ gen mang allele cùng `Class` mà luật không tính, và bảy trong tám ô ấy là luật **đúng về cơ
>    chế** (`blaTEM-1` cho ceftriaxone hay cefoxitin, `aph(3')-Ia` cho gentamicin, `aadA` cho
>    kanamycin). Chỉ **một ô** đáng xem lại: `590.16884` kháng kanamycin và mang `aac(6')-Ib4`, đúng
>    allele mà ba tệp NCBI ghi hai kiểu. Nên việc còn lại của `canon.py` là **một dòng tùy chọn**, chứ
>    không phải một danh mục dang dở.
> 2. **Lời giải thích "bản lắp ráp đánh mất gene" đã bị loại** (đợt BJ). Trong 984 bộ gen trống allele,
>    28 bộ có nhãn kháng, và **không bộ nào** có `mdsA` hay `mdsB` bị gọi `PARTIAL` (cả nhóm có 10 bộ
>    như thế); thiếu hẳn một trong hai gene là 1 trên 28 so với 2 trên 956, p 0,083. Và trong các bộ
>    gen mang allele, có lời gọi `PARTIAL` **không** làm tăng bỏ sót (0,0192 so với 0,0254, p 0,68).
> 3. **Dự án đang trộn hai phiên bản chú giải, và nên chạy lại cho đồng nhất** (đợt BJ). Bộ gen chú
>    giải bằng AMRFinderPlus 4.2.7 có tỉ lệ ô sai **0,1066** so với **0,0641** của bản 4.2.5 (p 0,015),
>    và cơ sở dữ liệu refgene mới gọi nhiều hơn **0,892 allele** mỗi bộ gen (p dưới 0,00001). Phiên bản
>    gắn với lô dữ liệu nên đây có thể là khác biệt theo lô, nhưng dù thế nào thì một bảng trộn hai
>    phiên bản không nên là nền của một con số công bố.
> 4. **Trước khi dẫn bất kỳ tỉ lệ bỏ sót nào, phải nói dải đo** (đợt BH). Bảng NARMS công khai ghi MIC
>    **đã bị chặn trên** ở đỉnh dải và không giữ dấu lớn hơn: năm trong bảy thuốc chỉ có đúng một bậc
>    kháng (AMP, AUG, CHL, FOX ở 32; FIS ở 256 trong khi ngưỡng CLSI là 512). Nên câu hỏi "ô sai có nằm
>    sát ngưỡng không" **không hỏi được** ở cohort nội bộ. Ở nơi hỏi được thì câu trả lời rất mạnh:
>    streptomycin cho tỉ lệ bỏ sót **0,4545** ở bậc kháng thấp nhất so với **0,0242** ở các bậc cao
>    hơn, tức gấp 18,8 lần.
>
> Bảng đầy đủ: mục BH, BI và BJ trong `results/gr1_catalog_20261208/SUMMARY_VI.md`.

> **Bổ sung đêm thứ mười (08/12/2026). Đọc phần này trước tiên.**
>
> 1. **Câu "đợt cũ dạy được đợt mới, đợt mới không dạy được đợt cũ" (điều đọc thứ hai của đợt P) phải
>    viết lại** (đợt BG). Bất đối xứng `A` (mức phạt thời kỳ cũ trừ mức phạt thời kỳ mới) **đổi dấu**
>    khi đổi cấu hình: trong mười hai ô (ba cấu hình nhân bốn ngưỡng) có **mười ô âm và hai ô dương**,
>    và cả hai ô dương đều là L2. Với L1 chọn C trung thực, `A` là trừ 0,0412. Trị tuyệt đối lớn nhất
>    đúng ở L2 ngưỡng 0,5, tức đúng cấu hình đợt P dùng. Dữ liệu có nghiêng theo chiều ấy nhưng nhỏ hơn
>    một bậc: tỉ lệ kiểu gene chưa từng thấy 0,2333 so với 0,2031, tỉ lệ kháng 0,1321 so với 0,1026.
> 2. **Câu "sai số còn lại là tính chất của mẫu và đoán trước được" hiện chỉ đứng ở cohort ngoài** (đợt
>    BE). Ở cohort nội bộ phép thử suy biến: trong 183 bộ gen mang allele có ô kháng ở cả hai nửa,
>    **không bộ nào** bỏ sót ở nửa B. Lý do không phải là hiện tượng vắng mặt mà là **luật gần như
>    không sai**: 38 trên 45 ô bỏ sót nội bộ nằm ở bộ gen trống allele, và cả 17 ô bỏ sót của nửa B đều
>    ở đó. Chỉ cần một bộ gen trùng ở cả hai nửa là p đã 0,022, nên phép thử có sức dò.
> 3. **Một ô nhạy nằm ngay dưới ngưỡng bị gọi nhầm gần một trăm lần thường xuyên hơn** (đợt BF): 5 trên
>    11 ô (0,4545) so với 46 trên 9.348 ô (0,0049). Với ô bỏ sót thì hình yếu hơn và phép đo đã chốt
>    của em bị hỏng vì dải pha loãng mỗi thuốc dừng ở một chỗ khác nhau; bản sửa hậu nghiệm (so bậc
>    kháng thấp nhất của chính thuốc ấy) cho 0,0476 so với 0,0190, tức gấp 2,50 lần.
>    Và nhóm bộ gen **trống allele** không phải nhóm kháng rất mạnh: khoảng cách trung vị tới ngưỡng là
>    1,0 bậc, còn nhóm mang allele là 1,5 bậc. Chúng là những ô kháng bình thường ở một bộ gen không
>    mang gì, đúng hình của chuyện nhầm mẫu.
> 4. **Cohort nội bộ còn lệch hơn cohort ngoài về hai dân số**: 915 trên 1.167 bộ gen trống allele, và
>    **84 phần trăm** ô bỏ sót nằm ở đó (cohort ngoài là 49 phần trăm).
>
> Bảng đầy đủ: mục BE và BF trong `results/gr1_catalog_20261208/SUMMARY_VI.md`, mục BG trong
> `results/gr1_era_20261208/SUMMARY_VI.md`.

> **Bổ sung đêm thứ chín (08/12/2026). Đọc phần này trước tiên.**
>
> 1. **Danh sách bộ gen đáng ngờ là một công cụ sàng lọc dùng được, không chỉ một mô tả** (đợt BC).
>    Chia mười sáu thuốc làm hai nửa (chín thuốc của đợt AV, bảy thuốc của đợt AW, hai nguồn nhãn khác
>    nhau), và chỉ xét các bộ gen **có mang allele**: bộ gen đã bỏ sót ở nửa A có tỉ lệ bỏ sót ở nửa B
>    là 0,2857, so với 0,0120 ở các bộ còn lại. Tỉ số chênh **33**, p Fisher 0,00006; chiều ngược cho
>    cùng con số; có chỉnh số ô kháng và số allele thì hệ số vẫn dương với p 0,00003; bỏ streptomycin ra
>    vẫn còn p 0,00066. Với ô báo nhầm: tỉ số chênh **15,4**, p dưới 0,00001.
>    Nên câu của đêm thứ tám được nâng lên: sai số còn lại của luật là một tính chất **của mẫu** và nó
>    **đoán trước được**.
> 2. **Có một cách chữa mức phạt thời kỳ mà triển khai được** (đợt BB). Cắt ngưỡng sao cho tỉ lệ dự
>    đoán dương bằng **tỉ lệ kháng thật ở nơi triển khai** (cần biết nền, không cần nhãn từng mẫu) đưa
>    bỏ sót vượt thời kỳ của L2 từ 0,2663 xuống **0,1453**. Cẩn thận với cách cắt theo nền **huấn
>    luyện**: nó làm mức phạt nhỏ lại (từ +0,1186 còn +0,0169) nhưng vì cả hai nhánh cùng tệ đi, bỏ sót
>    thành 0,2857. Một bảng chỉ có cột "mức phạt" sẽ khoe cách sai và giấu cách đúng.
> 3. **Câu "75 phần trăm mức phạt là chuyện ngưỡng" phải viết lại.** Em tính lại được 69,4 phần trăm
>    cho L2, và với L1 thì mức phạt (vốn đã nhỏ, +0,0218) biến mất **sạch** khi đổi ngưỡng. Câu đúng:
>    mức phạt của cả hai cấu hình đều là chuyện ngưỡng, nhưng **L2 còn để lại +0,0363 sau khi chữa
>    ngưỡng, còn L1 không để lại gì**.
> 4. **Luật tra gene vẫn hơn mọi mô hình, sau chín đêm.** Trong ba cấu hình nhân bốn ngưỡng, con số tốt
>    nhất là bỏ sót 0,0896 ở thời kỳ cũ; luật đạt 0,0702 mà không huấn luyện gì.
> 5. **Phép thử mẫu đứng cạnh của đợt AR không lặp lại được ở cohort ngoài** (đợt BD): 3 trên 28 bộ gen
>    bất thường có mẫu đứng cạnh trùng khớp, phân bố rỗng cho 1,13 với phân vị 97,5 là 3, p 0,0925. Một
>    phân tích **hậu nghiệm** hạn vào 6 bộ gen có kiểu hình từ 3 thuốc cho 2 trùng khớp với p 0,0120 và
>    một cặp khác serovar khác MLST, nhưng nó không được chốt trước nên không tính. Câu phải nói: phát
>    hiện của đợt AR hiện **chỉ có ở cohort nội bộ**.
>
> Bảng đầy đủ: mục BC và BD trong `results/gr1_catalog_20261208/SUMMARY_VI.md`, mục BB trong
> `results/gr1_era_20261208/SUMMARY_VI.md`.

> **Bổ sung đêm thứ tám (08/12/2026). Đọc phần này trước tiên.**
>
> 1. **Sai số còn lại của luật là chuyện cấp mẫu, không phải chuyện danh mục thiếu dòng** (đợt BA).
>    Trên 16 thuốc và 23.540 ô có nhãn, luật máy bỏ sót 102 ô và báo nhầm 179 ô, và **cả hai đều dồn
>    vào vài chục bộ gen**: 9 bộ gen có từ 3 ô bỏ sót (phân bố rỗng cho 0,03; p 0,0001) và 12 bộ gen có
>    từ 3 ô báo nhầm (rỗng 1,86; p 0,0001). Một đầu là mẫu kháng mà bộ gen trống allele (984 bộ gen
>    trống có đúng 50 ô kháng, cả 50 đều bỏ sót), đầu kia là bộ gen mang cả bộ gene kháng mà nhãn nhạy
>    khắp nơi. Bộ gen có mang allele chỉ bỏ sót **52 trên 3.284** ô kháng, tức 1,58 phần trăm.
>    Danh sách 21 bộ gen kèm câu hỏi: `results/gr1_catalog_20261208/hoi_lab_ngoai_cohort.csv`.
> 2. **Sàn nhiễu của nhãn là 0,0033, nhỏ hơn sai số của luật** (đợt AZ). 131 BioSample có hai khóa cho
>    1.505 ô so được, và chỉ 5 ô lệch nhãn; 4 trong 5 là streptomycin với một bên chữ phòng ghi, một
>    bên MIC đo. Luật máy sai 0,0090 trên chính các khóa ấy, tức gấp gần ba lần sàn nhiễu. Sai số của
>    luật là sai số thật.
>    **Nhưng đừng bỏ bản trùng bằng cách giữ khóa đầu**: 428 ô nhãn chỉ nằm ở một trong hai khóa (AUG
>    cả 131 cặp, CIP 130 trên 131), nên giữ khóa đầu mất 258 ô, giữ khóa sau mất 170 ô. Phải **gộp hai
>    bản ghi thành một chủng** rồi hợp nhãn. Lưu ý: cả 131 cặp dùng chung một `asm_acc`, nên hai khóa
>    là cùng một bản lắp ráp, và phép so kiểu gene giữa chúng không có thông tin gì.
> 3. **Dòng "đổi L2 sang L1" phải viết lại cho chặt** (đợt AY). Khuyến nghị đứng vững: với C chọn bằng
>    CV **chỉ trong thời kỳ huấn luyện**, L1 bỏ sót 0,1308 vượt thời kỳ ở thời kỳ cũ, so với 0,2663 của
>    L2 mặc định. Ba điều phải sửa kèm:
>    - Con số **0,1259** mà đợt U báo là của một C chọn sau khi đã nhìn tập đo; con số trung thực là
>      **0,1308**, và độ lạc quan của phép chọn đo được là 0,0218.
>    - Lưới của đợt U cụt một đầu (0,01 tới 1, lấy đúng điểm biên). Vùng tốt nằm ở **C bằng 3 tới 10**,
>      nơi bỏ sót còn 0,1162 và khoảng cách thời kỳ gần như biến mất (+0,0058).
>    - L2 với C chọn trung thực **tệ hơn** L2 mặc định (0,3099 so với 0,2663), nên cái hơn của L1 là
>      thật, không phải chuyện C mặc định đặt sai chỗ.
> 4. **Con số chia ngẫu nhiên phải báo kèm biên độ hạt.** Cùng một ô (L2 C bằng 1, bỏ sót chia ngẫu
>    nhiên, thời kỳ cũ) cho 0,1283 tới 0,1622 qua năm hạt, biên độ 0,0339. Đợt P báo 0,1356 và đợt U
>    báo 0,1477 cho đúng ô ấy: hai con số không mâu thuẫn, chúng là hai hạt. Mọi "khoảng cách thời kỳ"
>    của dự án là hiệu của một số tất định trừ một số lung lay ±0,017, nên **không báo nó tới bốn chữ
>    số thập phân**. Thứ hạng thì không đổi.
>
> Bảng đầy đủ: mục AZ và BA trong `results/gr1_catalog_20261208/SUMMARY_VI.md`, mục AY trong
> `results/gr1_era_20261208/SUMMARY_VI.md`.

> **Bổ sung đêm thứ bảy (08/12/2026). Đọc phần này trước tiên: nó đổi hình dạng của bản bàn giao.**
>
> 1. **Năm dòng sửa tay đều đã nằm sẵn trong trường `Subclass` do NCBI tuyển chọn** (đợt AV). Dựng danh
>    mục **máy móc** ở mức allele từ `Class` và `Subclass` của AMRFinderPlus, không nhìn một nhãn nào,
>    cho 157 ô sai ở cohort ngoài và 82 ô ở nội bộ (gộp chín thuốc), so với 158 và 82 của danh mục sửa
>    tay, và 501 và 173 của danh mục gốc. Nên **khuyến nghị chính giờ là: lấy danh mục từ `Subclass` ở
>    mức allele**, và năm dòng sửa tay chỉ còn là kiểm tra chéo. Việc này cũng xóa mối lo "danh mục được
>    dò ra rồi chấm trên cùng cohort".
>    Ba điều phải nói kèm: bảng luật từ Subclass sang thuốc vẫn do người viết; 9 trên 114 allele không
>    gán được (`oqxA`, `oqxB`, `catB3`, `catB11`, `aac(6')-Ib-cr5`, `lnu(F)`, ba biến thể `ramR`), trong
>    đó `oqx` cho NAL và `catB` cho CHL là mất mát thật; và CIP thì danh mục máy cũng sai y như danh mục
>    gốc (98 ô), vì nó tính mọi đột biến QRDR trong khi nhãn CIP gộp trung gian vào nhạy. CIP dùng luật
>    đếm của đợt AS, không dùng danh mục nhị phân nào.
> 2. **Luật tra gene đứng được trên bảy thuốc chưa đêm nào chấm** (đợt AW, phép thử ngoài mẫu mạnh nhất
>    dự án có). Luật viết từ `Subclass` trước khi đọc nhãn: gộp tám thuốc mới, bỏ sót 21 trên 279 ô kháng
>    (0,0753) và báo nhầm 30 trên 6.388 ô nhạy (0,0047). Ceftiofur 2 bỏ sót trên 168; trimethoprim với
>    sulfamethoxazole 1 trên 36; kanamycin 2 trên 27; nội bộ ceftiofur bắt đủ 9 chủng, không báo nhầm.
>    Hai chỗ phải nói kèm: **spectinomycin không có luật** (16 trên 21 ô bỏ sót là nó, vì không allele
>    nào có chữ SPECTINOMYCIN trong `Subclass`), và nếu bỏ 131 bản trùng BioSample thì bỏ sót thành
>    0,0803, vừa quá ngưỡng 0,08 em đã chốt trước.
> 3. **Ngưỡng gentamicin không còn là điều kiện chặn** (đợt AX). Đổi sang ngưỡng NARMS hiện hành (kháng
>    từ 8) thì 34 ô MIC đúng 8 từ chỗ bị bỏ thành kháng và 6 ô từ nhạy thành bỏ; cột GEN lên 2.084 ô,
>    300 kháng. Cả hai dòng vẫn được đề nghị và vững hơn: tập đơn `ant` 37 bộ gen với 34 kháng (dò một
>    lượt) hay 57 với 54 (dò hai lượt), tập đơn `aph` 322 bộ gen với 21 kháng. Bỏ sót cột GEN không đổi
>    một ô nào (8 ô ở cả hai ngưỡng), báo nhầm xuống từ 39 còn 33. Nên: cứ sửa cột GEN, rồi thống nhất
>    ngưỡng sau, nhưng phải thống nhất trước khi công bố số liệu GEN.
>    `aph` một mình cho MIC gentamicin đậu ở 0,25 và 0,5, cách ngưỡng bốn tới sáu bậc pha loãng, dù chọn
>    ngưỡng nào. Lời cảnh báo cũ về `ant` vẫn nguyên: nội bộ 0 trên 3 bộ gen mang `ant(2'')-Ia` có chữ
>    `Gen`.
>
> Bảng đầy đủ: `results/gr1_catalog_20261208/SUMMARY_VI.md`, các mục AV, AW, AX.

> **Bổ sung đêm thứ sáu (08/12/2026). Đọc phần này trước, rồi tới đính chính đêm thứ năm ngay dưới.**
>
> 1. **`ant` vào GEN không còn là dòng một serovar** (đợt AT). Khi dò hai lượt (lượt hai tạo tập đơn
>    từ danh mục đã bỏ `aph`), tập đơn của `ant` có 34 chủng, 31 kháng, ở ba serovar (Heidelberg 8 chủng,
>    7 kháng; Infantis 2, cả hai kháng; Saintpaul 24, 22 kháng), và dòng sống qua cả lần bỏ Saintpaul.
>    Lời cảnh báo còn lại: nội bộ 0 trên 3 bộ gen mang `ant(2'')-Ia` có chữ `Gen`, và gene này cho MIC
>    quanh ngưỡng (20 trên 21 ô kháng ngoài cohort ở đúng 16 mg/L).
> 2. **Ngưỡng gentamicin cần thống nhất trước khi sửa cột GEN.** Trang NARMS hiện ghi kháng từ 8 mg/L;
>    bảng nhãn ngoài cohort của dự án xếp lớp theo 16. Với `ant(2'')-Ia`, chọn ngưỡng nào đổi nhãn của
>    chính nhóm ấy.
> 3. **Dòng thứ sáu, nhất quán cơ chế: thêm `blaFOX` vào AMP và AUG** (nó đã có ở AXO và FOX). Bớt 3
>    ô bỏ sót, không thêm báo nhầm nào, nhưng chỉ có 2 bộ gen mang `blaFOX`. Giao kèm chữ "bằng chứng
>    mỏng".
> 4. **CIP: thay danh sách nhị phân bằng luật đếm** (đợt AS): không yếu tố nào là nhạy, một yếu tố (một
>    đột biến QRDR hoặc một gene plasmid) là trung gian; khớp lớp MIC ở 1.509 trên 1.514 bộ gen (sau khi sửa phép ghép khóa với bảng QRDR). Mục tiêu
>    "kháng" chưa đánh giá được vì các bộ gen kháng (Kentucky ST198, Infantis ST32) thiếu chú giải và
>    thiếu vị trí `gyrA` 87. Dòng "bỏ `gyrA` khỏi CIP" vì thế không còn cần: luật đếm thay cho nó.
>
> Bảng đầy đủ: `results/gr1_catalog_20261208/SUMMARY_VI.md`, các mục AS và AT.

> **Đính chính đêm thứ năm (08/12/2026), sau kiểm toán độc lập. Đọc phần này trước.**
>
> Bản bàn giao đúng là **ba dòng có MIC đo đỡ và một dòng có điều kiện**, không phải bốn dòng như
> dưới, và không phải năm dòng như chỉ mục đêm thứ tư viết.
>
> | dòng | bằng chứng hiện có | khuyến nghị |
> |---|---|---|
> | bỏ `blaHERA` khỏi AXO | 22 bộ gen mang một mình có nhãn suy từ MIC, 0 kháng | giao |
> | bỏ `aph` khỏi GEN | 233 trên nhãn MIC (13 kháng, gần hết cùng mang `ant`); bỏ `ant` ra thì 1 trên 302; nội bộ 0 trên 92 | giao, chắc nhất |
> | thêm `ant` vào GEN | 21 trên nhãn MIC (19 kháng), nhưng 19 trong số ấy là Saintpaul ST27, Heidelberg chỉ 3 chủng, 20 trên 21 ô kháng nằm đúng ở MIC 16, và nội bộ **0 trên 3** | giao kèm lời cảnh báo: đúng ở một serovar, ngược ở cohort nội bộ |
> | bỏ `gyrA` khỏi CIP | 93 chữ lab ghi, **không** nhãn MIC nào; MIC CIP đo thật của bộ gen mang riêng `gyrA` là 15 I, 1 R, 1 S | chỉ giao nếu mục tiêu là R so với phần còn lại; nếu mục tiêu là "không nhạy" thì `gyrA` đúng |
> | bỏ `qnr` khỏi CIP (dòng thứ năm của đêm thứ tư) | các "báo nhầm" là bộ gen trung gian; MIC đo của bộ gen mang riêng `qnr` là 7 I, 1 R | **rút, không giao** |
>
> Hai điều phải nói kèm. Nhãn CIP của cả hai cohort gộp trung gian vào nhạy, và cohort ngoài mất 86
> trên 87 bộ gen kháng CIP khi nối vào ma trận họ, nên CIP chưa đánh giá được. Và câu "ba thuốc
> GEN, CIP, NAL chưa từng được báo" dưới vẫn đúng, nên không con số đã công bố nào phải rút vì các
> dòng này. Bảng chi tiết: `results/gr1_audit_20261208/KIEM_TOAN_VI.md`.

# Bàn giao: bốn dòng cần sửa trong `code/seqgraph_pipeline/canon.py`

Em **không** sửa tệp đó. Nó là đường chạy của mọi con số đã công bố, nên việc sửa phải do người giữ
nó quyết, và phải chạy lại những gì cần chạy lại. Dưới đây là đúng thứ cần đổi, bằng chứng kèm
theo, và danh sách thứ sẽ đổi theo.

## Thay đổi đề nghị

Trong `FAM_DRUG`:

```
"AXO": [... bỏ "blaHERA" ...]          # giữ nguyên blaHERA ở "AMP"
"CIP": [... bỏ "gyrA" ...]             # giữ nguyên gyrA ở "NAL"
"GEN": ["aac", "ant"]                  # bỏ "aph", thêm "ant"
```

## Bằng chứng, trên nhãn đo của cohort ngoài

| cặp | bộ gen mang một mình | kháng | Wilson 95% | nền của thuốc |
|---|---|---|---|---|
| `blaHERA` cho AXO | 23 | 0 | 0,000 tới 0,143 | 0,005 |
| `gyrA` cho CIP | 93 | 0 | 0,000 tới 0,040 | 0,000 |
| `aph` cho GEN | 317 | 16 | 0,031 tới 0,080 | 0,019 |
| `ant` cho GEN (đang thiếu) | 24 | 21 | 0,690 tới 0,957 | 0,019 |

Kiểm ngoài mẫu (giữ lại một serovar để suy danh mục, gộp 8 lần): báo nhầm 511 ô xuống 95 ô, bỏ sót
87 ô lên 89 ô. Trên cohort nội bộ Typhimurium, không dùng một dòng nào để suy: báo nhầm 162 ô xuống
66 ô, bỏ sót giữ nguyên 46 ô.

Cơ chế: `aph(3'')-Ib` và `aph(6)-Id` là strA và strB, của streptomycin; `aph(3')` của kanamycin;
`aph(4)` của hygromycin. Không enzyme nào nhận gentamicin. `ant(2'')-Ia` thì có. `gyrA` đơn lẻ làm
tăng MIC ciprofloxacin mười sáu lần nhưng không vượt ngưỡng kháng. `blaHERA` không làm đổi MIC
ceftriaxone chút nào.

## Thứ sẽ đổi theo nếu áp dụng

- Mọi bảng dùng `canon.FAM_DRUG` cho **AXO** ở cohort ngoài: báo nhầm từ 27 ô xuống 4 ô. Nội bộ: 1 ô
  xuống 0 ô. Bảy thuốc chính còn lại **không đổi một ô nào**.
- GEN, CIP, NAL chưa từng được báo trong các đợt trước, nên không có con số đã công bố nào phải rút
  ở ba thuốc đó.
- Phép so "mô hình học với luật tra gene": phần hơn của mô hình tụt từ +0,0597 AP xuống +0,0097 và
  khoảng tin cậy chứa 0.

## Đề nghị thứ hai, lớn hơn và nên bàn trước khi làm

Gốc của lỗi không nằm ở `FAM_DRUG` mà ở `canon.canon`: nó gộp theo tiền tố ba chữ, nên trộn các
enzyme khác phổ vào một họ. Tách `aph` thành `aph3`, `aph4`, `aph6` và `aac` thành `aac3`, `aac6I`,
`aac6II` thì `FAM_DRUG` viết theo cơ chế được. Việc này đổi **số cột của ma trận họ thống nhất**,
nên mọi mô hình chạy trên nó phải chạy lại. Đo thử cho thấy phần lợi nhỏ: luật ở mức allele cho
gentamicin được F1 0,9270 so với 0,9165 của bản vá bốn dòng, và trên cohort nội bộ hai bản giống
nhau từng ô. Nên nếu phải chọn một việc thì chọn bốn dòng.

## Một chỗ chưa kết luận được

`aac(3)-IVa`: 23 bộ gen mang một mình, 5 kháng gentamicin, trái với sách. 14 trong số đó cùng một
tổ hợp bốn allele nên có thể chỉ là một dòng. Em **không** đề nghị đổi gì ở đây; cần thêm bộ gen.

Bảng đầy đủ: `j_audit_all_pairs.csv` (mọi cặp), `j_catalog_revised_fulldata.csv` (danh mục sửa),
`k1_loso_cells.csv` (kiểm ngoài mẫu), `l1_internal_by_drug.csv` (cohort nội bộ).
