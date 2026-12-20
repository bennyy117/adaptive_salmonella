# Kiểm tính mới trước khi nhắm Q1 (21/12/2026)

## Kết luận một câu

**Phép hậu kiểm sinh đôi, thứ mà mười đêm qua em gọi là "bản giao", không mới về mục đích và bị chính thực hành chuẩn của NARMS áp đảo theo đúng chỉ số
của dự án.** Phần có thể là mới nằm ở **giải phẫu phần sai còn lại**, không nằm ở công cụ. Bài Q1 nếu có thì phải là một bài phân tích, không phải một
bài công cụ.

## Điều làm đổ khung cũ

Bài NARMS gốc về Salmonella, McDermott và cộng sự 2016 trên *Antimicrobial Agents and Chemotherapy*, viết ở phần phương pháp rằng ở lần thử đầu chừng
10 phần trăm số chủng có ít nhất một chỗ kiểu hình không khớp kiểu gen, và **ở mọi chỗ lệch, cả giải trình tự lẫn kháng sinh đồ đều được làm lại**. Sau
khi làm lại thì còn 88 chỗ lệch trên 8.960 phép thử, tức khớp 99,0 phần trăm.

Nghĩa là cách chọn ô cần đo lại mà cả ngành đang dùng là: **đo lại mọi ô mà kiểu gen gọi khác kiểu hình**. Dự án chưa từng so phép hậu kiểm với cách ấy.
So bằng chính chỉ số của dự án (`code/gr1_era/part_ss_chuan.py`):

| | ô sai | cách chuẩn: đánh dấu | bắt được | giá | phép hậu kiểm sinh đôi: đánh dấu | bắt được | giá |
|---|---|---|---|---|---|---|---|
| nội bộ, bảy năm | 15 | 15 | 15 | 1,0 | 23 | 6 | 3,8 |
| ngoài, tám serovar | 100 | 100 | 100 | 1,0 | 265 | 21 | 12,6 |

Cách chuẩn đánh dấu **đúng** tập ô sai, nên theo chỉ số của dự án nó bắt trọn với giá 1,0. Phép hậu kiểm bắt 6 trên 15 và 21 trên 100 với giá cao gấp 4
và 13 lần. Đây là lỗi lớn nhất của cả dự án về phương pháp: em dựng một công cụ suốt mười đêm mà không chạy đường cơ sở hiển nhiên nhất của ngành.

**Chỗ duy nhất phép hậu kiểm còn có thể làm được điều cách chuẩn không làm** là các ô mà kiểu gen và kiểu hình **cùng sai theo một chiều**, nên cách chuẩn
không bao giờ thấy. Đó là 17 ô nội bộ và 244 ô ngoài bị đánh dấu dù luật gọi khớp nhãn. Dữ liệu này không có sự thật để kiểm xem trong đó có ô sai thật
nào không, nên không được nói gì về chúng.

**Một lo ngại thứ hai do đọc y văn mà ra.** Nếu NARMS đã đo lại mọi chỗ lệch **trước khi** công bố dữ liệu, thì những chỗ lệch còn nằm trong dữ liệu công
khai là những chỗ **đã sống sót qua một lần đo lại**. Khi ấy giả định "đo lại thì ra nhãn đúng", vốn đã là chặn dưới, còn yếu hơn nữa. Một kiểm toán lao
năm 2026 thấy cả 16 chỗ lệch đều lặp lại khi đo lại, và bài tổng quan của Yee, Dien Bard và Simner trên *Journal of Clinical Microbiology* 2021 viết rằng
đo lại không phải lúc nào cũng giải quyết được chỗ lệch. Em chưa biết dữ liệu NARMS 2015 tới 2022 của cohort nội bộ có qua bước đo lại ấy không, và
điều đó phải tra trước mọi thứ khác.

## Những gì đã có người biết, nên không được gọi là mới

- **Khớp chừng 99 phần trăm ở Salmonella không thương hàn**: McDermott 2016 (99,0 phần trăm), Neuert và cộng sự 2018 trên *Frontiers in Microbiology*
  (0,17 phần trăm số cặp chủng và thuốc bị lệch, trên 3.491 chủng của Public Health England). Sai số 0,61 phần trăm của dự án nằm đúng trong dải ấy.
- **Dải trung gian của cefoxitin**: McDermott thấy 20 trên 21 ô cefoxitin mang gene mà đo ra nhạy có MIC thấp hơn vạch đúng một bậc, tức là trung gian,
  và nói thẳng rằng dùng vạch trung gian sẽ cải thiện độ khớp. Đêm 29 tìm lại đúng điều ấy (5 trên 91 ô trung gian bị luật gọi kháng, cả 5 là FOX).
  Bài ấy cũng đếm trung gian là **nhạy**, khác với cả hai chính sách của dự án.
- **Thang MIC của NARMS bị kiểm duyệt ở hai đầu**: McDermott ghi rằng phần lớn chủng nằm ở hai đầu dải pha loãng nên không đánh giá được độ khớp giữa kiểu
  gen và MIC. Đêm 28 tìm lại điều ấy.
- **Nguyên nhân của chỗ lệch**: bài tổng quan của Yee 2021 liệt kê canh cấy lẫn, kháng không đồng nhất, **mất kháng do plasmid khi không còn áp lực chọn
  lọc**, gene không biểu hiện, dấu hiệu dương tính giả, và lỗi chép tay. Ý "bộ gen bị bỏ sót thiếu một đoạn DNA" của đêm 26 là một trường hợp của nguyên
  nhân thứ ba trong danh sách ấy.
- **Chủng gần như giống hệt mà khác kháng**: đã được mô tả trong các vụ dịch, ví dụ dòng DT104 mất gene kháng khi chuyển sang biến thể SGI1 ngay trong
  một vụ dịch (CDC, *Emerging Infectious Diseases* 2009).

## Những gì có thể là mới, phải kiểm sâu hơn trước khi viết

1. **Chỗ lệch của sinh đôi vượt quá độ lặp lại của kháng sinh đồ.** Trên 29.906 cặp sinh đôi nội bộ và 2.970 cặp ngoài tám serovar, cặp lệch nhãn cách
   nhau ít nhất hai bậc lưới, chỉ 0,14 và 0,40 phần trăm kề nhau, trong khi độ lặp lại trong một phòng thí nghiệm thường đạt 95 tới 100 phần trăm trong
   vòng một bậc. Còn nhiễu một bậc thì nằm gọn trong dải trung gian (61,5 phần trăm kề nhau). Em chưa tìm thấy ai tính khoảng cách MIC giữa các chủng
   cùng kiểu gen mà khác nhãn.
2. **Dấu vết bộ gen của chỗ bỏ sót**: bộ gen bị bỏ sót ngắn hơn chính sinh đôi của nó chừng 10 kb và ít contig hơn, hợp với việc mất một yếu tố di động
   giữa canh cấy đem đo và canh cấy đem giải trình tự. Đây là một phép đo trên dữ liệu công khai; cơ chế thì còn phải chứng minh bằng đọc thô.
3. **84,5 phần trăm ô báo nhầm nằm trên kiểu gen chưa có tiền lệ trong kho.**
4. **Khả năng soát của danh mục**: 9 trên 20 cặp không soát được ở bất kỳ cỡ mẫu nào trong một cohort tám serovar; cỡ mẫu cần bằng độ hiếm của họ gene
   theo phân phối siêu bội, và đổi gấp sáu lần theo cách lấy mẫu.
5. **Thu hẹp danh mục không chuyển được giữa hai quần thể**: cùng blaHERA, một nơi phải bỏ khỏi ceftriaxone, nơi kia khỏi ampicillin.
6. **Giá của chỗ vênh chính sách trung gian** khi danh mục soát ở một cohort rồi áp sang cohort kia: 0,61 lên 1,65 phần trăm.
7. **Mô hình đồ thị không thêm gì so với bảng tra**, đặt cạnh các bản thảo GNN cho kháng thuốc gần đây (Kmer-GNN của Zhang và cộng sự cho MIC của
   Salmonella, AMR-GNN, GNN-ARG). Đây là một kết quả âm trên một kiến trúc, chỉ đủ làm bằng chứng phụ.

## Khung mới cho một lần thử Q1

Tiêu đề kiểu: *Phần còn lại sau danh mục gene: mổ xẻ chỗ lệch kiểu gen và kiểu hình còn sót ở Salmonella không thương hàn trên hai cohort giám sát.*

Bốn khẳng định chính: bảng tra là trần; chỗ lệch còn lại **không** phải nhiễu đo mà vượt quá độ lặp lại của kháng sinh đồ và mang dấu vết bộ gen; ô báo
nhầm nằm trên kiểu gen chưa có tiền lệ nên không soát được; và các hệ quả vận hành (ghi chính sách trung gian, soát tại chỗ, báo cáo cặp nào không soát
được).

**Bỏ hẳn phép hậu kiểm khỏi vai trò sản phẩm.** Khái niệm "cặp sinh đôi cùng kiểu gen" vẫn dùng được như một **cách đo**, chỉ không được bán như một công
cụ kiểm soát chất lượng.

## Việc phải làm trước khi viết, xếp theo mức quan trọng

1. **Tra xem dữ liệu NARMS 2015 tới 2022 đã qua bước đo lại chỗ lệch chưa.** Câu trả lời đổi hẳn cách đọc mọi chỗ lệch còn lại.
2. **Soi đọc thô của chừng hai mươi bộ gen bị bỏ sót**: locus của gene bị thiếu là vắng hẳn với độ phủ bình thường ở phần còn lại (hợp với mất yếu tố di
   động), hay có mặt với độ phủ thấp (hợp với canh cấy lẫn hoặc lắp ráp rơi mất). Đây là thí nghiệm có giá trị nhất, vì nó biến khẳng định trung tâm từ
   suy luận thành bằng chứng. Dự án hiện chỉ có mã lắp ráp, đọc thô phải tải từ SRA.
3. **Một vòng tra y văn hẹp hơn** về khoảng cách MIC giữa các chủng cùng kiểu gen, để chắc rằng khẳng định số 1 chưa ai công bố.
4. Một cohort thứ ba vẫn có ích nhưng không còn là điều kiện sống còn, vì khung mới không dựa vào một sản phẩm phải được xác nhận ngoài.

**Đánh giá thẳng về cơ hội Q1: thấp hơn em nói hôm qua.** Không còn sản phẩm, bài trở thành một bài phân tích mà lõi mới là phần giải phẫu. Có bằng
chứng đọc thô cho cơ chế thì Q1 có cửa; không có thì là Q2.

## Nguồn đã đọc hoặc tra

- McDermott PF và cộng sự, 2016. Whole-Genome Sequencing for Detecting Antimicrobial Resistance in Nontyphoidal Salmonella. *Antimicrob Agents
  Chemother* 60:5515. https://pmc.ncbi.nlm.nih.gov/articles/PMC4997858/ (đọc toàn văn)
- Yee R, Dien Bard J, Simner PJ, 2021. The Genotype-to-Phenotype Dilemma: How Should Laboratories Approach Discordant Susceptibility Results?
  *J Clin Microbiol* 59:e00138-20. https://pmc.ncbi.nlm.nih.gov/articles/PMC8316082/ (đọc phần nguyên nhân và quy trình)
- Neuert S và cộng sự, 2018. Prediction of Phenotypic Antimicrobial Resistance Profiles From Whole Genome Sequences of Non-typhoidal Salmonella
  enterica. *Front Microbiol* 9:592. https://www.ncbi.nlm.nih.gov/pmc/articles/PMC5880904/ (mới đọc tóm tắt)
- Doyle RM và cộng sự, 2020. Discordant bioinformatic predictions of antimicrobial resistance from whole-genome sequencing data of bacterial isolates:
  an inter-laboratory study. *Microb Genom*. https://www.ncbi.nlm.nih.gov/pmc/articles/PMC7067211/ (mới đọc tóm tắt)
- Variation in Antimicrobial Resistance in Sporadic and Outbreak-related Salmonella enterica Serovar Typhimurium. *Emerg Infect Dis* 15(1), 2009.
  https://wwwnc.cdc.gov/eid/article/15/1/08-0853_article (mới đọc tóm tắt)
- Biased sampling driven by bacterial population structure confounds machine learning prediction of antimicrobial resistance, 2025.
  https://www.ncbi.nlm.nih.gov/pmc/articles/PMC12707637/ (mới đọc tóm tắt)
- Các nghiên cứu về độ lặp lại của vi pha loãng trong canh thang, ví dụ https://pmc.ncbi.nlm.nih.gov/articles/PMC10729754 (mới đọc tóm tắt)
- Northcutt C, Jiang L, Chuang I. Confident Learning: Estimating Uncertainty in Dataset Labels. https://arxiv.org/pdf/1911.00068 (để định vị phép
  hậu kiểm so với các phương pháp tìm nhãn sai chung của học máy)
