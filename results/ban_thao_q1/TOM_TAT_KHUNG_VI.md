# Tóm tắt khung bản thảo Q1 (cập nhật 13/12/2026 giờ thật, sau khi chấm đêm thứ sáu mươi)

Bản đầy đủ bằng tiếng Anh: `KHUNG_BAN_THAO_EN.md` (khung và bảng khẳng định C1 tới C48), `PHUONG_PHAP_EN.md` (Phương pháp), `KET_QUA_EN.md`
(Kết quả), `BAN_LUAN_EN.md` (Mở đầu, Bàn luận, Giới hạn, tài liệu), `HINH_BANG_EN.md` (chú thích ba hình và Bảng 2), hình `hinh_1.png` tới
`hinh_3.png` kèm bảng số liệu.

## Đánh giá mới nhất, sau đêm thứ sáu mươi (chấm xong 13/12/2026, đọc trước tiên)

**Phép đọc thô mức protein đã chấm, và nó dạy một bài học về chính cách em hiệu chuẩn.** Hai trên bốn dự đoán **trượt** (GU2, GU3). Nguyên
nhân không phải sinh học: trong 32 đối chứng âm trống gene, số bộ **sạch** là **0 trên 32**, vì bốn họ `blaCSR`, `tetA`, `tmexD`, `floR` kêu
ở gần như mọi bộ gen. Em đã khoá ngưỡng dựa trên **600.000 đọc ngẫu nhiên** — nền sai, vì chuỗi ngẫu nhiên không mang họ hàng nội tại của
Salmonella. Trừ nền của từng họ (hậu nghiệm) thì chỉ **5 trên 73** ô vượt, và vượt 1,06 tới 1,20 lần.

**Luận điểm trung tâm vẫn đứng, và còn chắc thêm một bậc** (gene vắng không phải vì phép k-mer mù với biến thể xa), nhưng **qua một con số
hậu nghiệm**, và em **không** áp quy tắc đọc đã chốt trước cho GU3 vì đối chứng âm bác nó. Phép đo **có** nhạy thật: 18 trên 19 bộ gen kháng
đúng được tìm thấy **đủ** mọi họ trong phạm vi mà bản lắp ráp gọi.

## Đánh giá sau đêm thứ sáu mươi ba

**Con số giới hạn quy mô của bài nay có khoảng tin, và nó làm bài yếu đi.** Đêm 63 bootstrap phần đóng góp 2 tới 3 phần trăm: theo bản ghi là
0,6 tới 3,8 phần trăm (biên trên dưới ngưỡng 0,06 em chốt trước), nhưng theo **dự án** là **âm 0,2 tới 5,4 phần trăm, chứa cả không**. Quy tắc
đọc chốt trước buộc bài báo khoảng ấy cạnh con số điểm. Nên câu của bài bây giờ là: ước lượng 2 tới 3 phần trăm, biên trên quanh 5 phần trăm,
và dữ liệu công khai **không** loại trừ được phần đóng góp bằng không khi đã tôn trọng cấu trúc dự án. Lợi: bài nay chặn được **cả hai đầu**,
nên không ai đọc nó thành "lỗi xuất xứ giải thích phần lớn phần dư".

**Và kiểm toán lần mười hai tìm thêm mười bốn vấn đề, mười một do chính lần sửa của đêm trước sinh ra** (`SOAT_LAN_12_VI.md`). Nặng nhất: em
công bố "GS4 là lỗi mã **duy nhất** đổi kết quả một dự đoán" — sai, có **hai** (GC1 cũng đổi từ trượt thành đạt). Em chép câu ấy từ báo cáo
kiểm toán lần mười một mà không kiểm console. Bài học đã ghi: con số mới trong lời sửa phải truy về console ngay lúc sửa.

## Đánh giá sau đêm thứ sáu mươi hai

**Chỗ yếu nhất của bài đã được bịt một nửa.** Kiểm toán độc lập **toàn** bản thảo (lần mười một, `SOAT_LAN_11_VI.md`) chỉ ra rằng cả lập luận
"chủng khác" ở cohort nội bộ đứng trên 16 bộ gen, 15 trong đó cùng một lô hồi cứu, nên **một** sự cố ở **một** phòng gửi mẫu có thể giải thích
hết. Đêm 62 trả lời: phân tầng theo vùng gửi mẫu, hiệu ứng thời kỳ vẫn 3,41 (p 0,0012), độ lớn **đồng nhất** giữa các vùng (Breslow Day p
0,0774), và ô bỏ sót thời kỳ sớm nằm ở **sáu vùng khác nhau**. Nên một phòng duy nhất không giải thích hết. Nhưng vùng gom nhiều phòng, nên
bài **không** được nói đã loại trừ sai sót phòng thí nghiệm, và dữ liệu không có mã phòng hay mã lượt giải trình tự.

**Và một chỗ yếu nữa nay được bài tự nhận.** Phép thử mất plasmid của bài (đợt FS) chỉ đo độ phủ gene ở bộ gen gọi **đúng**, nên nó chặn được
mất **dần** hoặc mất **một phần**, mà không chặn được mất **hoàn toàn** — vì mất hoàn toàn không để lại dấu độ phủ nào, đúng dạng các ô bỏ sót
thể hiện. Câu ấy nay nằm ở phần Giới hạn.

**Hai con số chính nay có phép phân tầng đi kèm.** Dữ liệu công khai: liên hệ còn trong lòng dự án (Mantel Haenszel 1,75, p 0,009) nhưng độ lớn
**không** đồng nhất (Breslow Day p 0,0021, từ 0 tới 23), nên theo quy tắc đọc đã chốt trước, bài **không** được báo một con số gộp làm độ lớn,
và phải nói "vài sự cố trong vài dự án". Đó cũng là câu trả lời cho phản biện "liên hệ biến mất khi bỏ một dự án nữa".

**Mười sáu vấn đề của kiểm toán toàn bài đã sửa hết**, trong đó nặng nhất là một câu khoe sai: "hai ca còn lại là các bộ lệch đã nhận, tìm lại
được mà không ai bảo" — một trong hai là bản ghi PRJNA183848, dự án bài từ chối gọi là sự cố, và đã mở từ đêm 54. Cộng thêm: mẫu số 112 bị mô tả
sai, con số 9 và 12 bị gộp dù là hai luật đếm, và bài công bố "bốn lỗi mã" trong khi có **sáu** console lỗi, thiếu đúng cái lỗi duy nhất **đổi
kết quả một dự đoán** (GS4).

**Bản để nộp:** `BAN_THAO_GON_EN.md`, chính văn chừng **9.108 chữ** tới hết Giới hạn. Microbial Genomics không giới hạn cứng nên nộp được;
mSystems chừng 6.000 chữ, nên nhắm mSystems thì phải rút gọn thêm. Tóm tắt 243 chữ. Đường tính lại độc lập: **1.328 phép kiểm, `TAT CA KHOP`**.
Sổ dự đoán: 229 sai trên 732 phép thử thật.

## Đánh giá khả năng nộp Q1 sau đêm thứ năm mươi lăm (đọc sau, giữ nguyên như đã viết)

**Phần dữ liệu công khai nay đã được đo cỡ, và cỡ ấy nhỏ.** Từ đêm 51 tới 55 em mang phép kiểm bản ghi ra ngoài cả hai cohort. Kết quả:
liên hệ giữa bản ghi trái serovar và ô sai **có thật nhưng vừa phải** (22,2 so với 13,0 phần trăm, tỉ số tỉ lệ 1,71; dưới ngưỡng gấp đôi em
đặt trước nên tính là trượt), **còn đang xảy ra** (3,11 phần trăm ở 2021 và 2022), **dồn theo sự cố chứ không rải đều** (bỏ thêm một dự án
là liên hệ biến mất), và chiếm **khoảng 2 tới 3 phần trăm** số bản ghi công khai có ô sai.

**Và phép thử trung tâm cho kết quả ngược chiều em đoán.** Trên 575 ô phân biệt, bộ gen của bản ghi trái hợp kiểu hình của **chính nó** 478
lần, hợp hàng xóm 97 lần. Phần lớn bản ghi trái serovar là **nhãn sai vô hại**; phần bị đặt nhầm bộ gen là thiểu số, dày gấp 4,48 lần đối
chứng. Bài nay viết đúng như thế. Đây là điểm mà một người phản biện chắc chắn sẽ thử, và nếu bài nói ngược lại thì hỏng.

**Phép tìm gene của bài nay có kiểm từ bên ngoài**: khớp chú giải NDARO do BV-BRC chạy ở 3.666 trên 3.668 ô lớp trên 917 bộ gen; hai chỗ lệch
là một gene sul1 bị cắt đúng ở mép contig (đã đo, không phải suy đoán).

**Một phép kiểm toán độc lập trên chữ của bản thảo tìm ra hai mươi vấn đề** (`SOAT_LAN_9_VI.md`), trong đó ba chỗ quá lời thật sự: gọi tỉ số
chênh là "gấp bao nhiêu lần", gọi p bằng 0,43 là "phẳng", và "chênh ba mươi lần giữa các dự án" trong khi con số ấy cần một điều kiện cỡ dự
án chưa hề nói ra. Đã sửa hết và đã thêm phép tính lại độc lập cho chúng (nay 1.177 phép kiểm, `TAT CA KHOP`).

**Bản để nộp:** `BAN_THAO_GON_EN.md`, chính văn chừng **9.108 chữ** tới hết phần Giới hạn (đã dài thêm vì phần liệt kê mười ba dự đoán trượt và các đính chính sau hai lần kiểm toán). Microbial Genomics không giới hạn cứng nên nộp được ngay; mSystems giới hạn chừng 6.000 chữ, nên nếu nhắm mSystems thì chuyển danh sách dự đoán trượt xuống Text S4 và giữ một câu tóm tắt. Tóm tắt 250 chữ kể cả tiêu mục; sáu hình và ba bảng; phần chi tiết của
các đợt dữ liệu công khai đã nằm ở **Text S4**.

**Còn thiếu, chỉ người làm chủ dự án làm được:** (1) **xác nhận phòng thí nghiệm** (bạn đã nói không muốn gửi thư hỏi, nên chỗ này vẫn trống
và bài phải tự nói là trống); (2) tên tác giả, đơn vị, nguồn tài trợ, người phản biện đề xuất; (3) đưa mã và tệp lên kho công khai; (4) nếu
muốn, cho phép cài SISTR để định serovar theo chuẩn thay cho MLST. Không có (1), Microbial Genomics hoặc mSystems vẫn là đích hợp lý; với (1)
thì bài đủ sức thử JAC hoặc AAC.

## Bài này nói gì, trong một đoạn

Danh mục gene đoán đúng kiểu hình kháng thuốc của Salmonella chừng 99 phần trăm, và một phần trăm còn lại thường bị xếp vào "nhiễu" hoặc "cơ chế chưa
biết". Bài cho thấy bảng tra gene là trần (mô hình đồ thị không thêm gì), và phần còn lại **không phải nhiễu đo**: hai bộ gen cùng kiểu gen mà lệch nhãn
thì cách nhau từ hai lần nhân đôi MIC trở lên ở 99,93 phần trăm số cặp, trong khi nhiễu ±1 bậc chỉ sinh ra 2,6 tới 17,6 phần trăm; còn nhiễu một bậc
thật thì nằm gọn trong dải trung gian mà giám sát vứt đi. Các ca bị bỏ sót dồn vào bộ gen không mang gene kháng nào, nhiều khi ở nhiều lớp thuốc cùng
lúc, và **đọc thô cho thấy gene của lớp thuốc vắng trong chính DNA đã giải trình tự** ở 34 trên 38 ô nội bộ và 21 trên 21 ô ngoài, không phải do tin sinh
học đánh rơi. Điều ấy khớp với quy trình NARMS: phòng thí nghiệm bang giải trình tự một canh cấy, còn CDC đo kháng sinh đồ trên một canh cấy khác được gửi
tới.

## Đã chắc

- Bảng tra là trần (C1). Sai số 0,61 phần trăm, khớp y văn (C2).
- Chỗ lệch vượt quá độ lặp lại của kháng sinh đồ (C3), có mô hình nhiễu đi kèm.
- Nhiễu một bậc nằm ở dải trung gian (C4). Nhãn là ngưỡng trên MIC (C5).
- 16 trên 21 bộ gen bị bỏ sót nội bộ không mang allele nào (C7).
- **Gene vắng trong đọc thô ở cả hai cohort (C8, mới).** 34 trên 38 ô nội bộ, 21 trên 21 ô ngoài; 0 trên 16 và 0 trên 11 bộ gen không mang allele có
  bất kỳ gene nào của bốn lớp; không có vết; độ phủ bình thường; đối chứng dương 10 trên 10 và 9 trên 9; mọi gene bản lắp ráp gọi đều có trong đọc thô.
  Bốn ô nội bộ có gene là blaCARB-2 với AUG, tức lỗ hổng danh mục.
- Bị bỏ sót ở nhiều lớp cùng lúc (C14, mô tả): 9 trên 17 bộ gen nội bộ và 5 trên 11 bộ gen ngoài ở từ hai lớp trở lên, nhiều nhất bảy thuốc bốn lớp.
- Ô báo nhầm nằm trên kiểu gen chưa có tiền lệ (C10). Khả năng soát danh mục theo độ hiếm (C11). Thu hẹp không chuyển được (C12). Giá của chỗ vênh chính
  sách trung gian (C13).

## Đã yếu đi đêm nay

- **Dấu vết "ngắn hơn sinh đôi" (C6) không lặp lại khi gộp ở cohort ngoài** (đợt FK: trung vị âm 350 bp, p 0,26). Chỉ nhóm bị bỏ sót **không mang
  allele nào** là ngắn hơn, ở cả hai cohort (nội bộ âm 11,5 kb, p 0,019; ngoài âm 56 kb, p 0,005), nhưng phép tách ấy không được chốt trước, nên trong
  bài nó chỉ được trình bày như một quan sát khám phá cần một cohort thứ ba để xác nhận.

## Đêm 43 và 44: hai kiểu lỗi bản ghi (C32)

- Quét cả dự án FDA (1.730 lượt định được MLST) tìm lại phép xoay; phần còn lại chỉ là mô tả vì phủ MLST dưới ngưỡng đã chốt.
- Sáu cặp gần nhau đổi serovar cho nhau (hậu nghiệm), nhưng gene khớp kháng sinh đồ của chính bản ghi (10 trên 12 lần so): chỉ nhãn bị tráo.
- Chỉ kiểu lỗi bộ gen lệch khỏi chủng (bộ xoay) sinh ô sai; phép so serovar bắt cả hai kiểu.

## Đêm 42: phép xoay được xác nhận và được giới hạn (C29, C31)

- Đọc thô mang đúng bộ gen bị xoay (độ khớp LT2 0,20 ở bộ gen IIIa, 0,74 ở bộ gen Heidelberg).
- Kháng sinh đồ đi theo phép xoay: bản ghi kế tiếp kháng đúng sáu thuốc mà gene của bộ gen ở lượt trước giải thích (9 trên 9 ô).
- Nhưng 22 bản ghi lệch khác không khớp lượt chạy liền kề hơn cơ hội (6 so với 4,42): phép xoay là sự cố riêng.

## Đêm 41: mười ba lượt chạy bị xoay một vị trí (C29, C30)

- Mô hình trượt một vị trí đoán đúng trước bộ gen của hai bản ghi chưa từng mở (cả hai là Enteritidis, mỗi dự đoán chừng 5 phần trăm cơ hội).
- Hậu nghiệm: 13 lượt giải trình tự liền nhau của một lô FDA CVM năm 2012 có bộ gen khớp serovar ghi của lượt kế tiếp ở 13 trên 13, lượt cuối vòng về
  lượt đầu (Bảng 3). Cơ sở dữ liệu giữ đúng liên kết; dữ liệu công khai không cho biết đọc lệch hay bảng metadata lệch; chưa có xác nhận phòng thí nghiệm.
- MLST đồng ý với phép gọi k-mer (10 trên 10, 14 trên 14, so với 4 trên 2.377). Bộ gen "không phải Salmonella" là phân loài IIIa (arizonae).
- Cặp "tráo" của đêm 40 là một phần của phép xoay này.

## Đêm 40: bản ghi lệch serovar (C28)

- Bản ghi có bộ gen trái serovar của chính nó dày gấp bảy ở bộ gen có ô sai (5 trên 83 so với 21 trên 2.435); phép mù vẫn đạt.
- Một cặp bản ghi đứng cạnh nhau có vẻ đã bị tráo bộ gen, sinh hai ô bỏ sót và hai ô báo nhầm (hậu nghiệm, suy từ bộ gen và bản ghi, chưa có xác nhận phòng thí nghiệm); cặp này nằm trong một khối bản ghi năm 2012 có vẻ trượt nhau một vị trí.
- Bộ gen nhóm A nội bộ đều là Typhimurium.

## Đêm 38 và 39: lưu trữ và dòng (C26, C27)

- Ở cohort ngoài, đo trên 200.000 k-mer nhiễm sắc thể, 8 trên 11 bộ gen kháng trống allele nằm giữa chủng nhạy (thay kết quả MLST mỏng).
- Bộ gen gọi đúng của lô hồi cứu không mang plasmid dưới mức một bản sao (0 trên 59, so với 8 trên 61): không có dấu mất plasmid khi lưu trữ.
- Một bản ghi Saintpaul kháng có bộ gen là một Enteritidis nhạy (hậu nghiệm).

## Đêm 37: tỉ lệ nền và DNA lạ (C24, C25)

- Trong 190 ô gọi kháng đúng bốc ngẫu nhiên, không ô nào có gene ở mức vết (10 ô ở mức một phần), nên mức vết là dấu riêng của báo nhầm.
- Ba bộ gen báo nhầm ở mức dưới một bản sao và bộ gen Kentucky blaVIM không có đọc lạ quá mức đối chứng: chưa thấy dấu nhiễm loài khác, nhưng phép kiểm công cụ FR3 trượt nên chưa loại trừ được.
- Hình 2 nay có thêm 209 ô gọi đúng.

## Đêm 36: soát độc lập

- Một agent riêng đối chiếu mọi con số của năm tệp bản thảo với tệp nguồn và tìm ra chừng hai mươi chỗ sai hoặc nói quá (chi tiết ở
  `results/doc_tho_20261224/SUMMARY_VI.md`). Em đã kiểm lại và sửa hết; nặng nhất là con số ROC 0,481 bị gán nhầm cho GCN và phép thử mẫu đứng cạnh
  bị dẫn bằng p 0,0002 thay vì 2 trên 14, p 0,021.
- Thêm Bảng 1, Hình 3 dùng cùng định nghĩa cho hai cohort, giới hạn phát hiện vết, và bảng phụ lục các lượt đọc.
- **Đọc thô mọi ô sai còn lại (C22, C23, Hình 4):** 74 trên 86 ô bỏ sót đã soi vắng mọi gene đã biết của lớp thuốc; 66 trên 77 ô báo nhầm có gene ở
  độ phủ một bản sao; 7 trong 11 ô báo nhầm nội bộ là plasmid ở một phần quần thể mà pipeline của NARMS bỏ qua; một ca đánh rơi blaVIM ở cohort ngoài.

## Đêm 35 thêm gì

- Bằng chứng cơ chế cũ (dòng, lô hồi cứu, chuỗi số mẫu, mẫu đứng cạnh, ô kháng mạnh) vào khung thành C15 tới C20.
- Cohort ngoài (C21): nhóm bất thường thuộc dòng chủng nhạy ở chỗ MLST phân biệt được (mỏng); chuyện lô không tách được khỏi tuổi của chủng.

## Đã xong đêm 34

- Soi đọc thô 50 bộ gen nội bộ (đợt FG, FH, FJ) và 34 bộ gen ngoài (đợt FL): 20 dự đoán của đêm, 7 sai, chi tiết ở
  `results/doc_tho_20261222/SUMMARY_VI.md`.

## Còn thiếu cho Q1

Việc chỉ người làm chủ dự án làm được:

1. **Tải cột "Is Lost Resistance On Retest"**: bản CC0 trên Dryad (doi:10.5061/dryad.vx0k6djzn, tệp `narms_metadata_2022.csv`, 2,5 MB) cần đăng
   nhập Dryad miễn phí; đặt tệp vào `data/narms_now_cho_tai/` rồi chạy `code/gr1_era/ghep_mat_khang_do_lai.py`. Đây là phép kiểm độc lập mạnh nhất
   còn thiếu: nếu các bộ gen nhóm A trùng với chủng CDC ghi "mất kháng khi đo lại" thì khẳng định trung tâm có xác nhận từ chính phòng thí nghiệm.
2. **Thông tin tác giả, đơn vị, nguồn tài trợ, xung đột lợi ích**, và chọn tạp chí (đề xuất theo thứ tự: Microbial Genomics, JAC, mSystems, AAC).
3. **Hỏi người giữ cohort NARMS** về lô 2015 tới 2016: chủng được hồi sinh từ tủ đông theo thứ tự nào, ở đâu (danh sách hỏi sẵn ở
   `results/gr1_catalog_20261208/hoi_lab_bo_gen.csv`).

Việc em làm tiếp được:

4. Đọc lại toàn bộ bản nháp một lượt như người phản biện; cân nhắc rút gọn phần Kết quả cho vừa giới hạn chữ của tạp chí đã chọn.
5. Hỏi nguồn gốc các đọc blaVIM của bộ gen Kentucky 192955.369 (plasmid nhiều bản sao hay nhiễm mẫu) nếu muốn nói chắc về ca đánh rơi.
7. Đối chiếu phép soi đọc thô tự viết với một công cụ chuẩn (ví dụ KMA với ResFinder) trên vài chục bộ gen; cần cho phép tải và chạy công cụ ấy.
8. Đọc `PHAN_BIEN_DU_KIEN_VI.md` (mười hai câu phản biện dự kiến) trước khi chọn tạp chí.
6. Một cohort có độ phân giải dòng mịn hơn MLST (ví dụ cụm SNP của NCBI Pathogen Detection) nếu muốn củng cố phép thử dòng ở cohort ngoài.
