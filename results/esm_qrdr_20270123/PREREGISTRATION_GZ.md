# Tiền đăng ký đợt GZ: biểu diễn ESM-2 theo từng SNP cho kháng quinolone

Giờ máy khi viết tệp này: **22:55 ngày 13/12/2026** (giờ thật, đã chạy `date`). Dữ liệu đã mở trước khi
viết: toàn bộ phần **điều tra số đơn vị** bên dưới. Phần **chưa mở**: mọi con số của mô hình ESM-2, mọi
khoảng cách 3D, mọi kết quả so với mốc. Các dự đoán chỉ nói về phần chưa mở.

Đợt này kiểm ý tưởng của thầy: mã hoá mỗi SNP bằng vector ESM-2 của protein đột biến dựng từ chủng gốc,
rồi tăng cường biểu diễn tại vị trí đột biến bằng cửa sổ chuỗi, bằng attention, hoặc bằng lân cận 3D.

## 0. Khai trước: việc đã mở, và hai lỗi dữ liệu tìm thấy khi mở

**(a) Lỗi của bộ trích QRDR cũ, đã xác nhận.** `code/seqgraph_pipeline/qrdr_extract.py` đọc residue bằng
cách tìm chuỗi 8 residue ngay trước vị trí cần đọc. Cửa sổ neo của vị trí 87 là residue 79 tới 86, mà nó
**chứa vị trí 83**; cửa sổ neo của parC 84 là residue 76 tới 83, chứa **vị trí 80**. Nên một đột biến ở
vị trí trước làm mất vị trí sau. Đo trên bảng cũ: **119 trên 119** bộ gen đột biến `gyrA` 83 mất `gyrA_87`,
và **73 trên 73** bộ gen đột biến `parC` 80 mất `parC_84`, không một ngoại lệ. Hệ quả: `n_qd` của đợt AS
(đếm số đột biến QRDR) **đếm thiếu ở đúng nhóm mang hai đột biến**, và bảng `n_qd` của nó in `n_qd` từ 2
trở lên là **0 bộ gen**, trong khi gọi lại trên cả chiều dài protein cho **80 bộ gen mang hai đột biến
`gyrA`** cộng các tổ hợp `parC`. Đây là đính chính cho đợt AS, không phải kết quả của đợt GZ.

**(b) Hai nguồn bản ghi MIC lệch nhau đúng một bậc.** Bảng `raw_ast.json` có 1 tới 4 bản ghi CIP mỗi bộ
gen. Sau khi quy mọi giá trị về thang nhân đôi chuẩn (0,015 và 0,015625 là cùng một nồng độ ghi hai kiểu),
**874 trên 2.675** bộ gen có các bản ghi **không khớp**, và chỗ lệch gần như luôn đúng **một bậc pha
loãng**. Dữ liệu công khai không nói được đây là hai lần đo thật hay hai cách ghi của một lần đo. Mọi con
số MIC của đợt này dùng trung vị của các bản ghi đã chuẩn hoá, và phải báo kèm câu này.

## 1. Số đơn vị, đếm trước khi đặt dự đoán

Gọi SNP lại trên cả chiều dài bốn protein (gyrA 878, parC 752, gyrB 804, parE 630 axit amin) so với chủng
gốc LT2, trên 2.675 bộ gen cohort ngoài. Gọi được cả bốn protein: **2.641** bộ gen.

Hồ sơ thay thế ở vị trí QRDR kinh điển, gộp gyrA với parC (2.649 bộ gen gọi được cả hai):

| hồ sơ | n | serovar chính | phần serovar chính | CIP trung vị | log2 tăng so với WT cùng serovar |
|---|---:|---|---:|---:|---:|
| WT | 2.397 | Anatum | 0,14 | 0,0156 | mốc |
| D87Y | 101 | Infantis | 0,79 | 0,0625 | +2,0 Infantis, +4,0 Enteritidis |
| S83F+D87N+S80I | 34 | Kentucky | 1,00 | 24 | +10,6 |
| S83Y | 27 | Infantis | 1,00 | 0,25 | +4,0 |
| D87N | 22 | Enteritidis | 0,95 | 0,5 | +4,0 |
| S83F+D87Y+S80I | 22 | Kentucky | 1,00 | 16 | +10,0 |
| S83F+D87G+S80I | 22 | Kentucky | 1,00 | 8 | +9,0 |
| S83F | 15 | Saintpaul | 0,47 | 0,5 | +4,0 tới +9,0 |
| D87G | 7 | Enteritidis | 0,57 | 0,5 | +4,0 Enteritidis, +4,1 Infantis |

**Số thay thế riêng biệt ở vị trí QRDR: sáu** (S83F, S83Y, D87N, D87G, D87Y, S80I) cộng hai ca đơn lẻ
(parC E84K 1 bộ, gyrB S464F 1 bộ).

Liên hệ giữa hồ sơ thay thế và serovar: **Cramér V = 0,637** trên 252 bộ gen mang đột biến.

**Quy tắc rỗng, chốt ở đây.** Một dự đoán cần ít nhất **mười** đơn vị ở mỗi nhánh so sánh, và một phép
so sánh giữa các thay thế cần ít nhất **ba** thay thế riêng biệt trong cùng một serovar. Dưới mức đó thì
ghi là **"không phải phép thử"** và chỉ trình bày mô tả. Theo quy tắc này, đã khai trước khi chạy:

- Sáu bộ gen kháng NAL mà QRDR kiểu dại và không gene PMQR: **n = 6, không phải phép thử.**
- Tương phản trong Kentucky (ba thay thế ở vị trí 87 trên cùng nền S83F+S80I, n = 78): đủ đơn vị, **nhưng**
  đối chứng dòng vô tính chưa chạy được vì kho hồ sơ k-mer của đêm 40 không phủ các bộ gen ấy (0 trên 80
  có hồ sơ). Nên mọi con số của tương phản này **chỉ được đọc như mô tả** cho tới khi có hồ sơ dòng.
- Tương phản trong Infantis (D87Y so với S83Y): đã mở và **đã hỏng** — hai nhóm là **hai dòng vô tính
  khác nhau**, khoảng cách k-mer giữa nhóm gấp 2,18 lần trong nhóm, hoán vị nhãn 2.000 lần cho p = 0,0005.
  Chênh lệch 2 bậc MIC giữa chúng **không được quy cho thay thế**.

## 2. Việc y văn đã trả lời, nên không đặt dự đoán vào đó

- **Attention của mô hình ngôn ngữ protein khôi phục tiếp xúc 3D là chuyện đã công bố** (Rao và cộng sự,
  ICLR 2021), và **ESM-2 có sẵn API** cho nó: `model.predict_contacts(tokens)` hoặc
  `model(tokens, return_contacts=True)` (README của gói `esm`). Nên ý "chọn N axit amin có điểm attention
  cao nhất với vị trí đột biến" **không phải phương pháp mới**; nó là tính năng có sẵn. Đợt này dùng nó
  như một nhánh, không trình bày nó như đóng góp.
- **Chưa tìm thấy** công trình nào dùng embedding mô hình ngôn ngữ protein cho đột biến điểm QRDR để dự
  đoán MIC quinolone ở *Salmonella* hay Enterobacteriaceae. Hai tra cứu đã chạy, không ra kết quả trực tiếp.
- `parC` **T57S là đa hình thường gặp đã biết**, 84 trên 182 chủng trong một nghiên cứu 2004 (AAC
  48:4012), nên nó là chứng kiến chứ không phải yếu tố kháng.

## 3. Thiết kế

**Dựng protein đột biến đúng như thầy mô tả.** Lấy protein chủng gốc LT2, thay từng axit amin tại vị trí
SNP bằng residue của chủng đang xét, nên protein mới dài **đúng bằng** protein gốc. Đưa qua ESM-2
`esm2_t6_8M_UR50D` (**320 chiều**, đúng con số thầy nêu) lấy biểu diễn từng residue.

**Năm cách đọc ra vector, bốn mốc so sánh.**

| mã | cách đọc | theo ý thầy |
|---|---|---|
| V1 | α · trung bình residue không đột biến + (1−α) · trung bình residue đột biến | mục 3.1 |
| V2 | mỗi SNP: α · attention có trọng số trên residue không đột biến + (1−α) · vector tại residue đột biến | mục 3.2 |
| V3 | trung bình trên cửa sổ ±N residue quanh SNP, N thuộc {4, 6, 8, 12, 16} | cửa sổ N |
| V4 | N residue có attention cao nhất với vị trí đột biến | top-N attention |
| V5 | N residue gần nhất trong không gian 3D với vị trí đột biến | ý AlphaFold |

| mã | mốc so sánh |
|---|---|
| B1 | luật đếm của đợt AS (0 yếu tố nhạy, 1 trung gian, từ 2 kháng) — **thực hành chuẩn, chạy trước** |
| B2 | one-hot của hồ sơ thay thế |
| B3 | điểm BLOSUM62 của chính phép thay thế |
| B4 | hiệu các tính chất lý hoá của residue (kỵ nước, thể tích, điện tích) |

Đích: `log2` MIC ciprofloxacin đã chuẩn hoá về thang nhân đôi. Đánh giá bằng **bỏ một serovar** và bằng
**bỏ một thay thế** (huấn luyện không thấy thay thế đó bao giờ). α quét {0,0; 0,3; 0,5; 0,7; 1,0}.

**Lý lẽ buộc phải viết ra, vì nó giới hạn mọi kết luận.** Dưới cách dựng của thầy, protein đột biến là
hàm tất định của **hồ sơ thay thế**, nên hai bộ gen cùng hồ sơ có vector ESM-2 **giống hệt nhau**. Vì thế
trong phân phối đã thấy, ESM-2 **không thể** mang nhiều thông tin hơn B2 (one-hot). Chỗ duy nhất nó có
thể hơn là **tổng quát hoá sang thay thế chưa từng thấy**. Đó là lý do phép đánh giá chính phải là bỏ một
thay thế, và là lý do B3 và B4 là mốc quan trọng nhất: chúng cũng tổng quát hoá được sang thay thế mới mà
không cần mô hình ngôn ngữ.

## 4. Dự đoán

| mã | dự đoán | tin |
|---|---|---|
| GZ1 | Trong phân phối đã thấy (bỏ một serovar), V1 tới V5 **không** vượt B2 quá 0,10 bậc RMSE log2 | 85 |
| GZ2 | Bỏ một thay thế: **không** cách nào trong V1 tới V5 hơn B3 quá 0,25 bậc RMSE log2 | 65 |
| GZ3 | Độ rộng cửa sổ N trong V3 đổi RMSE **dưới 0,15 bậc** giữa N nhỏ nhất và lớn nhất | 70 |
| GZ4 | V5 (lân cận 3D) **không** hơn V4 (lân cận attention) quá 0,10 bậc RMSE | 60 |
| GZ5 | Trong 2.641 bộ gen, từ 80 phần trăm số thay thế ngoài QRDR nằm cách túi gắn thuốc **từ 15 Å** | 70 |
| GZ6 | Các thay thế `parC` của sáu bộ gen chưa giải thích được (T57S, S395N, A469S, T620A, H747P) cũng có ở bộ gen **nhạy** NAL với số lượng **gấp ít nhất mười lần** | 90 |
| GZ7 | Không mốc nào và không cách đọc nào đạt RMSE dưới **1,0 bậc** log2 khi bỏ một thay thế | 60 |

## 5. Quy tắc đọc, chốt trước

- GZ1 đạt nghĩa là **phần học biểu diễn không thêm gì trong phân phối**, đúng như lý lẽ ở mục 3 đã nói
  trước; đạt thì **không** được trình bày như phát hiện, vì nó suy được từ cách dựng.
- GZ2 **trượt** (tức ESM-2 hơn BLOSUM62 từ 0,25 bậc) là kết quả **dương** duy nhất đáng viết của đợt này.
  Nếu GZ2 đạt thì câu phải viết là: với bài toán này, một ma trận thay thế cổ điển làm được việc của mô
  hình ngôn ngữ protein, và ý tưởng chỉ nên giữ nếu có bộ dữ liệu nhiều thay thế hơn.
- GZ5 và GZ6 đạt nghĩa là các thay thế ngoài QRDR là **chứng kiến**, và khi ấy **không** được viết rằng
  cấu trúc 3D chỉ ra cơ chế mới; chỉ được viết là nó loại thêm một cách đọc.
- Dù kết quả thế nào cũng phải báo: sáu thay thế là **quá ít**, Cramér V 0,637 nghĩa là thay thế và dòng
  **không tách rời được**, và tương phản Infantis đã chứng minh một tương phản như vậy có thể hoàn toàn
  là chuyện dòng. Không được viết bất kỳ câu nào hàm ý đợt này kiểm được ý tưởng của thầy một cách đầy đủ.
- Không được viết rằng đợt này giải thích sáu bộ gen kháng NAL chưa rõ nguyên nhân: n = 6, đã khai là
  không phải phép thử.

## 6. Phải báo dù kết quả thế nào

Số bộ gen mỗi nhánh; α và N được chọn thế nào và chọn trên tập nào; RMSE của cả bốn mốc cạnh năm cách đọc;
biên độ qua các lần bỏ serovar; và hai lỗi dữ liệu ở mục 0.
