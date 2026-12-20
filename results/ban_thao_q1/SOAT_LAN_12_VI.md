# Soát lần mười hai: kiểm toán chính các chỗ em vừa sửa (12/12/2026, ngay sau lần mười một)

Lần mười một tìm mười sáu vấn đề và em sửa hết. Nhưng đêm 57 đã dạy: **lần sửa tự nó sinh lỗi mới**. Nên em cho một agent độc lập thứ hai đọc
**riêng các đoạn vừa sửa**, với câu hỏi duy nhất: bản sửa có đúng không, và nó có làm hai bản (gọn và đầy đủ) chỏi nhau không.

**Mười bốn vấn đề nữa.** Mười một trong số đó do chính lần sửa sinh ra. Em đã kiểm từng cái bằng console trước khi sửa lại.

## Hai lỗi nặng: em công bố sai số lỗi đã đổi kết quả dự đoán

**1.** Em viết "GS4 là lỗi **duy nhất** đổi kết quả một dự đoán tiền đăng ký". **Sai: có hai.** Console lỗi của đợt GC
(`xoay_20261230/part_gc_console_LOI_doc_o_trong.txt`) kết thúc bằng `{'GC1': 'TRUOT', 'GC2': 'DAT'}`, còn bản đã sửa là
`{'GC1': 'DAT', 'GC2': 'DAT'}` — tức lỗi "đọc ô kiểu hình trống thành nhạy" cũng đổi GC1 từ trượt thành đạt. Em kiểm cả bốn lỗi còn lại:
GG và GL có kết quả y nguyên trước và sau, GN là log tải không có dự đoán nào. Vậy đúng **hai trên sáu** lỗi đổi kết quả, **cả hai đều từ
trượt thành đạt** — đó là chiều bất lợi nhất cho em, nên càng phải nói đúng. Đáng chú ý: chính agent của lần mười một cũng nói sai chỗ này,
và em chép theo mà không kiểm.

**13.** Và câu "sáu lỗi, giữ console lỗi bên cạnh bản đã sửa" không đúng cho cả sáu: trên đĩa có sáu **tệp** console lỗi nhưng chúng ứng với
**năm** lỗi (lỗi số thứ tự tràn của đợt GG chiếm hai tệp), còn lỗi "khóa bộ gen đọc thành số thực" **không** có console lỗi nào được giữ.
Đã sửa thành "giữ console lỗi bên cạnh bản đã sửa ở những chỗ lỗi ấy đã kịp sinh ra một console có chấm điểm".

## Lỗi do lần sửa sinh ra

| Mã | Chỗ sai | Đã sửa |
|---|---|---|
| 3 | Em thay "có trong gần như mọi bộ gen" bằng "52 tới 75 phần trăm". Nhưng đó là dải của **riêng adiA**. Sáu trong mười yếu tố ở mức **1,000** so với 0,953 tới 0,958. Lời cũ sai với một yếu tố, lời mới sai với **sáu** | "52 tới 100 phần trăm", nói rõ sáu yếu tố có ở mọi bộ gen kháng |
| 4 | Bản Bàn luận **đầy đủ** vẫn gắn phát hiện "trống gene" vào con số **mười hai** thay vì **chín** — tức lỗi A3 bị *dời* chứ không bị xóa; và hai bản Bàn luận nay nói khác nhau | Giới thiệu chín rõ ràng ở cả hai bản |
| 5 | Bản gọn gọi luật chín là "stricter" (chặt hơn), mà Kết quả cách đó ba đoạn lại nói "hai luật không lồng nhau" — đúng, vì luật chín cho 6 đối chứng còn luật mười hai cho 4. Và cả hai bản Bàn luận cùng Text S4 **mất** sàn "từ hai ô" | "một luật khác", nói rõ không lồng nhau, trả lại sàn hai ô |
| 6 | Danh sách "mười ba dự đoán trượt" nay thiếu GV3 (đồng nhất, trượt đêm 61) | Thành **mười bốn**, thêm GV3 vào Text S4 |
| 7 | "Across the **nine projects**" — nhưng một trong chín tầng là nhóm bản ghi BV-BRC **không xếp vào dự án nào** ("(trống)", 39 so với 72) | "chín tầng: tám BioProject và một nhóm không thuộc dự án nào" |
| 10 | Câu "ô bỏ sót nằm ở sáu vùng" bị kẹp giữa hai cụm "(preregistered, held)", nên người đọc Kết quả hiểu nó là phần của phát hiện mù — trong khi tiền đăng ký GX **khai rõ** là đợt AO đã in bảng ấy từ trước và mọi dự đoán về chuyện ấy **không phải phép thử** | Thêm thẳng vào câu ấy rằng nó không phải phép thử và vì sao |
| 11 | Bản **gọn** mất câu "bốn trong mười ba lượt", nên "ba trên bốn lượt" đọc thành ba trên bốn thay vì ba trên mười ba — đúng cái lỗi A7 vừa sửa | Trả lại "bốn lượt chúng em đọc, trong mười ba lượt của lô" |
| 12 | "590.16236, **cái đã nằm trong chín**" ngụ ý 590.17313 thì không — nhưng **cả hai** đều nằm trong chín | "Cả hai đều đã nằm trong chín" |
| 14 | Tóm tắt nộp là chỗ **duy nhất** đưa "4 trên 16 có hàng xóm khớp, so với 0,26" mà không kèm câu hai trong bốn đã biết trước khi viết dự đoán | Thêm "hai trong số đó đã thấy trước" |

## Lỗi cũ còn sót mà lần mười một chưa bắt

| Mã | Chỗ sai | Đã sửa |
|---|---|---|
| 2 | **Bảng khẳng định C37 vẫn giữ nguyên câu em vừa rút** ("recovered without being told"), và còn sai mã bản ghi: nó ghi 590.12690 trong khi bộ lệch thứ hai của C33 là **590.12692**, còn 590.12690 là bản ghi đầu chuỗi mà chính bài nói phép lệch **không** giải thích | Viết lại theo đúng console, bỏ câu "recovered blind" |
| 8 | Phương pháp bản đầy đủ còn con số kèm "200 trên 623 từ đêm thứ hai", không khớp bất kỳ mốc nào | "214 trên 662" |
| 9 | Bảng khẳng định còn một chỗ "716 phép thử thật" và một con trỏ tới `cap_noi_bo_20270107/verify_console.txt`, console **không in số phép kiểm nào** — đúng lỗi B9 vừa sửa ở Text S3 | Sửa cả hai |

## Những gì agent xác nhận là đúng

Tóm tắt **246 chữ** (sau các sửa đêm nay em rút còn **243**). 227 trên 720 khớp sổ; không còn 213/681, 227/716 hay 1.231 nào sót ngoài mục 9.
1.263 khớp console kiểm đã chạy lại. Câu "luật như đã viết chấm GS4 là đạt" đúng. Cả Kết quả và Bàn luận đều đặt câu cảnh báo không đồng nhất
**ngay cạnh** con số gộp 1,75, đúng quy tắc đọc của GV. Câu về sai sót phòng thí nghiệm của GX tuân đúng quy tắc đọc ở cả ba chỗ. Câu Giới hạn
mới về phép thử mất plasmid nhất quán với cách Kết quả mô tả đợt FS. Tiêu mục Kết quả đổi tên đã đồng bộ ở mọi tệp, không còn tham chiếu cũ.
Mọi con số của GX và của phần hậu nghiệm GX khớp console.

## Bài học

Hai lần liền, **lần sửa sinh ra nhiều lỗi hơn số lỗi nó sửa ở vài chỗ**. Cụ thể: sửa một câu ở bản gọn mà quên bản đầy đủ (mục 4, 5, 11), và
sửa chữ mà không kiểm lại con số đứng sau chữ ấy (mục 3). Từ nay: mỗi lần sửa phải grep **cả hai** bản cho cùng một cụm, và nếu lời sửa mang
một con số mới thì con số ấy phải lấy từ console ngay trong lần sửa, không lấy từ báo cáo kiểm toán.

## Thêm sau soát: danh mục tài liệu (13/12/2026, giờ thật)

Danh mục tài liệu vẫn mang câu tự khai "còn phải chép danh sách tác giả đầy đủ của 2 và 4 và dải trang của 1 từ trang tạp chí". Em làm nốt.

Trang của nhà xuất bản **chặn** phép tải tự động: ASM (tài liệu 1 và 3) và Microbiology Society (tài liệu 4) đều trả HTTP 403; chỉ trang
Frontiers mở được và còn bị cắt giữa chừng, hiện "+3 more" ở chỗ danh sách tác giả. Nên em lấy qua **E-utilities của NCBI**, đúng giao diện
dự án vẫn dùng: tìm PubMed theo DOI đang có, rồi `efetch` bản ghi đầy đủ.

| | PMID | Tác giả | Chỗ bài cũ thiếu |
|---|---|---|---|
| 1 McDermott | 27381390 | 10 (đã đủ) | dải trang: **5515-20** |
| 2 Neuert | 29636749 | **12**, chép đủ | trước ghi "et al. (12 authors)" |
| 3 Yee | 33441396 | 3 (đã đủ) | thiếu DOI |
| 4 Doyle | 32048983 | **21**, chép đủ | trước ghi "et al." |

Cả bốn DOI khớp đúng DOI bài đang ghi: em tìm PubMed **bằng chính DOI ấy** và lấy lại đúng bản ghi, nên đó là một phép kiểm hai chiều.

**Một lỗi em suýt viết vào bài.** Lần rút dữ liệu đầu tiên em lấy DOI bằng `.//ArticleId`, tức tìm khắp cây XML — và nó nhặt DOI từ **danh
mục tham khảo bên trong** mỗi bài, cho ra bốn DOI sai hoàn toàn (McDermott thành `10.1128/AEM.02873-15`, Neuert thành `10.1093/jac/dks496`).
Em bắt được vì chúng không khớp DOI đang có. Đã sửa thành chỉ đọc `./PubmedData/ArticleIdList` của chính bài. Đúng bài học của chính lần soát
này: con số lấy từ chỗ gần đúng cũng là con số sai.

**Hai tài liệu chưa từng được trích.** Soát xong em đếm dấu trích trong bản nộp: `[4]` và `[5]` có trong danh mục mà không xuất hiện ở đâu
trong bài. Nay tài liệu 5 (quy trình NARMS) được trích ở Phương pháp chỗ mô tả bảng thuốc, và tài liệu 4 (nghiên cứu liên phòng cho thấy cùng
một dữ liệu trình tự mà các phòng gọi kháng khác nhau) được trích ở Mở đầu — nó hợp chỗ ấy, vì nó nói đúng rằng một phần chỗ chênh không phải
tính chất của chủng.

Bài vẫn phải ghi: trang tạp chí chưa ai mở bằng trình duyệt, nên trước khi nộp người làm chủ dự án nên soát lại bốn mục ấy trên trang gốc.

## Thêm: đo thẳng câu "most reported numbers" của chính bài

Bài vẫn viết "an independent script recomputed **most** reported numbers". Chữ "most" ấy chưa bao giờ được đo. Em viết
`code/gr1_audit/soat_so_ban_thao.py` để đo: lấy từng con số trong **chính văn** bản nộp và tìm nó trong 1.239 tệp nguồn (mọi
`part_*_console.txt`, console kiểm, mọi `.csv` của vòng, sổ dự đoán, và mã của phép đo).

**Kết quả: 429 trên 429 con số, 100 phần trăm, truy được về một tệp máy viết hoặc một tham số trong mã.**

Hai chỗ lúc đầu không truy được, và cả hai là lỗi của **công cụ soát**, không phải của bài:

- `13.080` trong console đứng ngay sau dấu gạch chéo (`407/13.080`), mà biểu thức của em chặn chữ số đứng sau `/`.
- `800.000` là tham số trong mã viết kiểu Python `800_000`, nên dấu gạch dưới cắt đôi con số.

Em sửa công cụ đúng hai chỗ ấy (bỏ `_` trước khi quét nguồn, và cho phép chữ số đứng sau `/`), chứ **không** nới lỏng hơn: lần thử nới hẳn
biểu thức làm kho giá trị phồng từ 151.030 lên 2.252.656, tức phép thử gần như luôn khớp và chẳng chứng minh gì. Bản đang dùng cho 159.006
giá trị.

**Và phải nói đúng phạm vi.** Phép này chứng minh **xuất xứ**: mỗi con số đến từ đâu. Nó **không** chứng minh con số ấy được gắn vào đúng
luận điểm — mà đó mới chính là chỗ mười hai lần soát tìm ra lỗi (mẫu số 112, "tìm lại được mà không ai bảo", "52 tới 75 phần trăm"). Câu em
viết vào Phương pháp nói rõ sự khác nhau ấy.

Một chuyện nhỏ nhưng buồn cười: thêm câu "429 con số" vào bài thì chính con số 429 cũng được đếm, nên lần chạy đầu ra 429 trong khi câu viết
428. Đã chỉnh cho đứng yên.
