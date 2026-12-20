# Soát lần mười một: kiểm toán độc lập TOÀN bản thảo (12/12/2026)

Hai lần trước chỉ soi các phần mới thêm. Lần này em cho một agent độc lập đọc **cả** `BAN_THAO_GON_EN.md`, cộng Text S4, bảng khẳng định và
mọi console nguồn, với câu hỏi riêng: *phần cũ nay có chỏi phần mới không*. Agent chỉ báo, không sửa gì.

Agent xác nhận phần lớn số trong bài khớp nguồn chính xác (Bảng 1, sáu hình kèm tệp số liệu, 99,93 / 0,14 / 0,40 phần trăm, 74 trên 86,
34 trên 38, 19 trên 27, 15 trên 416 so với 1 trên 751, 0 trên 59 so với 8 trên 61, 5 trên 83 so với 21 trên 2.435, 13 trên 13, 24.002 /
14.933 / 2,85 phần trăm, 478 / 97 / 3.133 / 142, 3.666 trên 3.668, 2,17 / 1,78 / 38,7 / 11,7, 17 trên 76 so với 13 trên 253, 289 cặp ở
ngưỡng Bonferroni 1,73e-4, MIC của N39849, 380 trên 380). **Mười sáu vấn đề** còn lại, em đã tự kiểm từng cái trước khi sửa.

## Nặng nhất: câu "tìm lại được mà không ai bảo" là sai (A1)

Bài viết, ở Kết quả và nhắc lại ở Text S4: *"leaves 2 of 112 against 2 of 550 … and the two are the offsets identified above, recovered
without being told."*

Em kiểm `results/ung_vien_moi_20270113/part_hop_gan_chat_luong_console.txt` dòng 38: hai ca ấy là **590.16236** và **590.17313**.

- `590.17313` đúng là bộ lệch đã nhận ở đợt GH.
- `590.16236` **không** phải. Nó là bản ghi của **PRJNA183848**, dự án mà chính bài từ chối gọi là sự cố vì mọi dự đoán tiền đăng ký về nó
  đều trượt. Và nó đã nằm trong **chín** ứng viên của đêm 54 từ trước (`part_go_hau_nghiem_console.txt` dòng 31, ghi rõ
  `du an co su co: False`), nên "không ai bảo" cũng sai: em đã mở nó rồi.

Đây đúng là chỗ em phải tự bắt mà không bắt được: một câu khoe "phép thử mù tìm lại đúng thứ đã biết", mà một nửa là bản ghi của dự án bài
vừa mới nói là chưa đủ bằng chứng. Đã sửa thành câu nói thẳng danh tính cả hai và nói rõ **không** ca nào được tìm mù.

## Hai lỗi đếm cùng chỗ ấy (A2, A3)

- **A2.** Chính văn viết *"the 112 discordant records with at least two discriminating cells"*. Sai: console định nghĩa 112 là bản ghi trái
  có **ít nhất một** ô phân biệt; sàn "từ hai ô" chỉ áp cho con số **9**, còn con số **12** không có sàn nào. Text S4 viết đúng từ đầu.
  Lỗi này làm bước sàng em khuyến nghị trông chọn lọc hơn thực tế.
- **A3.** Bàn luận gộp hai định nghĩa: *"12 fit one neighbour on all of them … but seven of the nine strongest cases"*. Chín **không** phải
  tập con mạnh nhất của mười hai; hai luật đếm khác nhau. Chính console đã cảnh báo sẵn: *"Hai dinh nghia khac nhau va phai goi dung ten"* —
  em viết câu cảnh báo ấy rồi vẫn vi phạm nó ở bản tiếng Anh.

Đã sửa cả hai, và nói rõ hai con số không lồng nhau.

## Nói quá (A4, A5, A6, A7, B5, B7, B8)

| Mã | Chỗ sai | Đã sửa thành |
|---|---|---|
| A4 | Tóm tắt: *"best explained by sequenced cultures differing"*; Importance: *"sequenced genomes are often other strains"*. "Often" không đo ở đâu cả; Giới hạn thì tự rút lại | *"For part of missed resistance the sequenced culture differs"*; *"for some of those genomes the lineage and neighbour evidence points to a different strain"* |
| A5 | Tóm tắt viết như thể hàng xóm khớp là chuyện chung, trong khi là 4 trên 16 | Ghi thẳng 15 trên 16 cùng lô, 4 trên 16 có hàng xóm khớp, so với 0,26 kỳ vọng |
| A6 | *"which phenotypes confirm one at a time"* trong khi Giới hạn dành chữ "confirm" cho phòng thí nghiệm | *"which public phenotypes corroborate one at a time"* |
| A7 | *"rules out an assembly mix-up"* mà chỉ đọc kiểu 4 trên 13 lượt, trong đó 3 lượt phân giải được | *"argues against … for the runs it can speak to"*, nói rõ 4 trên 13 |
| B5 | *"We show that a gene lookup is the ceiling of prediction"* từ **hai** lớp mô hình, một lớp chỉ ba thuốc | *"We find no learned model that improves on a gene lookup"*; tiêu mục Kết quả đổi theo |
| B7 | *"intrinsic efflux and housekeeping proteins present in almost every genome"*, nhưng adiA là **chất điều hoà** và chỉ 51,8 tới 61,2 phần trăm | *"efflux pumps, regulators and housekeeping proteins, carried by 52 to 75 percent of genomes in both groups"* |
| B8 | Cách đọc "cassette mang vì thuốc khác" không có nhãn hậu nghiệm và không có phép thử nào | Thêm *"though we did not test that reading (post hoc)"* |

## Sổ sách và công bố lỗi (B1, B2, B6, B9, B3)

- **B1, nặng.** Bài công bố *"four coding errors"*. Trên đĩa có **sáu** console lỗi được giữ. Thiếu hai: lỗi đọc ô kiểu hình trống thành nhạy
  (GC, chỉ nhắc qua ở Kết quả) và **lỗi danh sách marker không theo lớp thuốc (GS4)** — lỗi duy nhất **đổi kết quả một dự đoán tiền đăng ký**
  từ trượt thành đạt, và bài không nói một chữ. Đã sửa thành sáu, và nói thẳng rằng một trong sáu đổi kết quả một dự đoán, kèm cả hai console.
- **B2.** `213 trên 681 phép thử thật` là số sau đêm 50. Sổ hiện có 792 dòng: 489 đạt, 227 trượt, 76 không phải phép thử, tức **227 trên 716**.
  Đã sửa ở Giới hạn, Phương pháp (hai bản) và bảng khẳng định. Sẽ phải sửa lại lần nữa sau khi chấm đêm 60 và 61.
- **B6.** *"the second step fires on none of 200 controls"*: một nửa (PRJNA183847, GR3) là tiền đăng ký, nửa kia (PRJNA183848) là hậu nghiệm,
  mà bài gộp dưới một chữ *"preregistered, held"*. Đã tách rõ nửa nào là nửa nào.
- **B9.** Text S3 dẫn `du_an_moi_20270112/verify_console.txt` cho con số 1.231 phép kiểm, nhưng console ấy không in số nào; console in
  `so phep kiem: 1231` là của `co_them_gi_20270116`. Đã sửa, và thêm dẫn `results/kiem_gene_nhanh/kiem_console.txt` vốn chưa được liệt kê ở đâu.
- **B3.** Con số "30 cặp trong mười số" tính trên tập **36** bản ghi theo luật đa số hậu nghiệm, không phải trên **26** bản ghi theo luật tiền
  đăng ký mà đoạn văn vừa định nghĩa. Bài có dán nhãn hậu nghiệm cho *phép tính* nhưng không nói là **đổi tập cờ**. Đã nói rõ.

## Còn để lại, cố ý

- **B4** (*"what the public data show is that the association … rests on one project"* suy từ một phép bỏ-một-dự-án cho p không ý nghĩa trên
  mẫu đã co lại). Agent nói đúng: phép đúng phải là so **trong cùng dự án**. Em đã chạy phép ấy ở **đêm 61 (GV)** nhưng chưa đưa vào bài. Sẽ
  viết lại câu này khi đưa GV vào, chứ không sửa nửa vời bây giờ.
- Phần **C** (lô-gic) và **D** (phản biện sẽ đòi gì) không phải lỗi, là định hướng. Em ghi vào `PHAN_BIEN_DU_KIEN_VI.md` thành câu 21 tới 25.

## Chỗ phần C chỉ ra mà em thấy đúng nhất

Agent viết: toàn bộ lập luận "chủng khác" ở cohort nội bộ đứng trên **16 bộ gen**, 15 trong đó là một lô hồi cứu 2015 tới 2016, và con số
giám sát đầu bài (29 trên 413 so với 9 trên 508) cũng là cùng lô ấy. **Một sự cố duy nhất ở một phòng thí nghiệm, một mùa gửi mẫu** sẽ sinh ra
đồng thời: bộ gen trống gene, chúng dồn vào số mẫu liền nhau, bốn ca hàng xóm khớp, dòng chủng nhạy, và cả độ dốc theo thời đại. Bài thừa nhận
từng mảnh (*"although batch, era and sequencing laboratory coincide"*) nhưng **chưa bao giờ nói rằng một sự cố là đủ**, và không có phép nào
tách phòng thí nghiệm gửi mẫu khỏi thời đại.

Và điểm thứ hai, em thấy nặng hơn: phép thử mất plasmid của bài (đợt FS, 0 trên 59 so với 8 trên 61) **chỉ soi bộ gen gọi ĐÚNG**, nên nó bắt
được mất dần, mất một phần — chứ không bắt được đúng cái nó đang dùng để loại trừ, là **mất hoàn toàn**, vì mất hoàn toàn không để lại dấu độ
phủ nào. Đó chính là dạng mà các ô bỏ sót thể hiện. Người phản biện sẽ nói phép thử tiền đăng ký ấy là phép thử sai chỗ.

Cả hai đều vào `PHAN_BIEN_DU_KIEN_VI.md`.
