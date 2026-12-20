# Tổng kết đêm 60 tới 64: năm đêm tự soi lại chính bài

Mỗi đêm có tiền đăng ký riêng, console, `SUMMARY_VI.md` và một khối trong `code/gr1_catalog/verify.py` (nay **1.315 phép kiểm**, `TAT CA KHOP`).
Sổ dự đoán sau đêm 64: từ đêm hai, **670 phép thử thật, 216 sai**; mọi đợt, 728 phép thử thật, 229 sai. Đêm 64 là hậu nghiệm nên không
thêm dự đoán nào; bốn dự đoán của đêm 60 được chấm muộn, sau khi phép đọc chạy xong.

| Đêm | Thư mục | Câu hỏi | Kết quả chính | Dự đoán (thật, sai) |
|---|---|---|---|---|
| 60 | `protein_doc_tho_20270117` | Gene của lớp thuốc có thật sự vắng, hay chỉ là biến thể xa mà phép k-mer nucleotide không thấy | Vắng thật, nhưng **hai dự đoán trượt** vì em hiệu chuẩn trên đọc ngẫu nhiên; trừ nền đúng thì chỉ 5 trên 73 ô vượt | 4, 2 |
| 61 | `trong_du_an_20270118` | Liên hệ ở dữ liệu công khai có còn khi so **trong cùng dự án** | Còn (Mantel Haenszel 1,754, p 0,0088) nhưng **độ lớn không đồng nhất** (Breslow Day p 0,0021, từ 0 tới 23) | 4, 1 |
| 62 | `theo_vung_20270120` | Chỗ bỏ sót dồn vào 2015 và 2016 là của thời kỳ hay của **một phòng gửi mẫu** | Của thời kỳ: còn trong lòng vùng (3,408, p 0,0012), **độ lớn đồng nhất** (p 0,0774), ô bỏ sót ở **sáu vùng** | 4, 0 |
| 64 | `dong_cua_16_20270122` | Mười sáu bộ gen ấy có phải **một dòng** không | **Có: 11 trên 16 một cụm.** Chênh theo dòng p 0,000017, chênh theo thời kỳ trong dòng p 0,066 (không đạt) | hậu nghiệm, 0 |
| 63 | `khoang_tin_20270121` | Con số "2 tới 3 phần trăm" có khoảng tin bao nhiêu | Theo bản ghi 0,6 tới 3,8 phần trăm; theo **dự án âm 0,2 tới 5,4 phần trăm, chứa không** | 4, 0 |

## Bốn đêm này khác các đêm trước ở chỗ nào

Đêm 51 tới 59 đi **ra ngoài** cohort để đo cỡ của cơ chế. Bốn đêm này quay vào **soi lại chính các con số bài đã công bố**, và mỗi đêm hỏi một
câu mà người phản biện sẽ hỏi trước khi tin:

1. **Hai nhóm em so có khác nhau ở chỗ nào khác không** (đêm 61 và 62). Cả hai liên hệ chính của bài đều so hai nhóm sinh ra ở thời điểm và
   nơi khác nhau. Phân tầng rồi gộp bằng Mantel Haenszel, cả hai đều sống. Nhưng phép Breslow Day cho **hai câu trả lời trái nhau**, và chính
   chỗ trái nhau ấy mới là điều nói được:
   - Ở **dữ liệu công khai**, độ lớn **không** đồng nhất giữa các dự án (p 0,0021; từ 0 và 0,56 tới 11,0 và 23,0). Nên bài **không** được báo
     một con số gộp làm độ lớn. Đó là **vài sự cố trong vài dự án**.
   - Ở **cohort nội bộ**, độ lớn **đồng nhất** giữa các vùng (p 0,0774), và ô bỏ sót thời kỳ sớm nằm ở **sáu vùng khác nhau**. Nên nó giống
     **một thay đổi của cả chương trình** (giải trình tự hồi cứu chủng lưu 2015 tới 2016) hơn là một tai nạn địa phương.
2. **Con số nhỏ nhất của bài có đáng tin không** (đêm 63). Phần đóng góp 2 tới 3 phần trăm nay có khoảng. Và khoảng tôn trọng cấu trúc dự án
   **chứa cả không**.

## Cái giá của việc tự soi

Ba trong bốn đêm làm bài **yếu đi**, và em viết vào bài đúng như vậy:

- Đêm 61: không được báo 1,75 như một độ lớn. (Quy tắc đọc chốt trước.)
- Đêm 62: loại trừ được "một phòng duy nhất giải thích hết", **không** loại trừ được sai sót phòng thí nghiệm, vì vùng gom nhiều phòng. (Quy
  tắc đọc chốt trước.)
- Đêm 63: phần đóng góp có thể bằng không khi tính tới cấu trúc dự án. (Quy tắc đọc chốt trước.)

Cái mạnh lên: cả ba câu trên đều có **biên trên** rồi. Trước đây bài chỉ chặn được một đầu ("có thật"); nay chặn được cả đầu kia ("và nhỏ").
Không ai đọc được bài này thành "lỗi xuất xứ mẫu giải thích phần lớn chỗ chênh giữa kiểu gen và kiểu hình".

## Hai đợt kiểm toán trong khoảng này, và bài học đắt nhất

**Lần mười một** (`ban_thao_q1/SOAT_LAN_11_VI.md`) là lần đầu một agent đọc **cả** bản thảo chứ không chỉ phần mới. Mười sáu vấn đề. Nặng nhất
là một câu khoe: "hai ca còn lại là các bộ lệch đã nhận, **tìm lại được mà không ai bảo**". Sai: một trong hai (590.16236) là bản ghi của
PRJNA183848 — dự án mà chính bài từ chối gọi là sự cố — và nó đã nằm trong chín ứng viên của đêm 54 từ trước.

**Lần mười hai** (`SOAT_LAN_12_VI.md`) chỉ đọc **các đoạn em vừa sửa**, và tìm **mười bốn** vấn đề nữa, **mười một** do chính lần sửa sinh ra.
Hai cơ chế lặp lại:

- **Sửa một bản mà quên bản kia.** Ba chỗ chỉ sửa bản gọn, nên bản gọn và bản đầy đủ nói khác nhau — kể cả một chỗ bản gọn mất đúng cái câu
  ("bốn trong mười ba lượt") mà lần sửa tồn tại để thêm vào.
- **Chép số từ báo cáo kiểm toán thay vì từ console.** Em viết "GS4 là lỗi mã **duy nhất** đổi kết quả một dự đoán". Sai: có **hai** (GC1 cũng
  đổi từ trượt thành đạt, console lỗi còn giữ đó). Chính báo cáo lần mười một nói sai chỗ ấy và em chép theo. Và em thay "có trong gần như mọi
  bộ gen" bằng "52 tới 75 phần trăm", vốn là dải của **riêng** adiA, trong khi sáu yếu tố khác ở mức 1,000: lời cũ sai với một yếu tố, lời mới
  sai với sáu.

Từ nay: mỗi lần sửa phải grep **cả hai** bản cho cùng một cụm, và mọi con số mới trong lời sửa phải truy về `part_*_console.txt` **ngay trong
lần sửa ấy**, không lấy từ báo cáo kiểm toán.

## Deck đã gửi

- `slides/108_inside_the_groups.pptx` và `_vi`: đêm 61 và 62.
- `slides/109_the_interval_contains_zero.pptx` và `_vi`: đêm 63.

Deck 108 ghi "1258 phép kiểm", đúng vào lúc gửi; sau đó cùng đêm con số lên 1.263 rồi 1.277. Em **không** sửa slide đã gửi; đính chính ghi ở
`theo_vung_20270120/SUMMARY_VI.md`.


## Đêm 64 thêm vào, và nó sửa chính trục của phần nội bộ

Bốn đêm đầu soi **cách đo**. Đêm 64 soi **đối tượng**: mười sáu bộ gen giữ cả lập luận nội bộ. Câu hỏi chưa ai hỏi: chúng có họ hàng không.

**Có, và chặt.** 11 trên 16 cùng một cụm dòng `k150`, 9 trên 16 cùng một cụm `k300`. So với nền khớp cả thời kỳ lẫn nhãn kháng (nơi cụm ấy chỉ
chiếm 19,2 phần trăm), xác suất hoán vị là 0,00099.

**Và dòng mạnh hơn thời kỳ.** Trong 2015 tới 2016: trong cụm 10 trên 23 trống gene, ngoài cụm 5 trên 97, p 0,000017. Trong cùng cụm, sớm so
với muộn: 10 trên 23 so với 1 trên 10, p 0,066, **không đạt**.

Ba hệ quả, đã viết hết vào bài:

1. Bài phải thôi mở đầu phần nội bộ bằng "lô hồi cứu" như thể đó là cấu trúc chính. Cấu trúc chắc chắn là **dòng**.
2. Cách đọc "một nhánh mang cơ chế ngoài danh mục" nay nằm trong phần Giới hạn. Chống lại nó: cụm ấy nghèo nhãn kháng gấp bốn (8,0 so với
   28,4 phần trăm) và nghèo gene kháng gấp năm (5,8 so với 30,0 phần trăm) — một nhánh giấu cơ chế thì phải giàu, không nghèo. Cộng với đọc
   thô không có gene nào của lớp thuốc.
3. **C15 và đêm 64 là một sự thật nhìn hai lần** (cùng bảng gene phụ trợ), nên bài thôi đếm chúng thành hai đường bằng chứng.

Khai rõ: nhãn cụm của từng bộ gen đã được in ở đợt AH2 **đêm thứ tám**, em đọc trước khi viết mã, nên không đặt dự đoán nào và không có gì mù.
Cái chưa ai tính là mẫu số, và đó là phần đêm nay làm.

Ngoài ra đêm 64 còn dọn hai việc nhà: danh mục tài liệu nay đủ tác giả, DOI và PMID cho cả bốn bài (lấy qua E-utilities vì trang nhà xuất bản
chặn tải tự động), và hai tài liệu trước nay chưa từng được trích thì đã có chỗ trích; cùng một phép đo mới cho câu "recomputed most reported
numbers" của chính bài: **450 trên 450 con số trong chính văn bản nộp truy được về một tệp máy viết hoặc một tham số trong mã**.

Deck: `slides/110_mostly_one_lineage.pptx` và `_vi`.


## Đêm 60 chấm muộn, và nó là đêm dạy nhiều nhất về cách em làm việc

Phép đọc thô mức protein chạy xong ngày 13/12 (giờ thật) sau khi vượt hai lần mất worker và một lần ENA bóp băng thông. Kết quả: **GU1 và GU4
đạt, GU2 và GU3 trượt**.

Chỗ trượt không phải sinh học mà là **phép đo**, và thứ chứng minh điều ấy nằm sẵn trong thiết kế: trong 32 bộ gen đối chứng âm trống gene, số
bộ **sạch** là **0 trên 32**. Bốn họ (`blaCSR`, `tetA`, `tmexD`, `floR`) kêu ở gần như mọi bộ gen; `blaCSR` và `tmexD` là họ nội tại của nhiễm
sắc thể Salmonella. Cả 49 ô gây trượt đều do bốn họ ấy.

**Gốc lỗi:** em hiệu chuẩn ngưỡng trên **600.000 đọc ngẫu nhiên**. Chuỗi ngẫu nhiên không mang họ hàng nội tại, vì nó không mang sinh học.
Nền đúng nằm ngay trong thiết kế: những bộ gen thật đã biết là trống gene.

**Phép đo đúng (hậu nghiệm):** trừ nền của từng họ, chỉ **5 trên 73** ô vượt, vượt 1,06 tới 1,20 lần. Và phép đo **có** nhạy thật: 18 trên 19
bộ gen kháng đúng được tìm thấy **đủ** mọi họ trong phạm vi mà bản lắp ráp gọi. Nên luận điểm trung tâm đứng vững thêm một bậc, **qua một con
số hậu nghiệm**, và em **không** áp quy tắc đọc đã chốt trước cho GU3.

## Soát lần mười ba, và lỗi sống qua mười hai lần soát

Agent độc lập soi ba khẳng định viết hôm nay: **mười vấn đề**, không cái nào là lỗi số. Nặng nhất là em gọi cụm dòng `k150`/`k300` là "cụm
gene phụ trợ" trong khi `code/seqgraph_pipeline/lineage_cluster.py` ghi rõ chúng dựng từ **ma trận SNP bộ gen lõi** 126.087 vị trí. Lỗi ấy có
từ C15 và Phương pháp, tức **sống qua mười hai lần soát trước** — vì mọi lần soát đều đối chiếu **số** với console, không đối chiếu **tên gọi**
với mã dựng dữ liệu. Kéo theo: lý do em gộp C15 với C47 cũng sai, phải viết lại cho đúng.

Và lần nữa, hai trong mười vấn đề là **bản gọn chỏi bản đầy đủ**.
