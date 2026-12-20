# Phép soát lần chín: kiểm toán độc lập phần mới của bản thảo (đêm 51 tới 53)

Một tác nhân kiểm toán độc lập được giao đúng các đoạn mới của bản thảo và các tệp console gốc, với yêu cầu đối kháng: tìm quá lời, sai số, và câu mà
nguồn không đỡ. Nó trả về **20 vấn đề**. Em nhận gần hết và đã sửa. Tệp này ghi từng vấn đề và cách xử lý, để người đọc sau biết bản thảo đã bị vặn ở đâu.

## Những chỗ em nhận là sai và đã sửa

| # | Vấn đề | Cách sửa |
|---|---|---|
| 1 | "generalizes beyond our cohorts" vi phạm quy tắc đọc đã đăng ký: quy tắc ấy dành cho GL1 **và** GL2 cùng đạt, mà GL1 trượt | Bỏ chữ ấy khỏi tóm tắt và kết luận; thay bằng "dấu hiệu ấy cũng xuất hiện ở bản ghi công khai ngoài cohort, dồn vào vài dự án" |
| 2 | 1,92 là **tỉ số chênh**, không phải "nhiều gấp 1,92 lần"; tỉ số tỉ lệ là 1,71, và công thức phần đóng góp phải dùng 1,71 | Sửa cả tóm tắt, kết quả và bàn luận; in cả hai con số; tính lại phần đóng góp (`part_gl_hau_nghiem2_console.txt`) |
| 3 | "flat since 2010" là quá lời cho p 0,43 (vắng bằng chứng, không phải bằng chứng vắng), và bảng năm chênh nhau 34 lần | Viết lại: "không phát hiện được xu thế", nêu luôn biên độ 0,17 tới 5,91 phần trăm, và nói rõ GM1 trượt ngay trong phần Kết quả |
| 4 | "thirtyfold across projects" chỉ đúng nếu lặng lẽ bỏ dự án nhỏ và bỏ dự án có 0 phần trăm | Bỏ chữ "thirtyfold"; nêu rõ "trong các dự án từ 200 bản ghi" và nói thêm dự án nhỏ còn cao hơn (6 trên 7) |
| 5 | "sul1 truncated at a contig edge" chưa hề được đo, mà BV-BRC báo coverage 100 | **Đo thật** (`part_gn_hau_nghiem3_console.txt`): 358 k-mer có mặt là **một khối liên tục** phủ vị trí 452 tới 809 trên 810, và khối ấy kết thúc **đúng ở k-mer cuối cùng của contig**. Nay là phép đo, không phải suy đoán; vẫn ghi rằng con số của BV-BRC không hoà giải được từ dữ liệu công khai |
| 6 | Mẫu số của phần đóng góp sai ("2,85 phần trăm của cơ sở dữ liệu") và không khớp quần thể của phép so | Dùng tỉ lệ của chính quần thể (407 trên 13.080 = 3,11 phần trăm); in cả ba cách tính (0,0217, 0,0200, 0,0299); nói rõ không có khoảng tin cậy và luật gene thô hơn danh mục của bài |
| 7 | Tóm tắt gắn kết quả theo năm và theo dự án vào mẫu 936 bản ghi | Tách câu: 936 là mẫu bệnh chứng; năm và dự án là của cả phép quét |
| 8 | "the mechanism is real" là ngôn ngữ nhân quả | Đổi thành "liên hệ có thật"; giữ nguyên câu không có xác nhận phòng thí nghiệm |
| 9 | GL2 dồn vào hai dự án, chưa kiểm tính không đồng nhất | **Kiểm thật**: bỏ thêm PRJNA183848 thì liên hệ biến mất (1,15, p 0,35); bỏ bất kỳ dự án nào khác thì vẫn còn. Viết thẳng vào Kết quả và vào C35 |
| 10 | Tỉ số chênh 4,28 tính trên ô, mà ô trong một bản ghi không độc lập | Thêm phép thử **mức bản ghi**: 15 trên 180 so với 8 trên 756, tỉ số chênh 8,5, p 1,3 nhân mười mũ trừ sáu; ghi rõ cái nào đã đăng ký |
| 11 | Nhóm trái thật ra phần lớn là **bỏ sót** (72 trên 102), câu văn đọc như thể báo nhầm chiếm đa số | Viết thêm câu ấy vào Kết quả |
| 12 | Số hậu nghiệm không dán nhãn trong phần Kết quả | Dán nhãn "post hoc" cho các tỉ lệ theo dự án và các con số liên quan |
| 13 | "the three projects named above" không có chỗ nào nêu tên trong bản gọn | Nêu thẳng PRJNA292661, PRJNA284276, PRJNA817369 |
| 14 | Phương pháp nói loại trừ "either cohort", thực tế chỉ loại cohort ngoài | Sửa thành "cohort ngoài" |
| 15 | "The gene screen itself" quá rộng | Sửa thành "phép tìm nhanh dùng trong đợt này", nói rõ hai đường ống đọc **cùng** bản lắp ráp và chỉ so bốn lớp |
| 16 | "assembly size is the same" chỉ dựa vào trung vị | Chạy Mann-Whitney (p 0,34) và nêu cả đuôi khác nhau (9,6 so với 5,6 triệu) |
| 17 | Chỉ báo hai ngưỡng khớp hoàn hảo trong bốn ngưỡng đã chạy; "380 ô" không chia hết cho bốn lớp | Báo cả bốn ngưỡng (0,7 và 0,9 là 379 trên 380) và giải thích ô thứ năm là nhóm AmpC |
| 18 | GN3 trượt không xuất hiện trong phần Kết quả | Viết vào |
| 19 | C34 gọi PRJNA230403 là "near the average" trong khi nó giữ 166 trên 252 | Sửa C34: nêu cả 1,36 lần lẫn trọng số áp đảo của nó trong GM3 |
| 20 | Nhiều con số mới nằm ngoài phép tính lại độc lập | Thêm khối vào `verify.py`: tỉ số tỉ lệ, ba cách tính phần đóng góp, bao nhầm mức bản ghi, trung vị k-mer, hệ số và p của GM1 (**tự viết Newton-Raphson**, không gọi thư viện thống kê), biên độ năm, biên độ dự án. Nay 1.177 phép kiểm, `TAT CA KHOP` |

## Điều em không đổi

Vấn đề 5 có một phần em không sửa theo hướng kiểm toán đề nghị: nó cho rằng 0,442 giống nhau ở hai bộ gen là dấu hiệu allele khác chứ không phải gene bị
cắt. Phép đo cho thấy ngược lại (một khối liên tục kết thúc đúng ở mép contig, ở cả hai bộ gen, mà hai bản lắp ráp ấy có contig dài bằng nhau tới từng
base, tức gần như cùng một chủng). Em giữ kết luận gene bị cắt, kèm phép đo và kèm câu nói rằng con số của BV-BRC không hoà giải được.

## Nguồn

Kiểm toán chạy trên `KET_QUA_GON_EN.md`, `PHUONG_PHAP_GON_EN.md`, `BAN_LUAN_GON_EN.md`, `TOM_TAT_BAI_EN.md`, `KHUNG_BAN_THAO_EN.md` và các console của
đêm 51, 52, 53. Các phép tính lại thêm vào nằm ở `part_gl_hau_nghiem2_console.txt`, `part_gn_hau_nghiem3_console.txt` và `verify_soat9_console.txt`.
