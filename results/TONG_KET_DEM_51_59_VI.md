# Tổng kết đêm 51 tới 59

Mỗi đêm có tiền đăng ký riêng, console, `SUMMARY_VI.md` và một khối trong `code/gr1_catalog/verify.py` (nay 1.231 phép kiểm, `TAT CA KHOP`).
Sổ dự đoán sau đêm 59: từ đêm hai, 654 phép thử thật, 213 sai; mọi đợt, 712 phép thử thật, 226 sai.

| Đêm | Thư mục | Câu hỏi | Kết quả chính | Dự đoán (thật, sai) |
|---|---|---|---|---|
| 51 | `csdl_sai_goi_20270108` | Ngoài cohort, bản ghi trái serovar có hay mang ô sai hơn không | Có, nhưng 1,92 lần chứ không gấp đôi như em đoán; kiểu sai khác hẳn (báo nhầm gấp 4,28 lần) | 3, 1 |
| 52 | `theo_nam_20270109` | Chuyện này cũ hay vẫn đang xảy ra, và dồn vào đâu | Không có xu thế theo năm; vẫn 3,11 phần trăm ở 2021 và 2022; dồn vào vài dự án ngoài ba sự cố đã biết | 4, 2 |
| 53 | `doi_chieu_gene_20270110` | Phép tìm gene của bài có khớp một chú giải độc lập không | Khớp 3.666 trên 3.668 ô lớp; hai chỗ lệch là một gene sul1 bị cắt ở mép contig | 2, 1 |
| 54 | `lang_gieng_csdl_20270111` | Bộ gen của bản ghi trái hợp kiểu hình của chính nó hay của hàng xóm | Hợp chính nó 478 so với hợp hàng xóm 97: phần lớn là nhãn sai; nhưng hợp hàng xóm vẫn dày gấp 4,48 lần đối chứng | 3, 2 |
| 55 | `du_an_moi_20270112` | PRJNA183848 có phải một lô bị trượt một vị trí không | Không, bốn trên bốn dự đoán sai; hậu nghiệm vẫn là một ổ kiểu xáo (14 trên 27 bản ghi trái có ô sai, 8 trên 27 hợp một bản ghi trong mười vị trí, đối chứng 0 trên 100) | 4, 4 |
| 56 | `ung_vien_moi_20270113` | Chín ứng viên: lỗi nằm ở đâu, đọc thô nói gì | Lỗi nằm trước cả hai cơ sở dữ liệu (0 trên 9 BioSample đứng về phía bộ gen); **bảy trong chín ứng viên có bộ gen trống gene**, nên tiêu chí hợp hàng xóm yếu hơn tưởng | 4, 2 |
| 57 | `lap_lai_du_an_20270114` | Lặp lại trên PRJNA183847 | Liên hệ lặp lại (9/21 so với 53/328, gấp 2,65 lần) và nền đối chứng lặp lại đúng (0 trên 100), nhưng cơ chế hợp hàng xóm chỉ giải thích 2 trên 21 | 3, 1 |
| 58 | `co_che_khac_20270115` | Có cơ chế nào ngoài danh mục mà CARD nhìn thấy không | Không: 0 trong 289 cặp vượt ngưỡng Bonferroni trên cả 2.518 bộ gen; không loại trừ cơ chế chưa được mô tả | 4, 0 |
| 59 | `co_them_gi_20270116` | Cờ trái serovar có phải chỉ đếm gene gián tiếp | Không: hiệu chỉnh theo gene, tỉ số chênh tăng lên 2,17; trong bộ gen trống gene, bản ghi trái ghi kháng gấp bốn lần đối chứng | 4, 0 |

## Ba câu mới cho bản thảo

1. **Phép kiểm bản ghi đi được ra ngoài cohort.** Trên 936 bản ghi công khai có kháng sinh đồ đủ năm thuốc, bản ghi trái serovar có ô sai 22,2 phần trăm
   so với 13,0 phần trăm ở đối chứng, và vẫn còn sau khi bỏ cả ba dự án đã biết có sự cố.
2. **Chuyện đang xảy ra, và cỡ của nó tuỳ nơi nộp dữ liệu.** Không giảm theo năm từ 2010 tới 2022; hai năm gần nhất vẫn 3,11 phần trăm; tỉ lệ giữa các dự
   án chênh nhau hàng chục lần, từ 0,21 phần trăm (1.916 bản ghi) tới trên 6 phần trăm.
3. **Phép tìm gene đứng sau mọi con số của bài khớp một đường ống em không chạy.** 99,95 phần trăm số ô lớp trên 917 bộ gen.

## Một câu bắt buộc phải nói thêm

Cơ chế này chiếm khoảng **2 phần trăm** số bản ghi công khai có ô sai (ước lượng thô, hậu nghiệm). Nó là một mảnh của tàn dư, không phải cả tàn dư. Bài
phải viết đúng như thế, nếu không người phản biện sẽ tự tìm ra và không tin phần còn lại.

## Bốn dự đoán sai trong khoảng này

GL1 (ngưỡng gấp đôi, thật ra 1,92), GM1 (xu thế theo năm, thật ra phẳng), GM4 (siêu dữ liệu thưa, ngược chiều và hoá ra là biến của dự án), GN3 (hai lớp
khớp cao hơn beta-lactam, không thể vì beta-lactam khớp tuyệt đối).

## Ba lỗi mã đã khai

1. Đêm 51: phủ định một cột bool kiểu object làm mẫu số thành tổng số bản ghi (console sai giữ lại).
2. Đêm 51: mô tả hậu nghiệm đọc khoá bộ gen thành số thực, mất 101 bản ghi (bẫy cũ của dự án).
3. Đêm 53: lọc BV-BRC thiếu dấu ngoặc kép quanh giá trị có dấu cách, trả về rỗng mà không báo lỗi (tệp sai giữ lại).

## Đã giao

Deck 104 hai thứ tiếng (`slides/104_how_far_it_goes.pptx` và `_vi.pptx`, 11 slide, bố cục sạch, soát số không còn chỗ nào không tìm thấy nguồn). Hình 5
mới cho bản thảo (`ban_thao_q1/hinh_5.png`, sơ đồ 13 lượt xoay) kèm chú thích và bảng số liệu `hinh_5_data.csv`.

## Hai điều nặng nhất của khoảng này

**Một.** Phép thử trung tâm của bài, chạy lần đầu ở quy mô cơ sở dữ liệu, cho kết quả **ngược chiều em đoán**: bộ gen của bản ghi trái serovar hợp kiểu
hình của chính bản ghi ấy nhiều gấp năm lần hợp hàng xóm. Phần lớn bản ghi trái serovar là **nhãn sai vô hại**. Bài phải viết đúng thế, kèm phần thiểu
số thật sự bị đặt nhầm bộ gen (dày gấp 4,48 lần đối chứng).

**Hai.** Một phép kiểm toán độc lập trên chữ của bản thảo tìm ra **hai mươi vấn đề** ở phần mới (`ban_thao_q1/SOAT_LAN_9_VI.md`), trong đó có ba chỗ em
đã quá lời thật sự: gọi tỉ số chênh là "nhiều gấp 1,92 lần", gọi p bằng 0,43 là "phẳng", và nói "chênh ba mươi lần giữa các dự án" trong khi con số ấy
chỉ đúng nếu lặng lẽ bỏ các dự án nhỏ. Đã sửa hết, và đã thêm phép tính lại độc lập cho những con số ấy.

## Hai điều phải nói thêm sau đêm 56 và 57

**Ba.** Tiêu chí "hợp hàng xóm ở mọi ô phân biệt" mà em dùng để chọn ứng viên **yếu hơn em tưởng**: bộ gen không mang gene nào thì hợp bất kỳ bản ghi
nhạy nào. Bảy trong chín ứng viên là như vậy. Siết lại (phải có gene, hàng xóm phải kháng) thì nhóm trái còn 2 trên 112 và đối chứng còn 2 trên 550,
p 0,13. Bản thảo đã sửa: dữ liệu công khai chỉ ra được **từng ca**, không đo được **lượng**.

**Bốn.** Phép kiểm toán độc lập lần hai (`ban_thao_q1/SOAT_LAN_10_VI.md`) tìm thêm 18 vấn đề sau khi em đã sửa theo lần một, trong đó ba chỗ do chính
việc sửa sinh ra: em phá quy tắc đọc đã đăng ký của đợt GP, viết nhầm năm thành chín, và dán nhãn "preregistered, held" cho hai phép thử đã trượt. Bài
học đã ghi vào hướng dẫn báo cáo: **đọc lại quy tắc đọc sau khi chấm, trước khi viết**.
