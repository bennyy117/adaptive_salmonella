# Tiền đăng ký đêm thứ năm mươi mốt: ngoài cohort, bản ghi trái MLST có hay mang ô sai hơn không

Viết ngày 11/12/2026 (giờ thật in ở dòng đầu console khi tạo tệp), **trước khi** lấy kháng sinh đồ và bản lắp ráp của bất kỳ bản ghi nào ngoài cohort
trong phép quét đêm 46 (trừ khoảng ba chục bản ghi đã xem ở các đêm 47 tới 49).

## Câu hỏi

Đợt FU (đêm 40) thấy bản ghi có bộ gen trái serovar ghi dày gấp bảy ở bộ gen có ô sai, trong cohort ngoài 2.518 bộ gen. Phép thử này hỏi điều ấy có lặp
lại **ngoài cohort** không, trên các bản ghi BV-BRC có kháng sinh đồ phòng thí nghiệm mà cohort không chứa, với serovar suy từ MLST.

## Định nghĩa

Quần thể: các bản ghi phân giải được của phép quét đêm 46 (`results/quet_csdl_20270103/gg_ban_ghi.csv`, bản đã sửa lỗi đọc ST), **không thuộc cohort
ngoài**. Nhóm trái: mọi bản ghi trái MLST trong quần thể ấy. Nhóm đối chứng: 800 bản ghi khớp MLST bốc ngẫu nhiên (hạt 2026). Kiểu gene: phép tìm gene
nhanh trên bản lắp ráp BV-BRC (ti lệ k-mer 31 của allele AMRFinderPlus, ngưỡng 0,5; đã khớp phép tìm cửa sổ ở 380 trên 380 lớp trên 76 bộ gen,
`results/kiem_gene_nhanh/kiem_console.txt`), luật bảy thuốc theo lớp như đợt GE. Kiểu hình: dòng "Laboratory Method" của BV-BRC; trường kháng hay nhạy nếu
có, nếu không thì MIC theo điểm gãy CLSI, gộp trung gian vào kháng. Bản ghi **đủ dữ liệu** khi có bản lắp ráp và có kiểu hình ở ít nhất năm trong bảy
thuốc. **Có ô sai**: ít nhất một thuốc mà kiểu gene và kiểu hình khác nhau.

| Mã | Dự đoán | Tin |
|---|---|---|
| GL1 | Tỉ lệ bản ghi có ô sai ở nhóm trái cao hơn đối chứng: tỉ số chênh ít nhất 2, Fisher một phía p dưới 0,01 | 55 |
| GL2 | Như GL1 sau khi bỏ ba dự án đã biết có sự cố (PRJNA292661, PRJNA284276, PRJNA817369): tỉ số chênh ít nhất 1,5, p dưới 0,05 | 45 |
| GL3 | Trong các ô sai, phần báo nhầm ở nhóm trái lớn hơn ở đối chứng (Fisher một phía p dưới 0,05) | 45 |

Quy tắc rỗng: GL1, GL3 cần ít nhất 150 bản ghi trái và 400 đối chứng đủ dữ liệu; GL2 cần ít nhất 80 bản ghi trái đủ dữ liệu sau khi bỏ ba dự án.

Quy tắc đọc: GL1 và GL2 đạt thì liên hệ giữa bản ghi trái serovar và ô sai là chung cho dữ liệu công khai, không riêng cohort hay vài sự cố đã biết; chỉ
GL1 đạt thì liên hệ chủ yếu do các sự cố đã biết; cả hai trượt thì phát hiện FU riêng cho cohort.

## Điều không được nói

Bản ghi trái MLST không chứng minh nhầm mẫu (đêm 44 cho thấy có tráo nhãn vô hại); ô sai ở đây dùng luật gene theo lớp, thô hơn danh mục của bài.

## Sửa đổi trước khi so (giờ thật in ở console khi ghi; trước khi em xem kiểu gene, kiểu hình hay ô sai của bất kỳ bản ghi nào)

Nhật ký lấy dữ liệu cho thấy chỉ 443 trong 1.207 bản ghi đã chọn có kiểu hình ở ít nhất năm trong bảy thuốc (nhiều bản ghi BV-BRC có kháng sinh đồ cho bộ
thuốc khác). Em chưa biết con số ấy chia theo nhóm ra sao. Để nhóm đối chứng đủ ngưỡng 400 đã chốt, em bốc thêm **1.600 bản ghi khớp MLST** khác (hạt 2027,
không trùng 800 bản ghi đầu) và gộp vào nhóm đối chứng. Nhóm trái không đổi (đã gồm mọi bản ghi trái). Mọi quy tắc khác giữ nguyên.
