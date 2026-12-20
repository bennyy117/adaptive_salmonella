# Tiền đăng ký đêm thứ năm mươi ba: phép tìm gene nhanh của em so với chú giải kháng thuốc của chính BV-BRC

Viết 11/12/2026 lúc 23:11 giờ máy (`date` in ngay trước khi tạo tệp), **trước khi** lấy bảng `sp_gene` của bất kỳ bộ gen nào và trước khi chấm đợt GL của
đêm 51.

## Câu hỏi

Phép tìm gene của bài là của em: danh mục tĩnh 30 họ gene với cửa sổ 100 base, và từ đêm 51 là phép tìm nhanh theo tỉ lệ k-mer 31 của allele AMRFinderPlus.
Em đã đối chiếu phép nhanh với phép cửa sổ (380 trên 380 lớp, `results/kiem_gene_nhanh/kiem_console.txt`) nhưng cả hai đều là của em. Người phản biện sẽ
hỏi phép tìm của em có khớp một chú giải độc lập không. BV-BRC chú giải sẵn gene kháng thuốc cho từng bộ gen (bảng `sp_gene`, nguồn CARD và NDARO, do
đường ống của họ chạy chứ không phải của em). Đợt này đối chiếu hai bên trên chính các bộ gen của đêm 51.

## Định nghĩa

Bộ gen: mọi bộ gen đã quét ở đêm 51 (`results/csdl_sai_goi_20270108/gl_gene_tung/*.csv`). Chú giải độc lập: bản ghi `sp_gene` của BV-BRC có
`property` là Antibiotic Resistance. Ánh xạ sang bốn lớp: tên gene bắt đầu `bla` hoặc sản phẩm chứa "beta-lactamase" là BETA-LACTAM; chứa "chloramphenicol",
"florfenicol", `cat`, `cml`, `flo` là PHENICOL; chứa "sulfonamide", `sul1`, `sul2`, `sul3` là SULFONAMIDE; chứa "tetracycline" hoặc tên bắt đầu `tet` là
TETRACYCLINE. Bộ gen **có chú giải** khi BV-BRC trả về ít nhất một bản ghi Antibiotic Resistance cho nó. Mỗi bộ gen có chú giải cho bốn ô lớp (có hay không).

| Mã | Dự đoán | Tin |
|---|---|---|
| GN1 | Trên các bộ gen có chú giải, hai bên khớp ít nhất 95 phần trăm số ô lớp | 60 |
| GN2 | Trong các ô lệch, phía gọi "có" nhiều hơn là phép của em (ít nhất 60 phần trăm số ô lệch) | 65 |
| GN3 | Khớp của lớp SULFONAMIDE và TETRACYCLINE cao hơn khớp của BETA-LACTAM (hai lớp đầu khớp cao hơn ít nhất 2 điểm phần trăm) | 50 |

Quy tắc rỗng: cả ba cần ít nhất 300 bộ gen có chú giải; GN2 cần ít nhất 30 ô lệch.

Quy tắc đọc: GN1 đạt thì phép tìm của em khớp một chú giải độc lập và bài được nói thế; GN1 trượt thì bài phải báo mức khớp thật và coi kết quả gene là
phụ thuộc công cụ. GN2 cho biết lệch nghiêng về phía nào: nếu phép của em gọi "có" nhiều hơn thì hoặc em nhạy hơn, hoặc em gọi nhầm, và đêm sau phải tách
hai khả năng ấy bằng chính MIC.

## Điều không được nói

BV-BRC không phải chân lý: chú giải của họ cũng là đường ống tự động, có thể thiếu gene mới hoặc gọi theo ngưỡng khác. Khớp cao không chứng minh phép của
em đúng, chỉ chứng minh hai đường ống độc lập đồng ý. Lệch không chứng minh bên nào sai.

## Sửa đổi trước khi chấm (giờ thật in ở console ngay trên dòng này; chưa tính một con số khớp nào)

Hai điều lộ ra khi lấy dữ liệu, cả hai đều về **chú giải của BV-BRC**, không phải về kết quả:

1. **Lỗi truy vấn của em.** Lọc `eq(property,Antibiotic%20Resistance)` không có dấu ngoặc kép trả về **không dòng nào** mà không báo lỗi; phải viết
   `eq(property,%22Antibiotic%20Resistance%22)`. Lần lấy đầu vì thế ghi cả 791 bộ gen là "không có chú giải". Tệp sai ấy được giữ lại tên
   `gn_sp_gene_LOI_thieu_ngoac_kep.csv`.
2. **Chú giải ấy trộn hai thứ khác nhau.** Trong 597 dòng kháng thuốc của ba bộ gen thử (590.12893, 590.12900, 590.17313 — ba bộ gen cohort em đã phân
   tích ở các đêm trước, nên em khai là đã nhìn), nguồn CARD chiếm 345 dòng và PATRIC 231 dòng: đó là bộ resistome rộng, gồm bơm tống và gene điều hoà có
   ở hầu như mọi bộ gen. Chỉ 21 dòng nguồn **NDARO** là gene mắc phải, đúng loại mà phép tìm của bài gọi. Trường `gene` trống ở cả 597 dòng, nên tên gene
   phải đọc từ trường `product`.

Vì vậy, trước khi chấm, em sửa định nghĩa: **chỉ dòng nguồn NDARO** được so, và lớp đọc từ `product` theo các mẫu: "beta-lactamase" hay "Class [ABCD]
beta-lactamase" là BETA-LACTAM; "chloramphenicol", "florfenicol", "phenicol" là PHENICOL; "Dihydropteroate synthase" hay "Sulfonamide" là SULFONAMIDE;
"Tetracycline" là TETRACYCLINE. Một bộ gen tính là **có chú giải** khi BV-BRC trả về ít nhất một dòng kháng thuốc bất kể nguồn (chứng tỏ đường ống của họ
đã chạy trên bộ gen ấy), còn so sánh lớp thì chỉ dùng dòng NDARO; như thế "không có dòng NDARO" nghĩa là "không có gene mắc phải", một thông tin thật, chứ
không lẫn với "chưa chú giải". Ba dự đoán và mức tin giữ nguyên.
