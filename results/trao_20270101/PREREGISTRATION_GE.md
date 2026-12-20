# Tiền đăng ký đêm thứ bốn mươi bốn: kháng sinh đồ có đi theo sáu cặp tráo không

Viết ngày 11/12/2026, khoảng 21 giờ, **trước khi** lấy kháng sinh đồ phòng thí nghiệm và bản lắp ráp của 12 bản ghi trong sáu cặp tráo của đêm 43, và
trước khi chạy phép tìm gene trên bản lắp ráp.

## Điều em đã biết

Sáu cặp (A, B) trong PRJNA292661 mà kiểu ST của A là serovar ghi của B và ngược lại: N29354 và N29359, N32762 và N32764, N37919 và N37920, N55860 và
N55867, N55863 và N55864, N58646 và N58647 (`results/quet_du_an_20261231/part_gd_hau_nghiem_console.txt`). Ba bản ghi trong số này thuộc cohort
ngoài (590.14503 là N32762, 590.15129 là N37920, 590.16835 là N55863); em đã thấy kiểu hình bảy thuốc và allele của chúng. Em chưa thấy kháng sinh đồ
của chín bản ghi kia, và chưa thấy gene của bộ gen nào trong sáu cặp theo phép tìm mới.

## Phương pháp

Bản ghi BV-BRC của mỗi lượt chạy lấy theo số SRA (`gd_bvbrc_theo_sra.csv`). Kháng sinh đồ: các dòng "Laboratory Method" của BV-BRC; nếu trường kháng
hay nhạy trống thì đọc MIC theo điểm gãy CLSI mà NARMS dùng, gộp trung gian vào kháng (ampicillin từ 16, amoxicillin clavulanate từ 16, ceftriaxone từ
2, cefoxitin từ 16, chloramphenicol từ 16, sulfisoxazole từ 512, tetracycline từ 8). Gene: cắt mỗi contig của bản lắp ráp thành cửa sổ 100 base, bước
5 base, chấm từng cửa sổ như một đọc bằng đúng cơ sở dữ liệu và ngưỡng của phép tìm đọc thô (AMRFinderPlus, k bằng 31, 15 trên 70 k-mer); một họ gene
có mặt khi số cửa sổ ủng hộ đạt ít nhất một nửa số cửa sổ kỳ vọng theo độ dài trung vị của họ. Luật gene cho bảy thuốc: mọi họ lớp BETA-LACTAM cho
ampicillin; họ AmpC (blaCMY, blaFOX, blaDHA, blaACC, blaMOX, blaACT, blaMIR) cho amoxicillin clavulanate và cefoxitin; họ AmpC hoặc họ có phân lớp
CEPHALOSPORIN cho ceftriaxone; lớp PHENICOL cho chloramphenicol; lớp SULFONAMIDE cho sulfisoxazole; lớp TETRACYCLINE cho tetracycline.

Ô khác nhau: một thuốc mà kiểu hình của A và B đều có và khác nhau. Với mỗi ô, xét luật gene trên bộ gen của A (so với kiểu hình của A và của B) và trên
bộ gen của B (so với kiểu hình của B và của A).

| Mã | Dự đoán | Tin |
|---|---|---|
| GE1 | Ở các ô khác nhau, luật gene trên bộ gen của một bản ghi khớp kiểu hình của bản ghi kia trong cặp nhiều lần hơn khớp kiểu hình của chính nó | 75 |
| GE2 | Ít nhất 80 phần trăm các lần so ở ô khác nhau khớp bản ghi kia | 55 |

Quy tắc rỗng: GE1, GE2 cần ít nhất bốn ô khác nhau; nếu ít hơn, cả hai là không phải phép thử. Cặp nào thiếu kháng sinh đồ ở một bên thì không góp ô.

Quy tắc đọc: GE1 đạt thì các cặp tráo được xác nhận bằng một đường không dùng serovar, như đợt GC đã làm cho phép xoay. GE1 trượt thì các cặp ấy có thể
là lỗi định serovar chứ không phải tráo bộ gen.

## Điều không được nói

Kể cả khi đạt, đây là bằng chứng từ dữ liệu công khai, không phải xác nhận phòng thí nghiệm, và không cho biết đọc hay metadata đã lệch.
