# Tiền đăng ký đêm thứ bốn mươi bảy: ba ứng viên của phép quét có phải lệch bộ gen không

Viết ngày 11/12/2026, khoảng 19 giờ 45, **trước khi** lấy kháng sinh đồ của các bản ghi ngoài cohort (590.17313, 590.12690, 590.12692 và các bản ghi
PRJNA817369 trong cặp trao đổi) và trước khi tìm gene trên bản lắp ráp của chúng.

## Điều em đã biết

Từ cohort: 590.12643 (ghi Heidelberg, bộ gen IIIa ST869, không có gene nào) kháng sulfisoxazole, tetracycline và gentamicin; 590.12691 (ghi Saintpaul,
bộ gen ST19 Typhimurium, mang sul2 và tet(A) ở mức dưới một bản sao) nhạy với mọi thuốc được thử. Từ phép quét: 590.17313 (ghi IIIa) có bộ gen ST15
Heidelberg; 590.12692 (ghi Typhimurium) có bộ gen ST13 Agona; lô PRJNA817369 có 31 cặp trao đổi. Đêm 44: sáu cặp của dự án FDA là tráo nhãn.

## Phương pháp

Kháng sinh đồ và luật gene như đợt GE (MIC đọc theo điểm gãy CLSI, gộp trung gian; gene tìm trên bản lắp ráp bằng cửa sổ 100 base bước 5 với cơ sở dữ liệu
của phép tìm đọc thô; luật bảy thuốc theo lớp và họ AmpC). Với 590.12643 và 590.12691, dùng allele AMRFinderPlus của cohort.

| Mã | Dự đoán | Tin |
|---|---|---|
| GH1 | Bộ gen của 590.17313 mang ít nhất một gene lớp SULFONAMIDE và một gene lớp TETRACYCLINE (tức bộ gen Heidelberg ở lượt bên cạnh giải thích ô bỏ sót của 590.12643) | 45 |
| GH2 | Bản ghi 590.12692 kháng cả sulfisoxazole và tetracycline (tức sul2 và tet(A) của bộ gen ở lượt trước giải thích nó, như phép xoay) | 50 |
| GH3 | Ở các cặp trao đổi của PRJNA817369, tại các ô thuốc mà hai bản ghi trong cặp khác kiểu hình, gene của mỗi bộ gen khớp kiểu hình của chính bản ghi nhiều lần hơn khớp bản ghi kia (tức xáo nhãn, không phải xáo bộ gen) | 50 |

Quy tắc rỗng: GH1 cần bản lắp ráp của 590.17313; GH2 cần kháng sinh đồ của 590.12692 có cả hai thuốc; GH3 cần ít nhất sáu ô khác nhau.

Quy tắc đọc: GH1 đạt thì một ô bỏ sót trống gene của cohort ngoài được giải thích bằng một cặp bộ gen tráo nhau cạnh nhau; GH2 đạt thì một bộ gen báo nhầm
được giải thích bằng một chuỗi lệch bộ gen; GH3 trượt (gene khớp bản kia nhiều hơn) thì PRJNA817369 là một sự cố xáo bộ gen lớn.

## Điều không được nói

Không có xác nhận phòng thí nghiệm. Khớp gene với kháng sinh đồ của bản ghi bên cạnh là bằng chứng từ dữ liệu công khai, không phải bằng chứng ở bước nào.

## Sửa đổi trước khi chấm (11/12/2026, khoảng 20 giờ 10, trước khi mở kháng sinh đồ hay gene nào của các bộ gen này)

Phép tính lại độc lập của đêm 46 lộ ra một lỗi đọc ST (bỏ sót các ST ghi ở dạng số trơn). Sau khi sửa và chấm lại đêm 46, PRJNA817369 còn **10** cặp
trao đổi, không phải 31 như chữ ở trên (con số 31 đến từ lần chấm lỗi). GH3 dùng danh sách cặp của lần chấm đã sửa (`gh_cap_prjna817369.csv`, được tính
lại khi chạy `gh_lay.py`). Lần lấy dữ liệu đầu, dùng danh sách lỗi, đã bị dừng giữa chừng và không được dùng (`gh_lay_console_lan1_dung_giua_chung.txt`).
GH1, GH2 và mọi quy tắc khác giữ nguyên.
