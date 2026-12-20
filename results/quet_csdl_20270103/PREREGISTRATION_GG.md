# Tiền đăng ký đêm thứ bốn mươi sáu: quét mọi bộ gen Salmonella có kháng sinh đồ phòng thí nghiệm trên BV-BRC

Viết ngày 11/12/2026, khoảng 19 giờ 20, **trước khi** lấy metadata của 24.002 bộ gen Salmonella mang bằng chứng "AMR Panel" trên BV-BRC (em mới chỉ
đếm số bản ghi) và trước khi chạy bất kỳ phép tìm chuỗi hay cặp nào trên chúng.

## Điều em đã biết

Một dự án (PRJNA292661) có một bộ 13 lượt bị xoay (bộ gen lệch khỏi chủng, sinh ô sai) và sáu cặp gần nhau chỉ tráo nhãn serovar (gene vẫn khớp kháng
sinh đồ của chính bản ghi). Cohort ngoài 2.518 bộ gen là một phần của 24.002 bộ gen này; em biết trạng thái lệch của chúng.

## Định nghĩa

Bản ghi: bộ gen BV-BRC chi Salmonella có `antimicrobial_resistance_evidence` là "AMR Panel", có một số SRA dạng SRR, ERR hoặc DRR, có serovar ghi và có
ST. Thứ tự: theo tiền tố rồi số của lượt chạy đầu tiên trong trường SRA. Hai bản ghi **liền nhau** khi đứng kế nhau trong thứ tự ấy và số lượt chạy cách
nhau không quá 5. Chuẩn hóa serovar như đợt GD. Serovar của ST: serovar ghi chiếm ít nhất 80 phần trăm trong ít nhất 5 bản ghi khác cùng ST. **Trái
MLST**: phân giải được và serovar ghi khác serovar của ST. Chuỗi chặt: từ ba bản ghi liền nhau trở lên mà serovar của ST ở mỗi bản ghi (trừ bản cuối)
trùng serovar ghi của bản kế tiếp và khác serovar ghi của chính nó. Cặp trao đổi: hai bản ghi trái MLST cách nhau không quá 5 vị trí (trong chuỗi liền
nhau) mà serovar của ST bên này trùng serovar ghi bên kia và ngược lại. Bộ đã biết: các bản ghi của SRR3664702 tới SRR3664714.

| Mã | Dự đoán | Tin |
|---|---|---|
| GG0 | Phép quét tìm lại ít nhất 5 liên kết của bộ đã biết (phép kiểm công cụ) | 80 |
| GG1 | Tỉ lệ trái MLST trong các bản ghi phân giải được nằm trong 0,5 tới 3 phần trăm | 60 |
| GG2 | Ngoài bộ đã biết, có ít nhất một chuỗi chặt từ ba bản ghi | 45 |
| GG3 | Ngoài sáu cặp đã biết, số cặp trao đổi vượt kỳ vọng khi xáo kiểu bộ gen giữa các bản ghi trái MLST (2.000 lần), p một phía dưới 0,01 | 65 |

Quy tắc rỗng: GG1 tới GG3 cần ít nhất 5.000 bản ghi phân giải được. GG0 cần bộ đã biết có trong dữ liệu.

Quy tắc đọc: GG0 trượt thì phép quét không đáng tin, GG1 tới GG3 chỉ là mô tả. GG2 đạt thì mỗi chuỗi mới sẽ được kiểm bằng kháng sinh đồ (gene đi theo
bản ghi kế tiếp hay chính nó) trong một tiền đăng ký riêng, trước khi gọi đó là phép xoay.

## Điều không được nói

Bản ghi trái MLST không chứng minh nhầm mẫu; cặp trao đổi hay chuỗi chỉ là ứng viên. Đêm 44 cho thấy cặp trao đổi có thể chỉ là tráo nhãn.
