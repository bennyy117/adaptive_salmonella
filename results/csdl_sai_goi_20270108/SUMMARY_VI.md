# Đêm thứ năm mươi mốt: ngoài cohort, bản ghi trái MLST có hay mang ô sai hơn không

Tiền đăng ký: `PREREGISTRATION_GL.md` (22:51 giờ máy) kèm một sửa đổi lúc 22:53, trước khi em xem bất kỳ kiểu gene, kiểu hình hay ô sai nào, để thêm 1.600
bản ghi đối chứng vì chỉ 443 trong 1.207 bản ghi đầu có kiểu hình đủ năm thuốc. Chấm: `part_gl_console.txt`.

## Cách làm

Quần thể là các bản ghi phân giải được của phép quét đêm 46 **không thuộc cohort ngoài** của bài. Nhóm trái gồm mọi bản ghi trái MLST (407 bản ghi). Nhóm
đối chứng là 2.400 bản ghi khớp MLST bốc ngẫu nhiên. Kiểu gene lấy bằng phép tìm gene nhanh: tỉ lệ k-mer 31 của từng allele AMRFinderPlus có mặt trong bản
lắp ráp, ngưỡng 0,5, rồi luật bảy thuốc theo lớp như đợt GE. Phép nhanh này đã được đối chiếu với phép tìm cửa sổ 100 base của bài trên 76 bộ gen đã quét
ở các đêm 44 tới 49: **khớp 380 trên 380 ô lớp** ở ngưỡng 0,3 và 0,5 (`results/kiem_gene_nhanh/kiem_console.txt`).



## Ba dự đoán, một sai

| Mã | Dự đoán | Tin | Kết quả | Số thật |
|---|---|---|---|---|
| GL1 | Bản ghi trái hay có ô sai hơn: tỉ số chênh ít nhất 2, p dưới 0,01 | 55 | **TRƯỢT** | 40/180 so với 98/756; tỉ số chênh 1,92; p 0,0017 |
| GL2 | Vẫn thế sau khi bỏ ba dự án có sự cố: tỉ số chênh ít nhất 1,5, p dưới 0,05 | 45 | ĐẠT | 34/136 so với 78/488; tỉ số chênh 1,75; p 0,0124 |
| GL3 | Trong các ô sai, phần báo nhầm ở nhóm trái lớn hơn | 45 | ĐẠT | 29,4 so với 8,9 phần trăm; tỉ số chênh 4,28; p 0,0001 |

## Đọc kết quả

**Liên hệ có ngoài cohort, nhưng yếu hơn trong cohort.** Đợt FU ở đêm 40 thấy bản ghi trái serovar dày gấp khoảng bảy lần ở bộ gen có ô sai trong cohort
ngoài. Ngoài cohort, trên 936 bản ghi có kháng sinh đồ đủ năm thuốc, chênh lệch chỉ còn 1,92 lần: 22,2 phần trăm bản ghi trái có ít nhất một ô sai so với
13,0 phần trăm ở đối chứng. Em đã đặt ngưỡng 2 lần trước khi mở dữ liệu nên GL1 tính là **trượt**, dù p một phía là 0,0017. Bài phải nói đúng như vậy:
chiều lặp lại và có ý nghĩa thống kê, độ lớn thì nhỏ hơn mức em đoán.

**Không phải chỉ do ba sự cố đã biết.** Bỏ hết bản ghi của PRJNA292661, PRJNA284276 và PRJNA817369, liên hệ vẫn còn: 25,0 so với 16,0 phần trăm, tỉ số
chênh 1,75, p 0,0124.

**Kiểu sai khác hẳn nhau.** Đây là kết quả mạnh nhất của đêm. Trong các ô sai, nhóm trái có 30 ô báo nhầm trên 102 ô (29,4 phần trăm), đối chứng chỉ 11
trên 124 (8,9 phần trăm), tỉ số chênh 4,28, p 0,0001. Nghĩa là bản ghi trái serovar không chỉ sai nhiều hơn, mà sai **theo chiều bộ gen mang gene mà kiểu
hình không thể hiện**, đúng chiều của giả thuyết "bộ gen được giải trình tự không phải chủng đã được thử thuốc".

**Mô tả hậu nghiệm (không phải phép thử), `part_gl_hau_nghiem_console.txt`.** Chất lượng bản lắp ráp hai nhóm như nhau (trung vị 4,84 triệu so với 4,87
triệu k-mer), nên liên hệ không phải do bản lắp ráp của nhóm trái kém hơn. Ước lượng thô phần đóng góp của bản ghi trái vào tổng số bản ghi có ô sai trong
quần thể, với tỉ lệ trái 2,85 phần trăm, chỉ khoảng 2 phần trăm: chuyện này **có thật nhưng không giải thích phần lớn** tàn dư của cơ sở dữ liệu công khai.

## Hai lỗi mã đã khai

1. Lần chấm đầu phủ định một cột bool đang ở kiểu object (`~` trên object cho −1 và −2, đều là "thật"), nên mẫu số của cả hai nhóm thành tổng số bản ghi.
   Console sai giữ ở `part_gl_console_LOI_phu_dinh_cot_object.txt`.
2. Mô tả hậu nghiệm đọc khoá bộ gen thành số thực nên mất 101 bản ghi có khoá tận cùng bằng số không; đã đọc lại bằng chuỗi (bẫy cũ của dự án).

## Số liệu

Quần thể ngoài cohort, phân giải được: 13.080 bản ghi; trái 407; đối chứng bốc ngẫu nhiên 2.400 (800 hạt 2026 cộng 1.600 hạt 2027 thêm trước khi so). Có
kháng sinh đồ đủ năm thuốc và quét được gene: 180 trái, 756 đối chứng.
