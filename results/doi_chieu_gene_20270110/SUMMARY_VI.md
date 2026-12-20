# Đêm thứ năm mươi ba: phép tìm gene của bài so với chú giải độc lập của BV-BRC

Tiền đăng ký: `PREREGISTRATION_GN.md` (23:11 giờ máy) kèm một sửa đổi lúc 23:17, viết trước khi tính bất kỳ con số khớp nào. Chấm: `part_gn_console.txt`.

## Vì sao đêm này cần thiết

Mọi kết quả gene của bài đều do phép tìm của em sinh ra: danh mục tĩnh với cửa sổ 100 base, và từ đêm 51 là phép tìm nhanh theo tỉ lệ k-mer của allele.
Hai phép ấy khớp nhau 380 trên 380 ô lớp, nhưng cả hai đều của em. Người phản biện sẽ hỏi: nếu một đường ống khác chạy trên chính những bộ gen ấy thì có
ra cùng kết quả không. BV-BRC có sẵn chú giải gene kháng thuốc do đường ống của họ chạy, nên đêm nay đối chiếu hai bên trên 917 bộ gen của đêm 51.

## Ba dự đoán, một sai, một không phải phép thử

| Mã | Dự đoán | Tin | Kết quả | Số thật |
|---|---|---|---|---|
| GN1 | Khớp ít nhất 95 phần trăm số ô lớp | 60 | ĐẠT | **3.666 trên 3.668 ô, 99,95 phần trăm** |
| GN2 | Trong ô lệch, phía gọi "có" nhiều hơn là phép của em | 65 | KHÔNG PHẢI PHÉP THỬ | chỉ 2 ô lệch, dưới ngưỡng 30 |
| GN3 | Hai lớp sulfonamide và tetracycline khớp cao hơn nhóm beta-lactam | 50 | **TRƯỢT** | beta-lactam khớp tuyệt đối nên không lớp nào cao hơn được |

Theo lớp: beta-lactam 917 trên 917, phenicol 917 trên 917, tetracycline 917 trên 917, sulfonamide 915 trên 917.

## Hai ô lệch là cùng một chuyện

Cả hai (590.12302 và 590.12603, dự án PRJNA292666) mang đảo kháng thuốc quen thuộc của Typhimurium DT104: blaPSE, floR, tet(G), aadA và sul1. Ba gene đầu
hai bên đều gọi có, tỉ lệ k-mer bằng 1,00. Riêng **sul1 chỉ có 0,442 tỉ lệ k-mer** trong cả hai bản lắp ráp, tức khoảng 390 base của một gene dài chừng
840 base, dấu hiệu gene bị cắt ở mép contig. Phép của em đòi một nửa nên nói không; đường ống của BV-BRC nói có. Không bên nào sai: hai ngưỡng khác nhau
trên cùng một mảnh gene.

Hậu nghiệm (`part_gn_hau_nghiem2_console.txt`): cả hai bản ghi đều thuộc **nhóm đối chứng** của đêm 51, serovar khớp MLST, và cả hai thật sự kháng
sulfisoxazole (MIC trên 256). Vậy gene bị cắt ấy tạo ra hai ô bỏ sót thật trong tàn dư, và nguyên nhân là **bản lắp ráp đứt gene**, không phải siêu dữ
liệu sai. Đây là một nguyên nhân mới, được một đường ống độc lập xác nhận.

## Sửa đổi đã khai

Truy vấn đầu tiên lọc `eq(property,Antibiotic%20Resistance)` không có dấu ngoặc kép, trả về không dòng nào mà không báo lỗi, nên 791 bộ gen bị ghi nhầm là
"không có chú giải"; tệp sai giữ ở `gn_sp_gene_LOI_thieu_ngoac_kep.csv`. Khi lấy lại, chú giải kháng thuốc của BV-BRC hoá ra trộn ba nguồn: CARD và PATRIC
là resistome rộng (bơm tống, gene điều hoà, có ở hầu như mọi bộ gen), chỉ NDARO là gene mắc phải. Em sửa định nghĩa để chỉ so dòng NDARO, viết rõ trong
tiền đăng ký trước khi tính con số nào. Trong 176.151 dòng kháng thuốc lấy về, 6.064 dòng là NDARO.

## Ảnh hưởng tới bản thảo

Bài được quyền nói: trên 917 bộ gen, phép tìm gene của bài khớp 99,95 phần trăm số ô lớp với chú giải của một đường ống độc lập, và hai ô lệch duy nhất là
một gene sul1 bị cắt ở mép contig. Không được nói BV-BRC là chân lý, cũng không được nói khớp cao chứng minh phép của em đúng.
