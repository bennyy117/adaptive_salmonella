# Đêm thứ bốn mươi ba (31/12/2026): quét cả dự án FDA, phép quét tìm lại phép xoay, và thấy sáu cặp mẫu tráo nhau (mô tả, hậu nghiệm)

Chốt trước: `PREREGISTRATION_GD.md` (có một sửa đổi cho GD5, viết trước khi mở dữ liệu, kèm lý do). **5 dự đoán, 1 phép thử thật, 0 sai**: GD1 tới
GD4 là **không phải phép thử** vì chỉ 1.635 lượt chạy phân giải được bằng MLST, dưới ngưỡng 2.000 đã chốt (chỉ 1.730 trên 11.038 lượt có bản ghi
BV-BRC mang ST); GD5, phép kiểm công cụ, đạt.

## Kết quả chính, một đoạn

Phép quét tìm lại đúng bộ 13 lượt bị xoay (GD5: 11 trên 12 cặp lượt liền nhau có serovar của ST ở lượt trước trùng serovar ghi ở lượt sau; cặp còn lại
vướng ST1973 quá hiếm). Ngoài bộ ấy, các con số chỉ là mô tả: 43 trên 1.635 lượt (2,6 phần trăm) trái MLST, 32 lượt ngoài bộ đã biết; chúng dồn cụm
mạnh (15 trên 32 có một lượt trái MLST khác trong vòng hai vị trí, so với 2,33 khi hoán vị). Soi kỹ (hậu nghiệm), **sáu cặp lượt chạy gần nhau tráo
bộ gen cho nhau**: bộ gen của A là serovar ghi của B và ngược lại, trong vòng một tới năm vị trí. Một cặp là "chuỗi" ba lượt mà phép quét tìm thấy
(Reading và Derby, CVM N58646 và N58647), và hai cặp lồng nhau tạo thành một khối bốn mẫu bị đảo ngược thứ tự (CVM N55860 tới N55867). Nếu xáo kiểu bộ
gen giữa 43 lượt trái MLST, kỳ vọng chỉ 0,24 cặp như vậy (p dưới 0,0005); nếu dời các lượt ấy tới chỗ ngẫu nhiên, kỳ vọng 0,07. Cộng lại, 23 trên 43
lượt trái MLST của dự án là phép xoay hoặc tráo cục bộ.

## Từng dự đoán

| Mã | Dự đoán | Tin | Kết quả |
|---|---|---|---|
| GD1 | Tỉ lệ trái MLST 0,5 tới 3 phần trăm | 55 | Không phải phép thử (2,6 phần trăm, mô tả) |
| GD2 | Lượt trái MLST ngoài bộ dồn cụm, p dưới 0,01 | 45 | Không phải phép thử (15 so với 2,33, mô tả) |
| GD3 | Khớp láng giềng vượt cơ hội và vượt 1,5 lần tỉ số của đối chứng | 30 | Không phải phép thử (13 so với 6,27, tỉ số 2,07 so với 1,46 ở đối chứng, tức 1,42 lần) |
| GD4 | Có chuỗi chặt từ ba lượt ngoài bộ | 30 | Không phải phép thử (có một: SRR3932945 tới 947) |
| GD5 | Tìm lại bộ đã biết: ít nhất 9 trên 12 cặp, chuỗi ít nhất 5 lượt | 75 | **Đạt**: 11 trên 12, chuỗi dài nhất 7 lượt |

## Sáu cặp tráo ngoài bộ xoay (`part_gd_hau_nghiem_console.txt`)

| Lượt A (chủng, ghi, bộ gen) | Lượt B (chủng, ghi, bộ gen) | cách |
|---|---|---|
| SRR3665015 (N29354, IIIa, Kentucky) | SRR3665020 (N29359, Kentucky, IIIa) | 5 |
| SRR3665216 (N32762, Saintpaul, Kentucky) | SRR3665218 (N32764, Kentucky, Saintpaul) | 2 |
| SRR3665272 (N37919, Kentucky, Enteritidis) | SRR3665273 (N37920, Enteritidis, Kentucky) | 1 |
| SRR3932886 (N55860, Heidelberg, Enteritidis) | SRR3932889 (N55867, Enteritidis, Heidelberg) | 3 |
| SRR3932887 (N55863, Saintpaul, Enteritidis) | SRR3932888 (N55864, Enteritidis, Saintpaul) | 1 |
| SRR3932945 (N58646, Reading, Derby) | SRR3932946 (N58647, Derby, Reading) | 1 |

Ba bản ghi trong cohort của dự án nằm trong các cặp này (590.14503, 590.15129, 590.16835); đợt GA của đêm trước không thấy chúng vì nó chỉ xét láng
giềng liền kề và chỉ những bộ gen cohort.

## Điều không được nói

Mọi điều về tráo ở đây là hậu nghiệm và chưa có xác nhận phòng thí nghiệm; nó cũng chỉ thấy được khi hai mẫu tráo nhau khác serovar. Phép quét chỉ phủ
1.730 trên 11.038 lượt chạy (những lượt có bản ghi BV-BRC mang ST). Ngưỡng 2.000 lượt đã chốt không đạt, nên không con số nào ở GD1 tới GD4 được coi là
phép thử.

## Bước tiếp

Kiểm các cặp tráo bằng kháng sinh đồ như đợt GC, viết tiền đăng ký trước khi lấy kháng sinh đồ và gene của các bản ghi ngoài cohort trong sáu cặp.

## Tính lại độc lập

`code/gr1_catalog/verify.py` (khối của đêm này đã chèn vào) chạy **1.075 phép kiểm** sau đêm thứ bốn mươi bốn và in `TAT CA KHOP`
(`results/trao_20270101/verify_console.txt`).
