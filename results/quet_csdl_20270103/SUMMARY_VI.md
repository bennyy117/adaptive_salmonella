# Đêm thứ bốn mươi sáu (03/01/2027): quét 24.002 bộ gen có kháng sinh đồ trên BV-BRC, thấy thêm một chuỗi và các cặp trao đổi

Chốt trước: `PREREGISTRATION_GG.md`. **4 dự đoán, 4 phép thử thật, 0 sai.**

## Khai báo trước: một lỗi mã đã sửa

Lần chấm đầu bỏ sót 6.284 bản ghi mà BV-BRC ghi ST ở dạng số trơn ("414", không có tiền tố "MLST..."), vì biểu thức chính quy đòi một dấu chấm trước
số. Phép tính lại độc lập của verify lộ ra chỗ lệch. Em sửa cách đọc ST rồi chấm lại; kết quả lần đầu được giữ ở `part_gg_console_LOI_bo_ST_so_tran.txt`
và `gg_ban_ghi_LOI_bo_ST_so_tran.csv`. Cả bốn dự đoán đạt ở cả hai lần; các con số dưới đây là của lần chấm đã sửa.

## Kết quả chính, một đoạn

Trong 24.002 bộ gen Salmonella mang bằng chứng kháng sinh đồ phòng thí nghiệm trên BV-BRC, 16.976 có số lượt chạy, serovar ghi và ST; 14.933 phân giải
được. Phép quét tìm lại bộ 13 lượt bị xoay (11 trên 12 liên kết, GG0), tỉ lệ trái MLST là 2,85 phần trăm (426 trên 14.933, GG1), có **một chuỗi chặt mới**
ba bản ghi (SRR3330386 tới SRR3330388, PRJNA284276, năm 2011; GG2), và **14 cặp trao đổi** ngoài bộ xoay và sáu cặp đã biết, so với trung bình 0,62 khi
xáo kiểu bộ gen (GG3, p dưới 0,0005). Mười trong 14 cặp nằm ở **dự án PRJNA817369** (chủ yếu Agona với Enteritidis, và Typhimurium với Enteritidis); 51
trên 249 bản ghi của dự án ấy trái MLST (mô tả, hậu nghiệm).

## Từng dự đoán

| Mã | Dự đoán | Tin | Kết quả |
|---|---|---|---|
| GG0 | Tìm lại ít nhất 5 liên kết của bộ đã biết | 80 | **Đạt**: 11 trên 12 |
| GG1 | Tỉ lệ trái MLST 0,5 tới 3 phần trăm | 60 | **Đạt**: 2,85 phần trăm |
| GG2 | Có chuỗi chặt mới từ ba bản ghi | 45 | **Đạt**: SRR3330386 tới 388 |
| GG3 | Cặp trao đổi vượt kỳ vọng xáo, p dưới 0,01 | 65 | **Đạt**: 14 so với 0,62 |

## Ba đầu mối (mô tả)

- **Chuỗi SRR3330386 tới 388** (590.12690 ghi I 4,5,12:r:-, bộ gen ST680 Saintpaul; 590.12691 ghi Saintpaul, bộ gen ST19 Typhimurium; 590.12692 ghi
  Typhimurium, bộ gen ST13 Agona). 590.12691 là một bộ gen báo nhầm của cohort (sul2, tet(A) ở mức dưới một bản sao, đêm 36).
- **Cặp SRR3136893 và SRR3136894**: 590.17313 ghi IIIa, bộ gen ST15 Heidelberg; 590.12643 ghi Heidelberg, bộ gen ST869 IIIa. 590.12643 là một bộ gen Z của
  cohort (kháng FIS, TET, GEN mà không có gene). Đây là láng giềng `18:z4,z23:-` mà đợt GA3 chấm trượt theo chữ.
- **Mười cặp ở PRJNA817369**: cần biết đó là xáo nhãn hay xáo bộ gen.

## Điều không được nói

Cặp và chuỗi chỉ là ứng viên; đêm 44 đã cho thấy cặp trao đổi có thể chỉ là tráo nhãn.

## Bước tiếp

Kiểm ba đầu mối bằng kháng sinh đồ và gene (đêm 47, `results/kiem_ung_vien_20270104`).

## Tính lại độc lập

`code/gr1_catalog/verify.py` (khối của đêm 46 và 47 đã chèn vào) chạy **1.091 phép kiểm** và in `TAT CA KHOP`
(`results/kiem_ung_vien_20270104/verify_console.txt`). Chính phép tính lại độc lập của đêm 46 đã bắt được lỗi đọc ST.
