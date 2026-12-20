# Chốt trước, đợt FL (22/12/2026): lặp lại phép soi đọc thô trên cohort ngoài

Viết **trước khi** thấy kết quả của đợt FG, FH, FJ (cohort nội bộ), để kết quả nội bộ không kéo lệch dự đoán ở đây.

## Câu hỏi

Đợt FG hỏi ở cohort nội bộ một serovar rằng gene kháng của ô bị bỏ sót có nằm trong đọc thô không. Đợt này hỏi cùng câu ấy ở cohort ngoài, sáu serovar,
trên những bộ gen bị bỏ sót **không mang một allele kháng nào**, là nhóm mà đợt FK (phần khám phá) thấy ngắn hơn sinh đôi 56 kb.

## Đơn vị, kèm dòng chứng minh dữ liệu có đủ

- **25 ô bỏ sót trên 13 bộ gen** ngoài không mang allele nào (`danh_sach_ngoai.csv`), sáu serovar.
- **10 đối chứng dương** (luật gọi kháng đúng, hạt giống 2027) và **13 đối chứng âm** (sinh đôi cùng serovar, tập allele rỗng, nhãn không kháng cho chính
  thuốc bị bỏ sót).
- 11 trong 36 bộ gen thiếu mã SRA trong siêu dữ liệu đã lưu; lượt đọc sẽ được tra trên ENA theo mã BioSample. Bộ gen nào không tra được lượt đọc thì bị
  loại và ghi tên.

## Định nghĩa

Giống hệt bản chốt `PREREGISTRATION_FG_FH_FJ.md`: cơ sở gene, 800.000 đọc đầu, k-mer 31, ngưỡng 15 trên 70, chuẩn hóa theo mdsA và mdsB, ngưỡng có mặt
0,2 với 10 đọc, ngưỡng vết 0,01 tới 0,2 với 3 đọc.

## Luật rỗng

Cần **từ 10** bộ gen bị bỏ sót phân tích được (có lượt đọc và từ 50 đọc ủng hộ mdsA cộng mdsB). Dưới ngưỡng thì FL1 và FL2 không phải phép thử.

## Dự đoán

1. **FL1 (tin 65)**: **Dưới một phần tư** số ô bỏ sót có gene thuộc lớp của thuốc ấy có mặt trong đọc thô.
2. **FL2 (tin 60)**: **Nhiều nhất 2** trong 13 bộ gen bị bỏ sót có bất kỳ gene nào của bốn lớp có mặt trong đọc thô.
3. **FL3 (tin 80)**: **Mọi** đối chứng dương có họ gene mà luật dùng ở độ phủ tương đối từ 0,5.
4. **FL4 (tin 75)**: **Không** đối chứng âm nào có gene thuộc lớp của thuốc ấy có mặt trong đọc thô.

## Không được nói gì

Như bản chốt của đợt FG: gene vắng trong đọc thô không chứng minh mất plasmid; nó chỉ loại giả thuyết đánh rơi khi lắp ráp.
