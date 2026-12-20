# Tiền đăng ký bổ sung đêm thứ bốn mươi hai, đợt GC: kháng sinh đồ có đi theo phép xoay không

Viết ngày 11/12/2026, khoảng 22 giờ 15, **trước khi** lấy kháng sinh đồ của bốn bản ghi ngoài cohort trong bộ 13 lượt (590.12892, 590.12894,
590.12897, 590.12898). Các bản ghi này không có trong bảng nhãn của cohort ngoài; không tệp nào trên máy chứa kháng sinh đồ của chúng.

## Điều em đã biết

Kiểu hình bảy thuốc của các bản ghi cohort trong bộ (590.12893 nhạy hết; 590.12899 nhạy; 590.12900 kháng ampicillin và tetracycline; 590.12895,
590.12896, 590.12901, 590.12902, 590.12903 nhạy hết theo `part_fu_lech_mot_console.txt`), và gene của bộ gen cohort (590.12893 mang blaCMY-2, sul2,
tet(A); 590.12899 mang aac(3)-IId, aadA1, blaTEM-1, tet(A)). Phép xoay nói bộ gen gắn với lượt k là của chủng ở lượt k cộng 1, nên kiểu gene của bộ gen
590.12893 phải giải thích kiểu hình của bản ghi 590.12894.

| Mã | Dự đoán | Tin |
|---|---|---|
| GC1 | BV-BRC có kháng sinh đồ phòng thí nghiệm cho 590.12894, và nó kháng ampicillin, tetracycline, và ceftriaxone hoặc cefoxitin | 50 |
| GC2 | Trong các cặp (bộ gen cohort ở lượt k, bản ghi ở lượt k cộng 1) của bộ, ở các ô thuốc mà kiểu hình của bản ghi k và bản ghi k cộng 1 khác nhau, luật gene áp lên bộ gen k khớp bản ghi k cộng 1 ở nhiều ô hơn khớp bản ghi k | 75 |

Luật gene là luật của cohort ngoài (danh mục `cat_noi`, như đợt FU). Chỉ dùng bảy thuốc chính. GC2 không mù hẳn: hai cặp 590.12899 sang 590.12900 và
590.12900 sang 590.12901 đã được thấy, góp bốn ô ủng hộ; phần mới là các cặp có bản ghi ngoài cohort.

Quy tắc rỗng: GC1 là không phải phép thử nếu BV-BRC không có kháng sinh đồ phòng thí nghiệm cho 590.12894 với ít nhất ampicillin và tetracycline. GC2 cần
ít nhất bốn ô khác nhau giữa hai bản ghi.
