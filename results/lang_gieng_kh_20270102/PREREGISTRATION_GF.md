# Tiền đăng ký đêm thứ bốn mươi lăm: trong dự án FDA, bộ gen có ô sai có khớp kháng sinh đồ của lượt chạy bên cạnh không

Viết ngày 11/12/2026, khoảng 21 giờ 20, **trước khi** lấy kháng sinh đồ của các bản ghi ngoài cohort quanh các lượt chạy được xét, và trước khi so kiểu
gene của bất kỳ bộ gen cohort nào trong PRJNA292661 với kháng sinh đồ của lượt bên cạnh.

## Câu hỏi

Phép so serovar chỉ thấy lệch khi hai mẫu khác serovar. Một phép thử không dùng serovar: bộ gen có ô sai có khớp trọn kháng sinh đồ của lượt chạy liền kề
(trước hoặc sau trong thứ tự lượt chạy của dự án) hơn mức cơ hội không. Ở bộ 13 lượt bị xoay, câu trả lời là có (GC); ở sáu cặp tráo nhãn, gene khớp
chính bản ghi (GE). Em kỳ vọng thấp vì GA không thấy dấu láng giềng ở bản ghi lệch serovar.

## Định nghĩa

Bộ gen xét: bộ gen của cohort ngoài có lượt chạy trong PRJNA292661, ngoài bộ 13 lượt, có ít nhất một ô sai của luật (nhóm "có ô sai"); và 100 bộ gen
cohort cùng dự án không có ô sai, bốc ngẫu nhiên với hạt 2026 (đối chứng). Kiểu gene: luật của cohort ngoài (`cat_noi`) trên họ gene AMRFinderPlus, bảy
thuốc chính. Kháng sinh đồ của một lượt chạy: nhãn của cohort nếu bản ghi thuộc cohort, nếu không thì kháng sinh đồ phòng thí nghiệm của BV-BRC (đọc MIC
theo điểm gãy CLSI, gộp trung gian vào kháng, như đợt GC). **Khớp**: kiểu gene trùng kháng sinh đồ ở mọi thuốc cả hai cùng có, và có ít nhất năm thuốc
như vậy. Láng giềng: lượt gần nhất mỗi phía trong thứ tự số lượt chạy của dự án mà có kháng sinh đồ. Cơ hội: f là tỉ lệ lượt chạy có kháng sinh đồ trong
12 lượt mỗi phía (trừ chính nó) mà kháng sinh đồ khớp kiểu gene; p bằng 1 trừ (1 trừ f) mũ số láng giềng. Phép thử: đuôi trên Poisson nhị thức.

| Mã | Dự đoán | Tin |
|---|---|---|
| GF1 | Ở nhóm có ô sai, số bộ gen khớp kháng sinh đồ của một láng giềng vượt kỳ vọng cơ hội, p một phía dưới 0,05 | 35 |
| GF2 | Ở đối chứng, số khớp láng giềng nằm trong 0,7 tới 1,3 lần kỳ vọng (mô hình hiệu chuẩn) | 55 |

Quy tắc rỗng: GF1 cần ít nhất 10 bộ gen có ô sai đủ điều kiện (có ít nhất một láng giềng có kháng sinh đồ); GF2 cần ít nhất 50 đối chứng đủ điều kiện.

Quy tắc đọc: GF1 đạt mà GF2 đạt thì có lệch bộ gen ngoài bộ 13 lượt mà phép so serovar không thấy; GF1 trượt thì bộ 13 lượt là lệch bộ gen duy nhất
nhìn thấy được trong phần dự án mà cohort phủ. Phép thử này nhạy với báo nhầm (kiểu gene có gene kháng) hơn với bỏ sót (kiểu gene nhạy hết khớp phần lớn
láng giềng nhạy), và mô hình cơ hội đã tính điều đó.

## Điều không được nói

Khớp láng giềng không chứng minh lệch mẫu; một chủng kháng giống hệt ở lượt bên cạnh cũng cho khớp. Không có xác nhận phòng thí nghiệm.
