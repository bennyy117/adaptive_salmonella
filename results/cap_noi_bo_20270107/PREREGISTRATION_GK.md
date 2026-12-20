# Tiền đăng ký đêm thứ năm mươi: ở cohort nội bộ, ô bỏ sót trống allele có đứng cạnh một ô báo nhầm bù cho nó không

Viết ngày 11/12/2026 (giờ thật in ở dòng đầu của console khi viết tệp này), **trước khi** so số mẫu của các bộ gen báo nhầm nội bộ với số mẫu của 16 bộ
gen trống allele. Mọi dữ liệu cần dùng đã có trên máy (nhãn, gene, số mẫu NARMS); em chưa từng xếp hai nhóm này cạnh nhau theo số mẫu.

## Câu hỏi

Một cặp đổi bộ gen giữa hai mẫu cạnh nhau sinh ra một ô bỏ sót ở bên này (kháng mà không có gene) và một ô báo nhầm ở bên kia (có gene mà nhạy), cùng một
thuốc. Ở cohort nội bộ có 16 bộ gen trống allele bị bỏ sót và 7 bộ gen có ô báo nhầm (11 ô). Nếu một số ô bỏ sót là do đổi bộ gen với mẫu bên cạnh, một số
cặp như vậy phải đứng gần nhau theo số mẫu.

## Định nghĩa

M: 16 bộ gen trống allele có ô bỏ sót (nhóm A). F: 7 bộ gen nội bộ có ít nhất một ô báo nhầm (`results/doc_tho_20261224/giai_phau_moi_o_sai.csv`).
**Cặp bù**: một M và một F cùng tiền tố năm của số mẫu NARMS, cách nhau không quá hai số, và có ít nhất một thuốc vừa là ô bỏ sót của M vừa là ô báo nhầm
của F. Cơ hội: giữ nguyên M, xếp lại 7 bộ gen F vào số mẫu của các bộ gen ngẫu nhiên cùng tiền tố năm trong cohort (giữ kiểu ô báo nhầm của từng F),
10.000 lần, đếm số M có ít nhất một cặp bù.

| Mã | Dự đoán | Tin |
|---|---|---|
| GK1 | Có ít nhất một cặp bù | 15 |
| GK2 | Số M có cặp bù vượt kỳ vọng hoán vị, p một phía dưới 0,05 | 12 |

Quy tắc đọc: GK1 đạt thì cặp ấy là ứng viên đổi bộ gen ở cohort nội bộ, cần đọc thô và lịch sử mẫu để kiểm; GK1 trượt thì ô báo nhầm nội bộ (phần lớn có
gene dưới một bản sao) và ô bỏ sót trống allele không đến từ cùng những cặp đổi bộ gen cạnh nhau.

## Điều không được nói

Cặp bù, nếu có, chỉ là ứng viên; nó không phân biệt đổi bộ gen với hai lỗi riêng rẽ đứng gần nhau.
