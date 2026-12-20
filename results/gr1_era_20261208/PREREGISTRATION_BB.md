# Chốt trước, đợt BB: mức phạt thời kỳ là chuyện ngưỡng hay chuyện phạt L2 (08/12/2026, đêm thứ chín)

## Chuyện gì đang treo

Dự án có **hai** lời giải thích cho cùng một hiện tượng, và chúng chưa bao giờ được đặt cạnh nhau.

- Đợt Y nói: 75 phần trăm mức phạt thời kỳ là chuyện **đặt ngưỡng**. Với ngưỡng thần (chọn trên chính
  tập kiểm, nên là chặn trên), khoảng cách tụt từ +0,1162 xuống +0,0291, còn AP chỉ tụt 0,042.
- Đợt AY đêm qua nói: đổi phạt từ L2 sang **L1** thì khoảng cách gần như biến mất hẳn. Ở C bằng 3,
  khoảng cách là +0,0058, tức dưới cả phần 25 phần trăm mà đợt Y bảo là "chưa rõ".

Nếu lời giải thích của đợt Y đúng thì L1 cũng phải mang theo ngưỡng lệch y như L2, và khoảng cách của
nó ở ngưỡng 0,5 phải lớn. Nó không lớn. Nên hoặc đợt Y mô tả một tính chất riêng của L2, hoặc L1 tình
cờ đặt ngưỡng đúng. Đợt này tách hai thứ ấy ra.

## Những gì em đã biết trước khi chạy

- Bảng đợt Y (chép): L2 C bằng 1, thời kỳ cũ, bỏ sót 0,1477 chia ngẫu nhiên và 0,2639 vượt thời kỳ;
  ở ngưỡng thần là 0,1259 và 0,1550; AP 0,9328 và 0,8910; AUC 0,9743 và 0,9566.
- Bảng đợt AY (chép): L1 ở C bằng 1 cho 0,1089 và 0,1259 (khoảng cách +0,0170); ở C bằng 3 cho 0,1104
  và 0,1162 (+0,0058). C chọn trung thực cho từng thuốc nằm trong `ay_chon_c.csv`.
- Em **chưa** tính AP, AUC hay bất kỳ ngưỡng nào khác 0,5 cho L1, và chưa chạy một phép cắt triển khai
  được nào cho L2 ngoài những gì đợt AA đã làm.

## Định nghĩa, chốt trước khi chạy

**Ba cấu hình.** (a) L2 C bằng 1, đúng mã hiện nay; (b) L1 với C chọn trung thực cho từng thuốc, lấy
thẳng từ `ay_chon_c.csv` của đợt AY; (c) L1 C bằng 3, điểm tốt nhất của lưới đợt AY. Tất cả dùng
`liblinear`, `max_iter=5000`, `random_state=0`, cùng dữ liệu và cùng cách chia như đợt P.

**Bốn ngưỡng.**
- `0,5`: ngưỡng cố định, như mọi con số dự án đang báo.
- `thần`: chọn trên chính tập kiểm để F1 lớn nhất. Chặn trên, không dùng được.
- `khớp nền huấn luyện`: cắt ở phân vị sao cho tỉ lệ dự đoán dương trên tập kiểm bằng **tỉ lệ kháng
  quan sát được ở thời kỳ huấn luyện**. Chỉ dùng nhãn huấn luyện, nên **triển khai được**.
- `khớp nền thật`: cắt ở phân vị sao cho tỉ lệ dự đoán dương bằng **tỉ lệ kháng thật của tập kiểm**.
  Cần biết tỉ lệ kháng nơi triển khai, không cần nhãn từng mẫu; đợt AA gọi đây là cách chữa được.

**Mức phạt thời kỳ** = bỏ sót gộp bảy thuốc khi huấn luyện ở thời kỳ kia, trừ bỏ sót gộp khi chia ngẫu
nhiên, trên cùng tập kiểm, ở cùng ngưỡng. Chia ngẫu nhiên dùng CV 5 phần, ba hạt (20261208, 1, 2), báo
trung bình.

**Phần ngưỡng** = (phạt ở 0,5 trừ phạt ở ngưỡng thần) chia phạt ở 0,5. Đợt Y báo 75 phần trăm cho L2.

## Dự đoán, viết trước khi chạy

**BB1, phép chính.** Với L1 (C chọn trung thực), **phần ngưỡng nhỏ hơn** con số 75 phần trăm mà đợt Y
báo cho L2. Tin chừng 60 phần trăm.

**BB2.** Với cắt `khớp nền huấn luyện`, mức phạt của L2 ở thời kỳ cũ xuống dưới 0,06. Tin chừng 50
phần trăm.

**BB3.** Với cắt `khớp nền thật`, mức phạt của L2 ở thời kỳ cũ xuống dưới 0,04. Tin chừng 55 phần trăm.

**BB4 (tái lập, không phải phép thử mới).** Ngưỡng thần bỏ đi ít nhất 70 phần trăm mức phạt của L2.
Tin chừng 75 phần trăm.

**BB5.** AP của L1 tụt qua ranh giới thời kỳ **không quá 0,02**, so với 0,042 của L2. Tin chừng 60
phần trăm.

**BB6.** Ở mọi ngưỡng trong bốn ngưỡng trên, L1 vẫn bỏ sót ít hơn L2 ở thời kỳ cũ. Tin chừng 75 phần
trăm.

**BB7.** Không cấu hình nào, ở không ngưỡng nào, bỏ sót ít hơn luật tra gene (0,0702 ở thời kỳ cũ).
Tin chừng 70 phần trăm.

## Luật đọc kết quả, chốt trước

- BB1 đạt: câu "75 phần trăm mức phạt là chuyện ngưỡng" là một tính chất của **L2**, không phải của bài
  toán, và phải viết lại như thế trong mọi tệp.
- BB1 trượt: hai lời giải thích cùng đúng, và phải nói rằng L1 vừa thưa hơn vừa đặt ngưỡng tốt hơn.
- BB2 hoặc BB3 đạt: dự án có một cách chữa **triển khai được**, không chỉ một chặn trên.

## Phải báo dù kết quả thế nào

- Bảng ba cấu hình nhân bốn ngưỡng nhân hai thời kỳ: bỏ sót, báo nhầm, F1, và mức phạt.
- AP và AUC cho cả ba cấu hình, hai cách chia.
- Ngưỡng thật sự được chọn ở mỗi cách cắt.

## Không được nói

- Ngưỡng thần nhìn nhãn tập kiểm; nó là chặn trên, không phải một cách dùng được.
- Một cohort Typhimurium, một cách chia thời kỳ. Không nói gì về serovar khác hay cohort khác.
