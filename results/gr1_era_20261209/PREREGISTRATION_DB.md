# Chốt trước, đợt DB: dòng blaCARB vào AUG, kiểm ngoài mẫu (09/12/2026, đêm thứ hai mươi hai; điều treo số 20)

## Chuyện gì đang treo

Đợt CC thấy rằng dưới nhãn gộp trung gian của bài báo, AUG được giải thích phần lớn bởi `blaCARB`, và đợt CV thấy bỏ nút `blaCARB` làm diện tích ROC của
AUG tụt nhiều thứ hai. Cả hai đều đo trên chính cohort nội bộ đã dùng để thấy nó. Điều treo số 20 đòi một phép kiểm ngoài mẫu.

## Những gì em đã biết trước khi chạy

- Cohort ngoài có cột `blaCARB` trong 30 họ. Em **chưa đếm** có bao nhiêu bộ gen ngoài mang nó, cũng chưa xem nhãn AUG của chúng.
- AUG ngoài cohort chỉ có 430 ô nhãn, toàn là nhãn chữ.

## Định nghĩa, chốt trước khi chạy

- Trong các bộ gen ngoài có nhãn AUG: chia ba nhóm, (a) mang `blaCARB`, (b) không mang `blaCARB` nhưng mang ít nhất một họ beta lactamase khác trong
  `blaCMY`, `blaTEM`, `blaCTX-M`, `blaSHV`, `blaOXA`, `blaFOX`, `blaHERA`, (c) không mang họ beta lactamase nào.
- Đo tỉ lệ kháng AUG từng nhóm, khoảng Wilson, và một phép Fisher một phía nhóm (a) so nhóm (c).
- Đếm riêng số bộ gen mang `blaCARB` **một mình**, tức không mang họ beta lactamase nào khác.

## Luật rỗng, chốt trước

Nếu nhóm (a) có **dưới 5** bộ gen có nhãn AUG thì DB2 và DB3 **không phải phép thử** (không hỏi được), chỉ DB1 được chấm, và kết luận duy nhất rút ra là
điều treo số 20 vẫn chờ một cohort khác.

## Dự đoán, viết trước khi chạy

**DB1.** Có **ít nhất 5** bộ gen ngoài có nhãn AUG mang `blaCARB`. Tin chừng 55 phần trăm.

**DB2.** Trong nhóm (a), tỉ lệ kháng AUG **ít nhất 0,50**. Tin chừng 50 phần trăm.

**DB3.** Tỉ lệ nhóm (a) cao hơn nhóm (c) với Fisher một phía **p dưới 0,05**. Tin chừng 45 phần trăm.

**DB4.** Số bộ gen ngoài có nhãn AUG mang `blaCARB` một mình là **dưới 5**. Tin chừng 60 phần trăm.

## Luật đọc kết quả, chốt trước

- DB2 và DB3 đạt: dòng `blaCARB` vào AUG lặp được ngoài mẫu, và điều treo số 20 đóng được.
- DB1 trượt: điều treo số 20 phải ghi là "không kiểm được trên hai cohort đang có", không ghi là bác.

## Không được nói

- Nhãn chữ không ghi chuẩn và năm nên mọi tỉ lệ AUG ở đây phải kèm câu ấy.
