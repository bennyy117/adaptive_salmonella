# Đêm thứ hai mươi bảy: chạy thử quy trình theo đúng thứ tự thời gian

Bốn đợt chốt trước trong `results/gr1_era_20261214/PREREGISTRATION_*.md` (EE, EF, EG, EH), tất cả viết trước khi chạy lượt nào. **16 dự đoán, 5 sai**; độ
tin trung bình 62,8 phần trăm dự báo 5,95 lần trượt, em trượt 5.

Hai mươi sáu đêm để lại một quy trình giao được: gọi kháng bằng bảng tra, rồi chạy cờ hậu kiểm và đo lại ô bị bật. Nhưng mọi con số của cờ đều đo **hồi
cứu**, tức được nhìn cả bộ gen tương lai. Đêm nay chạy lại theo đúng thứ tự thời gian của cohort nội bộ, tám năm 2015 tới 2022.

## Đợt EE: cờ chạy được với kho của quá khứ

Với từng năm Y, kho là bộ gen của các năm trước Y, tập chấm là bộ gen của năm Y.

| mọi bộ gen | 2016 | 2017 | 2018 | 2019 | 2020 | 2021 | 2022 | gộp |
|---|---|---|---|---|---|---|---|---|
| ô | 1.633 | 816 | 1.148 | 941 | 999 | 709 | 339 | 6.585 |
| tỉ lệ ô bị bật | 0,428 | 0,453 | 0,450 | 0,460 | 0,851 | 0,843 | 0,767 | 0,566 |
| ca luật bỏ sót | 7 | 1 | 1 | 7 | 0 | 0 | 0 | 16 |
| bắt được | 6 | 0 | 1 | 7 | 0 | 0 | 0 | **14** |

- **EE1, EE2, EE4 đạt.** Cờ chuyển tiếp bắt **14 trên 16** ca bỏ sót (0,875), so với 36 trên 38 (0,947) của bản hồi cứu.
- Bản hạn chế (chỉ bộ gen có mang gene) bật **1,67 phần trăm** số ô, bắt 2 trên 4 ca bỏ sót, giá **3,8** lần đo lại cho mỗi ô sai.
- **EE3 trượt, và gần như không hỏi được:** em đoán tỉ lệ bắt tăng theo năm, nhưng ba năm cuối **không có ca bỏ sót nào**, nên phép so là 0 trên 0 với 6
  trên 7. Lỗi thiết kế của em: không kiểm trước xem các năm cuối có ca dương không.

## Đợt EF: con số hồi cứu **không** thổi phồng

So ba cách trên đúng cùng tập ô (năm 2016 trở đi):

| | tỉ lệ ô bị bật | bắt được ca bỏ sót | giá |
|---|---|---|---|
| (a) hồi cứu toàn cohort | 0,797 | **0,875** | 262,3 |
| (b) chuyển tiếp, chỉ kho quá khứ | 0,566 | **0,875** | **207,1** |
| (c) toàn cohort trừ chính nó | 0,797 | 0,875 | 262,3 |

- **EF2 đạt. EF1, EF3, EF4 trượt**, và trượt theo chiều tốt: ba cách bắt được **đúng cùng** số ca, còn cách chuyển tiếp lại **rẻ hơn** vì nó bật ít ô hơn.
- Đọc theo luật đã chốt: báo cáo **không** phải hạ con số của cờ khi nói về dùng thật. Lý do là nhóm sinh đôi đáng kể đã có trong kho ngay từ năm đầu.

## Đợt EG: chạy thử cả quy trình, bảy năm

Bản hạn chế, tức chỉ ô của bộ gen có mang gene kháng. Giả định lạc quan nhất: mọi ô bị bật đem đo lại đều ra nhãn đúng.

| năm | ô | kháng | ô sai trước | ô phải đo lại | ô sai còn lại |
|---|---|---|---|---|---|
| 2016 | 417 | 224 | 6 | 5 | 3 |
| 2017 | 175 | 98 | 4 | 5 | 4 |
| 2018 | 246 | 130 | 2 | 2 | **0** |
| 2019 | 194 | 109 | 1 | 3 | 1 |
| 2020 | 152 | 81 | 1 | 3 | 1 |
| 2021 | 114 | 52 | 0 | 3 | **0** |
| 2022 | 81 | 31 | 1 | 2 | **0** |
| **gộp** | **1.379** | **725** | **15** | **23** | **9** |

- **EG1, EG2, EG4 đạt.** Quy trình cắt số ô sai đi **40 phần trăm** với **1,67 phần trăm** số ô phải đo lại, và ba năm kết thúc sạch.
- **EG3 trượt:** năm còn nhiều ô sai nhất là 2017 chứ không phải 2016.
- Con số sau khi đo lại là **chặn dưới**, vì giả định "đo lại thì ra nhãn đúng" không kiểm được bằng dữ liệu đang có.

## Đợt EH: không cần cập nhật danh mục hằng năm

Soát lại danh mục mỗi năm bằng chính kho quá khứ của cohort nội bộ, rồi chấm trên năm kế tiếp.

| gộp sáu năm | bỏ sót | báo nhầm | tổng ô sai |
|---|---|---|---|
| danh mục cố định | 9 | 7 | **16** |
| danh mục cập nhật hằng năm | 9 | 8 | **17** |

- **Cả bốn dự đoán đạt.** Cập nhật không tốt hơn, lại nhỉnh hơn một ô báo nhầm, và **20 trên 24** chỗ khác nhau nằm ở các cặp hiếm (dưới 20 bộ gen trong
  kho mang họ ấy).
- Câu để giao: nhận danh mục **một lần**, không cần quy trình soát lại hằng năm. Kho nội bộ chỉ có một serovar nên phép soát trên nó yếu, và đó là một
  phần lý do.

## Phép tính lại độc lập

`code/gr1_catalog/verify.py` nay chạy **760 phép kiểm** và in `TAT CA KHOP`. Khối của đêm này chấm lại cờ chuyển tiếp bằng vòng lặp theo năm viết
riêng, không đọc lại tệp kết quả. Console: `results/gr1_era_20261214/verify_console.txt`.
