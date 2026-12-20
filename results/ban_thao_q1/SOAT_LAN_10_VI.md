# Phép soát lần mười: kiểm toán lại sau khi đã sửa theo lần chín

Sau khi sửa hai mươi vấn đề của lần chín, em giao cho một tác nhân kiểm toán độc lập thứ hai nhiệm vụ khác: **kiểm xem từng chỗ sửa có thật sự nằm trong
bản thảo không, và việc sửa có làm hỏng chỗ khác không**. Nó trả về **18 vấn đề còn lại**, trong đó có ba chỗ nặng mà em nhận là lỗi của chính em khi sửa.

## Ba chỗ nặng nhất

**Một, em phá chính quy tắc đọc đã đăng ký.** Tiền đăng ký đêm 55 viết rõ: "GP1 trượt thì bài **không được gọi dự án này là ổ**." GP1 trượt. Thế mà em
đặt tên dòng C38 là "ổ thứ tư, tìm ra bằng phép đo chứ không bằng tình cờ" và viết trong Bàn luận rằng dữ liệu công khai cho thấy "một sự cố thứ hai".
Đây đúng là loại lỗi mà lần chín đã bắt ở chỗ khác (câu "generalizes beyond our cohorts"), và em làm lại lần nữa ở chỗ mới. Đã sửa: C38 nay tên là "phép
thử tiền đăng ký của ổ thứ tư trượt, phần còn lại là mô tả", phần phụ lục nói thẳng rằng theo quy tắc đã đặt thì dự án này **không được gọi là ổ**, và
Bàn luận chỉ nói liên hệ ngoài các sự cố đã nêu dựa vào một dự án.

**Hai, em viết nhầm năm thành chín.** Bàn luận nói PRJNA183848 là nơi "chín bản ghi hợp hàng xóm dồn vào". Thật ra là **năm** trong chín; bốn ca kia ở ba
dự án khác, và chính C37 với Text S4 của em viết đúng là năm. Đã sửa.

**Ba, hai phép thử trượt bị dán nhãn "preregistered, held".** Câu về tỉ số chênh 4,48 gắn nhãn ấy trong khi phép thử của chính so sánh đó là GO3 và nó
**trượt** (chênh 12,53 dưới ngưỡng 15); chỉ GO2 đạt. Câu về tỉ lệ 2021 và 2022 cũng gắn nhãn ấy ngay sau mệnh đề nói không phát hiện được xu thế, mà GM1
thì trượt. Đã sửa: nhãn nay gắn đúng phép thử đã đạt, và hai lần trượt được nêu ngay trong cùng đoạn.

## Những chỗ còn lại, đã sửa hết

| Vấn đề | Cách sửa |
|---|---|
| "it is flat" vẫn còn trong Giới hạn; tóm tắt vẫn khẳng định "the rate did not fall" | Đổi thành "không phát hiện được xu thế theo chiều nào" ở cả ba chỗ |
| Đoạn Kết quả đổi quần thể giữa chừng (936 bản ghi so với 24.002 bản ghi của phép quét) mà không nói | Tách thành hai đoạn, mỗi đoạn nêu rõ mẫu số của mình |
| "3,11 phần trăm" xuất hiện hai lần với hai nghĩa cách nhau bốn dòng | Mỗi lần nay kèm mẫu số: 407 trên 13.080, và 2.184 bản ghi |
| "across 575 discriminating drugs" sai đơn vị (575 là số ô, chỉ có bảy thuốc) | Đổi thành "cells" |
| Tiêu chí "hợp hàng xóm ở mọi ô phân biệt" thiếu điều kiện ít nhất hai ô | Thêm vào cả Kết quả lẫn phụ lục |
| Câu khuyến nghị so hai đại lượng không cùng loại ("raises the share ... from 2 tới 3 phần trăm ... to nine of 112") | Viết lại: bước thứ hai là **bộ lọc**, làm giàu bảy lần, và để lại 68 bản ghi không kiểm được vì không có hàng xóm khác kiểu hình |
| Kết luận sul1 không nói mâu thuẫn với chính chú giải của BV-BRC (id 100, cov 100) | Đưa mâu thuẫn ấy vào Kết quả, kèm câu rằng dữ liệu công khai không hoà giải được |
| Đoạn C38 bị lặp nguyên văn hai lần trong Text S4 | Bỏ bản lặp |
| C38 ghi "27 of 442" trong khi C34 và console là 27 trên 432 | Sửa |
| "tỉ lệ trái cao nhất ngoài ba dự án đã nêu" sai, vì dự án nhỏ cao hơn (6 trên 7) | Thêm điều kiện "trong các dự án từ 200 bản ghi" |
| Text S4 gọi nhầm GN2 và GN3 | Gọi đúng tên |
| Text S4 trỏ người phản biện tới một tệp tiếng Việt nội bộ | Bỏ con trỏ |
| Phương pháp còn ghi "1.099 phép kiểm" và "hai sửa đổi" | Sửa thành 1.188 rồi 1.198, và bốn sửa đổi |
| Hai con số hậu nghiệm trong Kết quả chưa dán nhãn | Dán nhãn |
| Tiêu đề tệp còn trỏ sai về vai trò của Text S4 và phạm vi C1 tới C33 | Sửa thành C1 tới C38 và nói đúng Text S4 là gì |
| C34 tới C38 nằm ngoài bảng khẳng định, sau mục Hình; danh sách hình có hai mục số 4 và thiếu hình 5, 6 | Chuyển năm dòng vào bảng; viết lại danh sách hình cho khớp bảy hình |
| Nhiều con số mới chưa có trong phép tính lại | Thêm khối `soat 10` vào `verify.py`: tỉ số chênh bao nhầm mức bản ghi, phần đóng góp 0,0299, phép Mann-Whitney (**tự viết**, không gọi thư viện), GL2 sau khi bỏ PRJNA183848, bội số 1,36 của PRJNA230403, và ba phép đo của mảnh sul1. Nay **1.198 phép kiểm**, `TAT CA KHOP` |

## Điều rút ra cho lần sau

Hai lần kiểm toán, hai lần cùng một loại lỗi: em suy rộng kết quả **vượt quá quy tắc đọc mà chính em viết trước khi mở dữ liệu**. Lần chín là câu
"generalizes beyond our cohorts" khi GL1 trượt; lần mười là gọi PRJNA183848 là "ổ" khi GP1 trượt. Quy tắc đọc phải được đọc lại **sau** khi chấm, từng
chữ, trước khi viết bất kỳ câu nào vào bản thảo. Em đã ghi điều này vào hướng dẫn báo cáo (mục 99).
