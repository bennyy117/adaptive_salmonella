# Đợt HAC: thử lại hai giả thuyết hậu nghiệm trên fold mới, và lặp lại kết quả âm chính

Chạy xong 13:45, chấm xong 13:48 ngày 14/12/2026. Chốt trước ở `PREREGISTRATION_HAC.md`, viết 13:19,
sau phép kiểm khả thi 13:18, không sửa sau khi chạy.

## Câu một dòng

**Kết quả âm chính của bài lặp lại được trên fold mới: cả năm đại lượng chưa gắn nhãn vẫn dưới ngưỡng
0,30, mạnh nhất 0,282. Nhưng đại lượng CẦN nhãn thì vượt, 0,336. Nên câu đúng không phải "không đoán
trước được chỗ vỡ", mà là "không đoán trước được nếu không có nhãn".**

Và một giả thuyết hậu nghiệm sống, một chết: bề rộng đúng là bám độ tản MIC, nhưng cái mệnh đề
"**trong** dòng chứ không phải **giữa** dòng" thì tan.

## Thiết kế

Bỏ **hai** serovar một lúc thay vì một, nên các tập test là tổ hợp mới và mô hình khớp trên sáu dòng
thay vì bảy. **278 ô** chạy được trên 280 tổ hợp có thể, mười thuốc, 28 cặp serovar. Chặn nghiệm suy
biến bỏ 20 ô, còn **258**.

Gọi là phép lặp thì phải nói rõ giới hạn: tập huấn luyện của fold mới **chồng lấn** tập huấn luyện cũ,
nên đây không phải phép lặp độc lập hoàn toàn. Cái thật sự mới là các tập test và các mô hình khớp
trên sáu dòng.

## Quy tắc nhất quán đã bắn, và nó bắt được một lỗi thật

Chốt trước dặn: độ phủ nhánh chia đôi trên fold mới phải **thấp hơn hoặc bằng** 0,8579 của đợt HR, vì
tập huấn luyện nhỏ hơn một dòng; nếu cao hơn thì **nghi cài đặt trước khi tin bất kỳ kết quả nào**.

Lần chấm đầu in ra 0,8619, cao hơn. Em dừng lại truy. **Lỗi ở bộ chấm, không ở thí nghiệm:** đợt HR
lấy trung bình **không trọng số trên toàn bộ 74 ô, không lọc**, còn em lấy trung bình **có trọng số
trên 258 ô đã lọc**. Hai cách gộp khác nhau thì phép so vô nghĩa.

So cho cùng cách:

| cách gộp | HR | HAC |
|---|---|---|
| không trọng số, không lọc | 0,8579 | **0,8581** |
| có trọng số, không lọc | 0,8686 | **0,8629** |

Chênh ở dòng trên là 0,0002, tức nhiễu; ở dòng dưới HAC **thấp hơn**, đúng hướng dự đoán. Không có lỗi
cài đặt. Bộ chấm đã sửa và giữ **nguyên ngưỡng đã chốt trước** thay vì nới nó, nên dòng cảnh báo vẫn in
ra và dòng thứ hai giải thích. Đây là lần thứ hai trong buổi một quy tắc đọc chốt trước bắt được lỗi so
sánh của chính em.

## Chấm sáu dự đoán: sai một, dự báo sai 2,45

| | nội dung | ngưỡng | đo được | kết quả |
|---|---|---|---|---|
| HAC1 | độ tản MIC **trong** dòng bám số mức | từ 0,40 | **0,588** | ĐẠT |
| HAC2 | **trong** mạnh hơn **giữa** | hơn là được | 0,588 so với 0,577 | ĐẠT, nhưng xem dưới |
| HAC3 | tỉ lệ mức hiếm bám chỗ hụt phủ | từ 0,20 | **0,336** | ĐẠT |
| HAC4 | tỉ lệ mức hiếm **vẫn dưới** 0,30 | dưới 0,30 | 0,336 | **TRƯỢT** |
| HAC5 | cả năm đại lượng chưa nhãn dưới 0,30 | dưới 0,30 | mạnh nhất **0,282** | ĐẠT |
| HAC6 | trần nhiễu trên 0,90 | trên 0,90 | **0,969** | ĐẠT |

In hết tám đại lượng, không chọn người thắng cuộc:

| đại lượng | cần nhãn | rho với chỗ hụt phủ |
|---|---|---|
| tỉ lệ mức hiếm | **có** | **+0,336** |
| nghi ngờ của mô hình | không | am 0,282 |
| khoảng cách gene | không | +0,239 |
| lệch tâm | không | am 0,143 |
| gene lạ | không | +0,069 |
| AUC miền | không | am 0,024 |

## HAC4 trượt, và đó là kết quả đáng giá nhất của đợt

Em dự đoán tỉ lệ mức hiếm cũng sẽ không với tới 0,30, như năm đại lượng kia. Sai. Nó đạt **0,336**,
trong khi đại lượng chưa gắn nhãn mạnh nhất chỉ 0,282.

Khoảng cách không lớn, nhưng **chiều** của nó mới là chuyện. Cả hai nhóm đo trên cùng 258 ô, cùng kết
cục, cùng ngưỡng. Thứ phân biệt chúng là **có nhãn hay không**. Nên câu mà bài nên viết chặt hơn câu
đang viết:

> Chỗ vỡ độ phủ **đoán trước được từ dữ liệu đã gắn nhãn** và **không đoán trước được từ dữ liệu chưa
> gắn nhãn**. Mà lúc triển khai thì đúng là không có nhãn.

Điều này hợp với đợt HAB, nơi lợi ích của tăng cường **không** đoán trước được kể cả từ dữ liệu đã có
nhãn. Hai đợt nói hai chuyện khác nhau và không mâu thuẫn: nhãn giúp đoán **chỗ lớp hiệu chuẩn sẽ
hụt**, nhưng không giúp đoán **chỗ mô hình sẽ khá hơn**.

## HAC2 đạt trên giấy, nhưng chết khi bootstrap

Hậu nghiệm, **trong** dòng là 0,770 và **giữa** dòng là 0,491, cách nhau 0,279. Trên fold mới: 0,588 so
với 0,577, cách nhau **0,0107**.

Bootstrap 4.000 lần trên 258 ô: khoảng 95 phần trăm của chênh lệch là **[am 0,0792, +0,1039]**, trùm số
không, và chiều chỉ giữ được **57,3 phần trăm** số lần. Hai đại lượng lại tương quan với nhau **0,66**,
tức phần lớn là cùng một thứ.

**Nên em không nâng M15 lên thành khẳng định**, dù quy tắc đọc đã chốt trước nói rằng HAC1 và HAC2 cùng
đạt thì được nâng. Chấm thì chấm đúng như đã viết, HAC2 ĐẠT. Nhưng kết luận khoa học đi theo chứng cứ:
cái sống là **bề rộng bám độ tản MIC, rho khoảng 0,59**. Cái chết là mệnh đề **trong chứ không phải
giữa**. Bản thảo phải viết lại cho đúng chừng ấy.

Và nhân đây, trị hậu nghiệm 0,770 lùi về 0,588. Đó là cái giá quen thuộc của cực đại hậu nghiệm, và nó
đúng bằng lý do đợt này tồn tại.

## HAC5 đạt, tức kết quả âm chính của bài lặp lại được

Năm đại lượng chưa gắn nhãn, trên fold hoàn toàn mới, vẫn dưới 0,30. Mạnh nhất là **nghi ngờ của mô
hình**, am 0,282, và nó đổi dấu so với đợt HR nên ngay cả chiều cũng không ổn định. Phép kiểm chuẩn của
ngành, AUC miền, lại yếu nhất: **am 0,024**, p 0,70. Đúng như đợt HR, và lần này trên 258 ô thay vì 74.

Trần nhiễu trên fold mới là **0,969**, cao hơn hẳn 0,804 của đợt HR, vì mỗi ô nay có tập test lớn hơn
nên ít nhiễu lấy mẫu hơn. Tức chỗ trống giữa 0,282 và trần không phải do thiếu dữ liệu.

## Sổ cái

Sáu phép thử thật, sai một, dự báo sai 2,45. Buổi này (HR tới HAC): **57 phép thử, 25 sai, dự báo
26,2**, tức hiệu chuẩn vẫn sát. Toàn dự án: **865 phép thử thật, 292 sai**.
