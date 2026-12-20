# Đợt HU: Mondrian theo nhãn thật không chuyển được sang bài toán này

Viết 11:14 ngày 14/12/2026. Chốt trước ở `PREREGISTRATION_HU.md`, viết trước khi chạy và trước khi
em xem kết quả đợt HS; không sửa sau khi chạy.

**Kết quả đầu dòng.** Mondrian nhị phân theo nhãn nhạy hay kháng, tức đúng phép chữa mà công trình
gần nhất dùng để kéo lớp thiểu số từ 64,8% lên 90,3% trên dữ liệu phân tử, cho tỉ lệ bỏ sót **y hệt
nền trên cả năm thuốc, không sai một chữ số**. Nó **không chuyển** sang bài toán thứ tự có kiểm
duyệt này.

| thuốc | nền A | Mondrian từng mức B | Mondrian nhị phân C |
|---|---|---|---|
| amox clav | 0,0139 | 0,0139 | 0,0139 |
| cefoxitin | 0,0229 | 0,0229 | 0,0229 |
| chloramphenicol | 0,5625 | **0,0469** | 0,5625 |
| gentamicin | 0,0157 | 0,0314 | 0,0157 |
| nalidixic acid | 1,0000 | 1,0000 | 1,0000 |

## Nhưng nó không hề vô hiệu, nó chỉ không chạm vào ca kháng

Nhánh C đổi tỉ lệ dám quyết rất mạnh ở vài thuốc: amox clav từ 0,7294 xuống 0,4365, ciprofloxacin từ
0,6583 lên 0,7764. Và nó đẩy tỉ lệ tập vô dụng của amox clav từ 0,089 lên **0,311**. Nó xê dịch ranh
giới quyết định ở nhiều bộ gen, chỉ là **không bộ gen kháng nào**.

Đây đúng là chuyện đã xảy ra với nhánh phạt lệch của đợt HS, và hai lần giống nhau thì thành một
phát biểu:

> **Lớp hiệu chuẩn phân phối lại mức dè dặt, nó không tạo ra khả năng phân biệt.**

Ca bị bỏ sót là ca mà mô hình **tự tin mà sai**: với một bộ gen kháng, mô hình dồn gần hết xác suất
xuống mức thấp, nên khối xác suất dưới mức thật xấp xỉ 1 và **không phân vị nào** kéo cận trên lên
được. Đổi ngưỡng theo nhóm, theo mức, hay theo lớp đều không chạm tới chuyện ấy.

Chỉ hai thứ chạm được, và cả hai đều nằm **ngoài** lớp hiệu chuẩn: đổi chính mô hình (trọng số cân
bằng, đợt HS, 0,323 xuống 0,039) hoặc đưa vào một tín hiệu từ bên ngoài (chốt chặn, đợt HQ, 0,323
xuống 0,085).

## Nhánh theo từng mức thì có làm gì đó, nhưng không dùng được

Mondrian theo **từng mức pha loãng** kéo chloramphenicol từ 0,5625 xuống 0,0469, nhưng làm gentamicin
**tệ đi** (0,0157 lên 0,0314) và tốn rất nhiều: chloramphenicol từ dám quyết 0,9815 xuống **0,5862**,
amox clav xuống 0,4347 nên bị chặn nghiệm suy biến loại thẳng.

Và dự đoán HU2 đúng: nhánh này có **nhóm suy biến ở 9 trên 10 thuốc**, tức ít nhất một mức có dưới
10 điểm hiệu chuẩn. Ciprofloxacin có **5** nhóm như vậy. Đây đúng là chỗ hỏng mà đợt HL đã gặp với
Mondrian theo mức dự đoán, nay lặp lại với Mondrian theo mức thật.

## Nhất quán trong

Nhánh A khớp `bo_sot_A` của đợt HQ trên 5 thuốc, lệch lớn nhất **0,0000**. Và đối chứng bắt buộc:
ngưỡng đều nhau cho mọi mức thì phép tính cận trên theo nhóm cho ra **đúng** bản gốc, 0 trên 50 chỗ
lệch.

## Chấm

| | nội dung | tin | kết quả |
|---|---|---|---|
| HU1 | C giảm bỏ sót ở từ 4 thuốc | 55 | **TRƯỢT**, 0 trên 4 |
| HU2 | B có nhóm suy biến ở từ 6 thuốc | 65 | **ĐẠT**, 9 trên 10 |
| HU3 | độ phủ chung của C trong vòng 0,03 của A | 45 | **ĐẠT**, lệch 0,0022 |
| HU4 | C vẫn thua chốt chặn của HQ | 50 | **ĐẠT**, nhưng đạt **rỗng** |
| HU5 | C tốn ít hơn chốt chặn | 40 | **ĐẠT**, nhưng đạt **rỗng** |
| HU6 | C vẫn vỡ theo dòng ở từ 5 thuốc | 55 | **TRƯỢT**, 3 trên 10 |

Sáu phép thử thật, 2 sai. Dự báo 2,90 lần sai trên 6, nên lần này em **dè dặt quá**.

HU4 và HU5 đạt **rỗng** và em ghi đúng như vậy: chúng đạt vì nhánh C **không làm gì** với tỉ lệ bỏ
sót, nên dĩ nhiên nó thua chốt chặn và dĩ nhiên nó không tốn gì. Một phép thử mà một bên không hoạt
động thì con số của nó không nói lên điều gì về phương pháp.

HU6 trượt vì độ phủ chung của C chỉ dưới 0,90 ở 3 trên 10 thuốc chứ không phải 5. Lưu ý đây là độ
phủ **một phía**, vốn cao hơn độ phủ hai phía của các đợt trước, nên ngưỡng em đặt quá cao.

## Nghĩa là gì

Công trình gần nhất báo rằng Mondrian theo nhãn chữa được chuyện conformal biên bỏ rơi lớp thiểu số.
Trên dữ liệu phân lớp nhị phân của phân tử thì đúng. Trên bài toán thứ tự có kiểm duyệt này thì
**không chuyển**, và lý do đo được: ca bỏ sót là ca mô hình tự tin mà sai, mà hiệu chuẩn thì không
chữa được sự tự tin sai.

Đây là một kết quả **âm có đối chứng** và nó thuộc về bản thảo, vì phản biện sẽ hỏi đúng câu này.

**Còn mở:** chưa biết Mondrian theo nhãn có giúp gì cho tập **hai phía** không; đợt này chỉ đo trên
cận trên một phía để dùng chung phép đo với HQ và HS.
