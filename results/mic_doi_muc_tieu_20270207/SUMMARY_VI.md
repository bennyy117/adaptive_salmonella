# Đợt HS: sửa thẳng hàm mục tiêu thì hơn chốt chặn, và rẻ hơn

Viết 11:11 ngày 14/12/2026. Chốt trước ở `PREREGISTRATION_HS.md`, không sửa sau khi chạy.

**Kết quả đầu dòng.** Nhân hàm hợp lý có kiểm duyệt với **trọng số cân bằng lớp** đưa tỉ lệ ca kháng
bị bỏ sót từ **0,323 xuống 0,039**. Chốt chặn ở tầng quyết định của đợt HQ chỉ xuống 0,085. Và trọng
số còn **rẻ hơn**: tỉ lệ dám quyết 0,878 so với 0,858 của chốt chặn. Hơn ở cả hai trục cùng lúc.

Bốn trong sáu dự đoán của em **trượt**, và trượt theo hướng tốt: em đã dự rằng đổi hàm mục tiêu sẽ
không bằng chốt chặn và sẽ đắt hơn. Cả hai đều sai.

## Năm nhánh, in cả năm

| nhánh | là gì | bỏ sót | dám quyết |
|---|---|---|---|
| A | nền, không chữa | 0,3230 | 0,8868 |
| B | **hợp lý có trọng số cân bằng** | **0,0390** | 0,8784 |
| C | hợp lý cộng phạt lệch, kappa 1,0 | 0,3230 | 0,8852 |
| D | chốt chặn ở tầng quyết định, tức đợt HQ | 0,0852 | 0,8576 |
| E | B cộng D | **0,0297** | 0,8560 |

Theo từng thuốc, chỗ chênh nằm ở hai thuốc có kháng thuốc hiếm:

| thuốc | A | B | D | số ca kháng |
|---|---|---|---|---|
| nalidixic acid | 1,0000 | **0,1111** | 0,3889 | 23 |
| chloramphenicol | 0,5625 | 0,0469 | **0,0000** | 66 |
| cefoxitin | 0,0229 | 0,0076 | 0,0076 | 132 |
| amox clav | 0,0139 | 0,0139 | 0,0139 | 152 |
| gentamicin | 0,0157 | 0,0157 | 0,0157 | 256 |

## Em tìm ra một chỗ rò trong nhánh thắng, và sửa trước khi tin nó

Lần chạy đầu tính trọng số cân bằng trên **toàn bộ** vector nhãn rồi mới cắt lấy phần huấn luyện.
Hai thứ hỏng cùng lúc. Tỉ lệ trọng số khi ấy mượn cân bằng lớp của **tập test**. Và công thức cân
bằng chỉ bảo đảm tổng trọng số bằng cỡ tập **của chính mảng đã tính**, nên sau khi cắt, tổng còn 844
trên tập 880 dòng, tức hàm hợp lý mang ít khối lượng hơn 4% so với mức phạt L2 và nhánh B được phạt
nhẹ hơn nhánh nền nó đang bị đem so.

Cả hai biến mất khi tính trọng số **trên chính tập con** đang khớp. Đã chạy lại toàn bộ. Tệp cũ giữ
trên đĩa với tên `hs_theo_o_LOI_RO_TRONG_SO.csv`.

**Chỗ rò không chi phối kết quả.** Tỉ lệ bỏ sót **giống hệt trên cả 25 ô**, lệch lớn nhất 0,0000; tỉ
lệ dám quyết khác ở 5 trên 56 ô, lệch lớn nhất 0,0122. Nhưng điều đó chỉ biết được sau khi sửa và
chạy lại, không phải trước.

## Nhất quán trong

Quy tắc đọc chốt trước bắt đối chiếu với đợt HQ. Nhánh A khớp `bo_sot_A` của HQ với lệch lớn nhất
**0,0000** trên 5 thuốc; nhánh D khớp `bo_sot_C` của HQ cũng **0,0000**. Cài đặt đúng là cài đặt của HQ.

## Vì sao trọng số sống sót qua lớp conformal mà phạt lệch thì không

Đây là chỗ đáng giá nhất của đợt.

Nhánh **C**, phạt lệch, cho tỉ lệ bỏ sót **y hệt nhánh nền trên cả 25 ô**. Nhưng nó không hề vô
hiệu: nó đổi độ phủ ở 13 trên 80 ô và đổi tỉ lệ dám quyết ở 9 ô, có ô tới 0,518 (ciprofloxacin từ
0,658 lên 0,836). Nó xê dịch ranh giới ở những bộ gen vốn không phải vấn đề, và không chạm vào ca
kháng nào.

Lý do: phạt lệch đẩy **đều** cả phân bố dự đoán lên, mà conformal thì hiệu chuẩn lại từ chính điểm
lệch của mô hình ấy, nên một phép đẩy đều bị **nuốt gọn**. Conformal bất biến với mọi phép hiệu chuẩn
lại đơn điệu. Chỉ thứ nào đổi **thứ hạng** mới sống sót.

Và trọng số cân bằng đổi đúng thứ hạng. Khớp lại trên chloramphenicol, giữ Kentucky:

| | nền A | trọng số B |
|---|---|---|
| dịch ngưỡng trung bình | | **+0,0016** |
| hệ số của `floR` | 4,897 | **6,206** |
| hệ số của `blaCMY` | 0,939 | 1,533 |
| chuẩn vector hệ số | 5,473 | 6,846 |

Ngưỡng gần như **không dịch**, mà hệ số phân biệt thì **nới rộng**. Ở nalidixic acid thì cả hai cùng
đổi: ngưỡng dịch am 2,12, `gyrA` từ 4,42 lên 6,59, `blaCTX-M` từ 1,21 lên 4,19.

Điều này trả lời đúng mối lo của Manski và Lerman 1977, rồi King và Zeng 2001, rằng hợp lý có trọng số chỉ làm lệch hệ số
chặn: ở đây hệ số chặn **không** dịch, phần lợi nằm ở hệ số dốc, và đó chính là lý do lớp conformal
không nuốt được nó.

## Một câu của đợt HQ bị bác

Bản tóm tắt HQ viết: "**chỉ khi** tách phép quyết định ra khỏi phép ước lượng MIC, như nhánh C làm,
tín hiệu mới dùng được". Câu ấy **sai**. Tín hiệu dùng được ngay trong phép ước lượng, nếu đổi hàm
mục tiêu chứ không phải đổi đặc trưng. Đã gắn đính chính vào đầu tóm tắt HQ.

Phần còn lại của suy luận HQ thì **đúng và được củng cố**: vấn đề nằm ở hàm mục tiêu, không ở đặc
trưng đầu vào. Đợt này đo thẳng điều đó.

## Chấm

| | nội dung | tin | kết quả |
|---|---|---|---|
| HS1 | B giảm bỏ sót ở từ 4 thuốc | 55 | **TRƯỢT**, 3 trên 5 |
| HS2 | B hoặc C vẫn thua chốt chặn D | 60 | **TRƯỢT**, B 0,039 so với D 0,085 |
| HS3 | B dám quyết thấp hơn D | 50 | **TRƯỢT**, B 0,878 so với D 0,858 |
| HS4 | phạt lệch hơn trọng số | 40 | **TRƯỢT**, C 0,323 so với B 0,039 |
| HS5 | E hơn D ít nhất 0,02 | 45 | **ĐẠT**, hơn 0,0556 |
| HS6 | đổi mục tiêu làm hỏng độ phủ | 55 | **không phải phép thử**, 7 thuốc, cần 8 |

Năm phép thử thật, 4 sai. Dự báo 2,95 lần sai trên 6.

HS1 trượt vì ngưỡng đếm, không vì phương pháp: hai thuốc không cải thiện là amox clav và gentamicin,
cả hai **đứng yên đúng từng chữ số** vì nền đã bỏ sót dưới 2% và không còn chỗ. Đây là lần **thứ
hai** trong vòng cung một ngưỡng "đếm số thuốc cải thiện" nổ đúng kiểu ấy (lần đầu là HQ2). Bài học
đã ghi: ngưỡng kiểu đếm phải đi kèm điều kiện "trong số thuốc còn chỗ cải thiện".

HS6 không phải phép thử vì chỉ 7 thuốc có cả A lẫn B: ba thuốc không có ngưỡng R của CLSI nên không
định nghĩa được trọng số lớp. Con số mô tả: trong 7 thuốc ấy, độ phủ của B thấp hơn A ở 3 và cao hơn
ở 4, tức **đổi hàm mục tiêu không làm hỏng độ phủ chung**.

## Nghĩa là gì

Chỗ chữa nằm ở **hàm mục tiêu**, không ở tầng quyết định và không ở đặc trưng. Chốt chặn của đợt HQ
vẫn dùng được và còn cộng thêm được (nhánh E, 0,0297), nhưng nó là phép vá bên ngoài còn trọng số là
phép sửa bên trong, và phép sửa bên trong **rẻ hơn**.

**Còn mở:** nalidixic acid dưới nhánh B vẫn bỏ sót 11,1%, so với 38,9% của chốt chặn. Và chưa biết
trọng số cân bằng có còn tốt khi kháng thuốc hiếm hơn nữa không, vì thuốc hiếm nhất ở đây mới có 23
ca kháng.
