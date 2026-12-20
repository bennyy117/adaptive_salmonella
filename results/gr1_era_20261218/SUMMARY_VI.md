# Đêm thứ ba mươi mốt (18/12/2026): đi tìm thứ bắt được ô báo nhầm, đợt EU tới EX

Chốt trước: `PREREGISTRATION_EU.md` tới `_EX.md` trong chính thư mục này, viết xong trước khi chạy dòng mã đầu tiên.
**16 dự đoán, 15 phép thử thật, 8 sai.** Độ tin trung bình 61,5 phần trăm, dự báo 5,8 lần trượt. Tỉ lệ đạt 0,4667 là thấp thứ tư trong ba mươi đêm (sau đêm 19,
đêm 23 và đêm 3), và tám chỗ sai gần như dồn hết vào ba đợt cuối, theo một hình dạng đáng ghi lại: em thiết kế công cụ trước khi mô tả xong dữ liệu.

## Câu hỏi của đêm nay

Đêm thứ ba mươi để lại đúng một lỗ hổng: phép hậu kiểm sinh đôi lấy lại **58,6** phần trăm ô mà luật bỏ sót nhưng chỉ **5,6** phần trăm ô báo nhầm, mà ở
cohort ngoài báo nhầm chiếm **71 trên 100** ô sai. Đêm nay đi tìm thứ bắt được loại lỗi ấy, và không tìm ra. Nhưng em hiểu được **vì sao**, và cái hiểu
ấy mới là kết quả.

## Đợt EU: ô báo nhầm tập trung vào vài chỗ

Cả bốn dự đoán đạt.

| cặp (thuốc, họ gene) | số ô báo nhầm | tỉ lệ |
|---|---|---|
| AXO, blaHERA | 23 | 0,3239 |
| FIS, sul | 12 | 0,1690 |
| TET, tet | 10 | 0,1409 |
| CHL, floR | 7 | 0,0986 |
| FOX, blaCMY | 6 | 0,0845 |
| AMP, blaTEM | 6 | 0,0845 |

Ba cặp nhiều nhất chiếm **63,4** phần trăm. Tỉ lệ báo nhầm chênh **5,61 lần** giữa serovar cao nhất (Enteritidis 0,0421) và thấp nhất đủ ngưỡng
(Anatum 0,0076). Và **98,6** phần trăm ô báo nhầm là bộ gen mang **đúng một** họ gene của thuốc ấy, tức không phải chuyện nhiều cơ chế chồng lên nhau.

Cặp đứng đầu, **(AXO, blaHERA)**, chính là cặp duy nhất mà đêm thứ ba mươi thấy danh mục cập nhật hằng năm bỏ đi. Hai đường độc lập chỉ vào một chỗ.

## Đợt EV: vì sao phép hậu kiểm mù với loại lỗi này, và em đoán sai cơ chế

Em đoán nguyên nhân là **nhóm sinh đôi nhất quán**: cả nhóm cùng được gọi không kháng nên phép kiểm không có mâu thuẫn để bám vào. Sai.

| trạng thái nhóm trong kho | ô báo nhầm | ô bỏ sót | mọi ô |
|---|---|---|---|
| nhóm rỗng, không có bộ gen nào trước đó | **0,8451** | 0,4138 | 0,3104 |
| nhóm nhất quán | 0,0986 | 0,0000 | 0,6554 |
| nhóm có nhãn khác, tức bị đánh dấu | 0,0563 | 0,5862 | 0,0342 |

Nguyên nhân thật là **nhóm rỗng**: **84,5 phần trăm** ô báo nhầm thuộc bộ gen **chưa từng có bộ gen nào cùng serovar và cùng tập allele xuất hiện trước
đó**. Phép hậu kiểm không mù vì kho đồng ý với nhãn, mà vì **không có kho**. Bộ gen báo nhầm là bộ gen có kiểu gen **mới**, và luật gọi quá tay đúng trên
chỗ mới.

- **EV1 đạt** (tin 75), nhưng đạt vì lý do khác với lý do em nghĩ: tỉ lệ nhóm nhất quán ở ô báo nhầm là 0,0986 so với **0,0000** ở ô bỏ sót, một con số
  nhỏ so với nhóm rỗng.
- **EV2 trượt** (tin 60): chỉ 9,86 phần trăm có nhóm nhất quán, không phải trên một nửa.
- **EV3 trượt** (tin 55): em đoán ô báo nhầm **ít** nhóm rỗng hơn vì bộ gen mang gene thường thuộc dòng phổ biến. Ngược hẳn, 0,8451 so với 0,4138.
- **EV4 trượt** (tin 50): trong bảy ô có nhóm nhất quán, chỉ một ô có nhóm từ ba thành viên.

## Đợt EW: danh mục riêng theo serovar gần như không sửa được gì

| | tổng ô sai | bỏ sót | báo nhầm |
|---|---|---|---|
| danh mục chung | 100 | 29 | 71 |
| danh mục riêng theo serovar, học theo thời gian | 98 | 29 | 69 |

- **EW1 đạt** (tin 68) nhưng sít sao: giảm đúng **2** ô.
- **EW2 trượt** (tin 72): em đoán báo nhầm giảm ít nhất một phần tư; nó giảm **2,82** phần trăm.
- **EW3 trượt** (tin 60): em đoán có đánh đổi, bỏ sót sẽ tăng; nó **không đổi**.
- **EW4 đạt** (tin 52): tỉ lệ phép hậu kiểm lấy lại được nhích từ 0,2100 lên 0,2143.

Đợt EV giải thích đợt EW: nếu 84,5 phần trăm ô báo nhầm nằm trên kiểu gen chưa từng thấy, thì một phép soát trên kho của chính serovar ấy cũng không thấy
chúng. Soát lại danh mục chỉ sửa được chỗ mà kho **có** bằng chứng.

## Đợt EX: cờ gene yếu gần như không bao giờ nổ

Cờ được định nghĩa là: luật gọi kháng, và mọi họ gene mà bộ gen mang đều có tỉ lệ đi cùng nhãn kháng **dưới 0,5** trong kho cùng serovar có ít nhất 10
bộ gen mang họ ấy.

| cờ | ô đánh dấu | ô sai bắt được | báo nhầm bắt được | bỏ sót bắt được |
|---|---|---|---|---|
| sinh đôi | 265 | 21 | 4 trên 71 | 17 trên 29 |
| gene yếu | **2** | 2 | 2 trên 71 | 0 trên 29 |
| hợp hai cờ | 267 | 23 | 6 trên 71 | 17 trên 29 |

- **EX1 trượt** (tin 65): bắt 2 ô, không phải từ 20.
- **EX2 trượt** (tin 70): 2 so với 4 của cờ sinh đôi.
- **EX3 không phải phép thử** (tin 55): "giá 1,0" tính trên **2** ô đánh dấu không phải một phép đo.
- **EX4 trượt** (tin 50): hợp hai cờ bắt 23 phần trăm số ô sai, không phải từ 40.

Lý do nó không nổ cũng là đợt EV: muốn có bằng chứng "họ gene này thường đi cùng nhãn không kháng" thì kho phải có **từ 10 bộ gen trở lên** mang họ ấy
trong chính serovar ấy, mà ô báo nhầm phần lớn lại nằm ở chỗ kho gần như trống.

## Em đoán sai ở đâu

- **EV2, EV3, EV4:** em dựng sẵn một cơ chế (nhóm nhất quán) rồi đi chốt ba dự đoán quanh nó mà không chốt dự đoán nào cho cơ chế đối thủ (nhóm rỗng).
  Lần sau, khi một dự đoán dựa trên một cơ chế em tự nghĩ ra, phải chốt kèm ít nhất một dự đoán cho cơ chế thay thế.
- **EW2, EW3:** em kỳ vọng danh mục riêng theo serovar sửa được nhiều, vì đợt EU cho thấy lỗi tập trung theo serovar. Nhưng "tập trung theo serovar"
  không có nghĩa là "kho của serovar ấy có bằng chứng".
- **EX1, EX2, EX4:** cùng một gốc. Em dựng một cờ cần bằng chứng trong kho mà chưa kiểm xem kho có bằng chứng không. Đáng lẽ phải đếm trước xem bao nhiêu
  ô báo nhầm có đủ 10 bộ gen cùng họ trong kho.

Ba chỗ sai ấy đều cùng một hình dạng: **em thiết kế công cụ trước khi mô tả xong dữ liệu**. Đợt EU và EV lẽ ra phải chạy xong và đọc kỹ trước khi chốt
EW và EX.

## Kết luận của đêm

Không có thứ gì trong dự án này bắt được ô báo nhầm, và giờ đã biết vì sao: **84,5 phần trăm ô báo nhầm nằm trên kiểu gen chưa từng xuất hiện trong kho**.
Mọi công cụ mà dự án có, phép hậu kiểm sinh đôi, phép soát danh mục, cờ gene yếu, đều cần kho có bằng chứng về chính kiểu gen hoặc chính họ gene ấy. Ô
báo nhầm theo định nghĩa nằm ngoài tầm với của loại công cụ đó.

Bản giao phải nói thẳng điều này: quy trình lấy lại được chừng ba trên năm ô bỏ sót, và không có gì cho ô báo nhầm. Ô báo nhầm là giá phải trả khi mang
một danh mục gene sang quần thể mà nó chưa từng thấy, và cách duy nhất còn lại để giảm nó là thu hẹp danh mục, tức đánh đổi lấy nhiều ô bỏ sót hơn.

## Phép tính lại độc lập

`code/gr1_catalog/verify.py` nay chạy **904 phép kiểm** và in `TAT CA KHOP`. Khối của đêm này đếm lại cặp (thuốc, họ gene) của ô báo nhầm từ bảng thô,
dựng lại trạng thái nhóm bằng groupby thay cho vòng lặp, và kiểm rằng cờ gene yếu không bắt một ô bỏ sót nào. Console:
`results/gr1_era_20261218/verify_console.txt`.

Một việc sửa trong công cụ dựng slide: danh sách ký tự cấm nay có thêm `**` và dấu huyền ngược, vì bản tiếng Việt của deck 91 lọt một chỗ in đậm kiểu
markdown mà phép soát cũ không bắt.
