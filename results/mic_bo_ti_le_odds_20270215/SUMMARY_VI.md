# Đợt HAA: lần thử thứ hai tìm mô hình mạnh hơn, và cũng không tìm được

Viết 12:35 ngày 14/12/2026. Chốt trước ở `PREREGISTRATION_HAA.md`, không sửa sau khi chạy.

**Kết quả đầu dòng.** Bỏ giả định tỉ lệ odds bằng cách khớp K trừ 1 bộ phân loại nhị phân riêng cho
từng ngưỡng tích luỹ, mỗi bộ chỉ huấn trên những quan sát mà chỉ báo xác định được, nên cả hai kiểu
kiểm duyệt đều vào đúng chỗ. Mô hình linh hoạt hơn hẳn.

Nhưng nó **không mạnh hơn**, nó yếu hơn: độ đồng thuận thiết yếu gộp theo ca **0,9428 xuống 0,7935**.
Chỉ 2 trên 10 thuốc khá lên.

Theo đúng quy tắc đọc đã chốt: *"Nếu HAA1 trượt, tức bỏ tỉ lệ odds cũng không cho mô hình mạnh hơn,
thì sau HAI lần thử thất bại, phát biểu đúng là: trong tầm với của dự án này, không có mô hình nào
mạnh hơn được tìm thấy, và câu hỏi của phản biện phải để vào phần **Giới hạn** chứ không để ngỏ nữa."*

Em ghi đúng vậy. Hai hướng đã thử, cả hai hỏng theo cùng một kiểu.

## Nhưng cả hai lần hỏng theo CÙNG một kiểu, và đó mới là kết quả

| | độ đồng thuận | số mức | bỏ sót | dám quyết |
|---|---|---|---|---|
| nền | 0,9428 | 2,107 | 0,1080 | 0,8577 |
| bỏ tỉ lệ odds | **0,7935** | **4,050** | **0,0331** | 0,8070 |

(Bảng không lọc chặn nghiệm. Bản đã lọc cho cùng hướng nhưng số nhẹ hơn.)

Mô hình linh hoạt hơn làm **dự đoán điểm tệ đi**, **tập rộng gần gấp đôi**, và nhờ đó **bỏ sót giảm**.
Đó đúng là chuyện của đợt HZ và của nhánh hiệu chuẩn trong đợt HY: **mua bằng dè dặt, không bằng
phân biệt.**

Giá mỗi đơn vị bỏ sót giảm được, tức mất bao nhiêu tỉ lệ dám quyết cho mỗi điểm bỏ sót:

| phép chữa | nằm ở đâu | giá mỗi đơn vị |
|---|---|---|
| trọng số cân bằng lớp | hàm mục tiêu | **0,027** |
| gộp chéo dòng cộng trọng số | lớp hiệu chuẩn | 0,237 |
| bỏ tỉ lệ odds | mô hình | **0,677** |

Ba con số này đo trên **ba tập ô khác nhau** (đợt HY cho hai cái đầu, đợt này cho cái cuối), nên đây
là xếp hạng **chỉ báo**, không phải so trực tiếp. Nhưng khoảng cách quá lớn để là ngẫu nhiên: sửa
hàm mục tiêu rẻ hơn chừng hai mươi lăm lần so với bỏ tỉ lệ odds.

## Chặn nghiệm suy biến nói thêm một điều

Loại **21 trên 74 ô**, so với 3 ô ở đợt HZ. Và **19 trong 21** ô bị loại là vì tập **hai phía** của
nhánh mới phủ trọn lưới trên hơn nửa số bộ gen. Tức mô hình linh hoạt hơn không chỉ rộng hơn trung
bình, nó **vô dụng hẳn** ở một phần tư số ô.

## Nhất quán trong, và lần này sạch ngay

Nhánh A khớp phép kiểm sức khoẻ 11:42 với lệch lớn nhất **0,0000** trên cả mười thuốc, tính trên bản
**không lọc** ngay từ đầu. Đây là lần đầu trong buổi quy tắc này không phải gọi lại, vì em đã mang
bài học của đợt HZ vào thẳng bộ chấm.

Số ngưỡng phải lui về tỉ lệ nền vì quá lệch: trung bình 0,66 trên mỗi ô, nhiều nhất 3. Chặn khớp quá
báo 2 trên 10 thuốc, dưới nửa, nên không có dấu hiệu khớp quá.

## Chấm

| | nội dung | tin | kết quả |
|---|---|---|---|
| HAA1 | B nâng độ đồng thuận ở từ 6 thuốc | 60 | **TRƯỢT**, 2 trên 10, 0,9428 xuống 0,7935 |
| HAA2 | B hạ bỏ sót ít nhất 0,05 | 55 | **ĐẠT**, giảm 0,1289 (bản đã lọc) |
| HAA3 | bậc thang còn, chênh từ 0,20 | 70 | **TRƯỢT**, chỉ 0,1093 |
| HAA4 | chỗ vỡ theo dòng còn | 65 | **ĐẠT**, 8 trên 10 thuốc dưới 0,90 |
| HAA5 | B vẫn thua trọng số cân bằng của HS | 45 | **TRƯỢT**, B 0,0210 thấp hơn 0,0390 |
| HAA6 | B làm tập rộng ra ở từ 6 thuốc | 50 | **ĐẠT**, 10 trên 10, 2,37 lên 3,63 |

Sáu phép thử thật, 3 sai.

HAA3 trượt cần đọc cẩn thận: nó trượt **trên tập ô đã lọc**, nơi nalidixic acid chỉ còn 8 ca kháng
thay vì 23 vì phần lớn ô của nó bị chặn nghiệm loại. Bậc thang không biến mất, nó bị **cắt mất phần
đuôi** bởi chính phép lọc. Không được đọc thành "bậc thang hết".

HAA5 trượt là chuyện đáng chú ý: nhánh mới **thắng** trọng số cân bằng về bỏ sót (0,0210 so với
0,0390). Nhưng nó thắng bằng cách nới tập gần gấp đôi, nên theo cột giá nó vẫn là phép chữa **đắt
nhất** trong ba.

## Nghĩa là gì

1. **Câu hỏi của phản biện đóng lại, nhưng đóng vào phần Giới hạn.** Hai cách làm mô hình mạnh hơn,
   làm giàu đặc trưng và bỏ tỉ lệ odds, đều cho mô hình **yếu hơn**. Trong tầm với của dự án này
   không tìm được mô hình mạnh hơn, và bài phải nói vậy.
2. **Một phát biểu chắc hơn thì mở ra.** Ba thứ rất khác nhau, một lớp hiệu chuẩn, một mô hình thừa
   tham số, và một mô hình bỏ ràng buộc, đều nâng độ phủ và hạ bỏ sót theo **cùng một cách**: làm
   phân bố dự đoán phẳng hơn. Chỉ **một** thứ trong cả vòng cung mua được bằng phân biệt, là trọng
   số cân bằng lớp trong hàm hợp lý, và nó rẻ hơn hai mươi lăm lần.

**Còn mở:** vẫn chưa biết có mô hình nào vừa mạnh hơn vừa giữ được kiểm duyệt hay không. Hai hướng
đã loại. Hướng chưa thử: tăng cường gradient trên chính hàm hợp lý có kiểm duyệt, tức phải tự viết
phần đạo hàm.
