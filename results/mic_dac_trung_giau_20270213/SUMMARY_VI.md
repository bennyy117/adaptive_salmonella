# Đợt HZ: đợt này KHÔNG trả lời được câu hỏi nó định trả lời, và quy tắc đọc bắt em nói đúng vậy

Viết 12:16 ngày 14/12/2026. Chốt trước ở `PREREGISTRATION_HZ.md`, sửa một ngưỡng rỗng lúc 11:48 trước
khi chạy, không sửa sau khi chạy. Ghi chú về lần chạy lại ở `GHI_CHU_CHAY_VI.md`.

**Kết quả đầu dòng.** Đợt này dựng một ánh xạ đặc trưng giàu hơn để hỏi "chỗ hỏng có phải vì mô hình
nền yếu không". Nhưng ánh xạ giàu hơn **không cho mô hình mạnh hơn**: độ đồng thuận thiết yếu gộp
theo ca **giảm** từ 0,9428 xuống 0,9261, và chỉ 2 trên 10 thuốc khá lên.

Quy tắc đọc chốt trước viết: *"Nếu HZ1 trượt, tức làm giàu đặc trưng không mạnh hơn, thì đợt này
**không trả lời được** câu hỏi của phản biện và phải nói đúng như vậy, chứ không được đọc thành 'mô
hình mạnh hơn cũng thế'."*

Nên em nói đúng như vậy. **HZ2 và HZ3 đạt, tức bậc thang theo độ phổ biến và chỗ vỡ theo dòng đều còn
nguyên dưới ánh xạ giàu hơn, nhưng đó là bằng chứng YẾU**, vì nhánh so sánh không mạnh hơn nhánh nền.
Câu hỏi của phản biện vẫn để ngỏ.

## Nhưng đợt này cho một thứ khác, và nó khớp với đợt HY

| | độ đồng thuận (điểm) | độ phủ hai phía (tập) | số mức |
|---|---|---|---|
| A, 30 họ gene | **0,9428** | 0,8707 | 2,43 |
| B, thêm 28 cột tương tác | 0,9261 | **0,8855** | 2,51 |

Ánh xạ giàu hơn làm **dự đoán điểm tệ đi** mà **độ phủ tập tốt lên**, ở 7 trên 10 thuốc. Và nó làm
thế bằng cách nới tập ra (2,43 lên 2,51 mức, rộng hơn ở 6 trên 8 thuốc tính được).

Đó đúng là mẫu hình của đợt HY: **mua độ phủ bằng dè dặt, không bằng phân biệt.** Lần này nguồn dè
dặt là chính mô hình, vì thêm tham số trên ít dữ liệu làm xác suất phẳng ra, chứ không phải lớp hiệu
chuẩn. Nên phát biểu của vòng cung mở rộng được một bậc:

> Bất cứ thứ gì làm phân bố dự đoán phẳng hơn đều nâng độ phủ và không chạm vào khả năng phân biệt.
> Lớp hiệu chuẩn làm thế. Một mô hình khớp quá cũng làm thế.

## Quy tắc nhất quán trong lại báo, và lần này lỗi nằm trong bộ chấm của em

Nó báo lệch **0,0605** giữa nhánh A và phép kiểm sức khoẻ 11:42. Em dừng và chẩn đoán.

Cỡ mẫu khớp **đúng 0** ở cả mười thuốc, nên không phải chuyện nhận ô. Nguyên nhân: bộ chấm đối chiếu
nhánh A **đã lọc** chặn nghiệm với phép kiểm sức khoẻ **không lọc**. Chặn nghiệm bỏ 3 ô, trong đó có
amox clav ở Saintpaul vốn chiếm **208 trong 378** quan sát của thuốc ấy, nên trung bình đổi hẳn.

Sửa bộ chấm để đối chiếu trên bản không lọc: lệch về **0,0000** trên cả mười thuốc. Cài đặt đúng.

Đây là lần **thứ ba trong buổi** em trộn bảng đã lọc với bảng không lọc (hai lần trước: cặp số
Kentucky trong bốn tệp và hai bộ slide; mục streptomycin trong tóm tắt HV). Đã ghi vào bộ nhớ.

## Chấm

| | nội dung | tin | kết quả |
|---|---|---|---|
| HZ1 | B nâng độ đồng thuận ở từ 6 thuốc | 55 | **TRƯỢT**, 2 trên 10, gộp theo ca 0,9428 xuống 0,9261 |
| HZ2 | bậc thang theo độ phổ biến còn | 65 | **ĐẠT**, nalidixic 1,000 trừ gentamicin 0,031 bằng 0,969 |
| HZ3 | chỗ vỡ theo dòng còn | 60 | **ĐẠT**, 8 trên 10 thuốc dưới 0,90 |
| HZ4 | B không giảm bỏ sót quá 0,05 | 45 | **ĐẠT**, bỏ sót còn **tăng** 0,3225 lên 0,3549 |
| HZ5 | B cho độ phủ tốt hơn ở từ 6 thuốc | 40 | **ĐẠT**, 7 trên 10 |
| HZ6 | tám họ chọn trùng từ 3 họ với đợt HP | 50 | **ĐẠT**, 5 trên 5 thuốc đối chiếu được |

Sáu phép thử thật, 1 sai.

HZ6 đạt sạch là một phép kiểm sức khoẻ đáng giá: thuật toán chọn tám họ gene mạnh nhất **hoàn toàn
trong tập huấn luyện của từng ô** vẫn tìm lại đúng các họ mà đợt HP tìm ra bằng tương quan toàn cục,
ở cả năm thuốc đối chiếu được. Và chặn khớp quá không báo gì: 0 trên 10 thuốc có khoảng cách huấn
luyện với test vượt 0,15.

## Nghĩa là gì

1. **Câu hỏi của phản biện vẫn để ngỏ.** Phải thử một mô hình nền thật sự mạnh hơn mà vẫn giữ phần
   kiểm duyệt, và tương tác từng đôi trên 58 cột không phải thứ đó.
2. **Nhưng một cách đọc mới mở ra:** độ phủ tốt lên trong khi dự đoán điểm tệ đi là dấu hiệu của dè
   dặt, không phải của hiểu biết. Bất cứ ai báo cáo độ phủ conformal mà không báo độ rộng và độ chính
   xác điểm đều có thể đang báo cáo chuyện mô hình mình phẳng đi.

**Còn mở:** amox clav tụt từ 0,9706 xuống 0,8059 dưới ánh xạ giàu, mạnh nhất trong mười thuốc, và
nó cũng là thuốc ít dữ liệu nhất (378 quan sát). Chặn khớp quá không bắt được vì khoảng cách huấn
luyện với test của nó chỉ 0,0745. Chưa biết đó là khớp quá hay là gì khác.
