# Đợt HV: nhiều dòng không mua được độ phủ, nó mua được sự hữu dụng

Viết 12:03 ngày 14/12/2026. Chốt trước ở `PREREGISTRATION_HV.md`, không sửa sau khi chạy.

**Kết quả đầu dòng.** Em hỏi cần bao nhiêu dòng trong tập huấn luyện thì bảo đảm mới giữ, và dự rằng
độ phủ sẽ tăng theo số dòng. **Sai, và sai theo một cách đáng giá hơn.** Độ phủ của cách tốt nhất
gần như **phẳng** theo số dòng, đạt 0,9581 ngay với **hai** dòng. Cái thay đổi theo số dòng không
phải độ phủ, mà là **tỉ lệ tập vô dụng**: 0,375 ở hai dòng xuống 0,073 ở bảy dòng.

Năm trong sáu dự đoán **trượt**. Đây là đợt trượt nhiều nhất của cả vòng cung.

## Bảng thật, không lọc chặn nghiệm

| số dòng | số ô | độ phủ A | độ phủ C | độ phủ D | số mức D | **tỉ lệ vô dụng D** |
|---|---|---|---|---|---|---|
| 2 | 106 | 0,8651 | 0,9262 | 0,9581 | 4,135 | **0,375** |
| 3 | 142 | 0,8478 | 0,8938 | 0,9463 | 3,805 | 0,303 |
| 4 | 147 | 0,8638 | 0,8914 | 0,9294 | 2,993 | 0,145 |
| 5 | 148 | 0,8713 | 0,9089 | 0,9379 | 3,005 | 0,129 |
| 7 | 74 | 0,8765 | 0,9114 | 0,9356 | 2,679 | 0,073 |

Tỉ lệ vô dụng **giảm đơn điệu** qua cả năm mức. Bề rộng cũng giảm, trừ một chỗ đảo nhỏ ở k bằng 5.
Độ phủ thì không có xu hướng nào.

Điều này đúng với lý thuyết conformal chứ không trái: **bảo đảm giữ được theo cấu trúc ở mọi số
dòng**. Cái mà dữ liệu mua được là **hiệu quả**, tức tập hẹp lại và ít tập rỗng nghĩa đi. Em đã đi
tìm xu hướng ở sai chỗ.

## Quy tắc đọc chốt trước đã cứu em khỏi một câu sai

Chốt trước viết: "Nếu HV2 trượt, tức hai dòng đã đủ, thì đó là một kết quả mạnh và bất ngờ và phải
kiểm kỹ xem có phải ở k bằng 2 tập điểm lệch quá nhỏ nên ngưỡng về tối đa không."

Đã kiểm, và lời giải thích ấy **bị bác**: **không ô nào** có dưới 19 điểm hiệu chuẩn (trung vị 311 ở
k bằng 2, tính trên toàn bộ ô), nên ngưỡng không hề hoá vô dụng vì cỡ mẫu.

Nhưng phép kiểm ấy dẫn tới lời giải thích **đúng**. Chặn nghiệm suy biến loại **40 trên 106 ô ở k
bằng 2** nhưng chỉ **2 trên 74 ô ở k bằng 7**. Tức con số "k bằng 2 đạt 0,9460" trong bảng đã lọc là
con số của **những ô sống sót**, còn những ô nó sụp thì đã bị loại. Bảng ở trên là bảng không lọc, và
nó mới là bảng phải đọc.

Nếu không có quy tắc ấy, em đã viết "hai dòng là đủ" lên đầu bản tóm tắt, và câu đó sai.

## Nhất quán trong

Ở k bằng 7, nhánh A lệch trung bình **0,0263** so với `phu_hep` của đợt HR và nhánh C lệch **0,0078**
so với `phu_rong`, cả hai dưới ngưỡng 0,05 đã chốt. Lưu ý đợt này hạ ngưỡng số dòng tối thiểu từ 5
xuống 2 vì đó chính là biến đang đo, nên mọi số liệu chỉ so trong nội bộ đợt.

## Chấm

| | nội dung | tin | kết quả |
|---|---|---|---|
| HV1 | độ phủ của D tăng theo k ở từ 7 thuốc | 70 | **TRƯỢT**, 4 trên 9, rho trung bình am 0,056 |
| HV2 | ở k bằng 2, D dưới 0,90 ở từ 7 thuốc | 60 | **TRƯỢT**, 0 trên 9 |
| HV3 | mức lợi bão hoà | 55 | **TRƯỢT**, cả hai mức tăng đều âm |
| HV4 | A tăng ít hơn D | 50 | **TRƯỢT**, A tăng 0,0101 còn D giảm 0,0083 |
| HV5 | số mức của D giảm khi k tăng | 45 | **ĐẠT**, 6 trên 9, 3,096 xuống 2,923 |
| HV6 | có một ngưỡng k mà dưới đó D không hơn A | 40 | **TRƯỢT**, D hơn A ở 15 trên 18 cặp k thấp |

Sáu phép thử thật, 5 sai. Dự báo 2,80 lần sai trên 6, nên em **tự tin quá mức rất nặng** ở đợt này,
đúng kiểu mà phân tích hiệu chuẩn 11:49 đã chỉ ra: em đặt độ tin 70 và 60 cho hai phép **đếm**.

## Nghĩa là gì

Khuyến nghị thực dụng đổi hình. Không phải "cần ít nhất N dòng thì bảo đảm mới giữ". Mà là:

> **Bảo đảm giữ ở mọi số dòng. Số dòng quyết định bao nhiêu lần bạn nhận được một câu trả lời có
> nghĩa.** Với hai dòng, hơn một phần ba số tập phủ trọn lưới pha loãng, tức mô hình thừa nhận nó
> không biết. Với bảy dòng, con số ấy còn 7%.

Đó là câu nên viết vào phần Bàn luận, và nó mạnh hơn câu em định viết, vì nó nói đúng thứ mà người
triển khai cần biết: thêm dòng không làm bảo đảm an toàn hơn, nó làm hệ thống **dùng được** nhiều hơn.

## Một chỗ em suýt viết sai, và cách bắt được

Bản nháp đầu của mục này ghi streptomycin là một bất thường: "độ phủ giảm rõ khi thêm dòng, 0,9302 ở
k bằng 2 xuống 0,8169 ở k bằng 3". Con số ấy lấy từ bảng **đã lọc** chặn nghiệm, trong khi bảng
chính của mục này là bảng **không lọc**. Trộn hai bảng.

Tính lại không lọc, streptomycin **không bất thường chút nào**, nó là ví dụ **sạch nhất** của chính
phát hiện:

| số dòng | độ phủ D | **tỉ lệ vô dụng D** | số ô |
|---|---|---|---|
| 2 | 0,9922 | **0,8869** | 7 |
| 3 | 0,9139 | 0,5361 | 14 |
| 4 | 0,9204 | 0,3500 | 14 |
| 5 | 0,9037 | 0,1676 | 14 |
| 7 | 0,9056 | 0,1370 | 7 |

Với hai dòng, streptomycin đạt độ phủ **0,9922** bằng cách để **88,7%** số tập phủ trọn lưới. Nó gần
như từ chối trả lời hoàn toàn, và độ phủ gần tuyệt đối là **hệ quả của chuyện từ chối ấy**, không
phải thành tích. Đúng y luận điểm của mục này, ở dạng cực đoan nhất.

**Còn mở:** tám serovar vẫn là trần của đoàn hệ này, nên k bằng 7 là tất cả những gì đo được, và chưa
biết đường cong tỉ lệ vô dụng có tiếp tục xuống khi có nhiều dòng hơn hay nó chạm sàn.
