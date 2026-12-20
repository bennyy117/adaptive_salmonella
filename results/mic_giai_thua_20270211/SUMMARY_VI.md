# Đợt HY: hai kiểu hỏng không tách rời sạch như em tưởng, và chỗ không sạch mới là phần hay

Viết 12:12 ngày 14/12/2026. Chốt trước ở `PREREGISTRATION_HY.md`, viết trước khi có kết quả nào và
trước khi em xem kết quả đợt HV; sửa một ngưỡng rỗng lúc 11:39 cũng trước khi chạy.

**Kết quả đầu dòng.** Thiết kế giai thừa hai nhân hai cho thấy sự tách rời là **bất đối xứng**:

- Sửa **hàm mục tiêu** không động gì tới độ phủ (tác động chéo +0,0005 trên nền tác động chính
  +0,0754). Sạch hoàn toàn.
- Sửa **hiệu chuẩn** thì **có** động tới tỉ lệ bỏ sót, giảm nó từ 0,331 xuống 0,147. Không sạch.

Nhưng cách nó động tới mới là phần đáng giá, và nó **củng cố** luận điểm chứ không bác:

| sửa cái gì | bỏ sót giảm | dám quyết mất | giá mỗi đơn vị |
|---|---|---|---|
| hiệu chuẩn một mình | 0,1840 | 0,0437 | **0,237** |
| hàm mục tiêu một mình | 0,2931 | 0,0080 | **0,027** |

Sửa hàm mục tiêu **rẻ hơn 8,7 lần** trên mỗi đơn vị bỏ sót giảm được. Hiệu chuẩn mua bớt bỏ sót bằng
cách **dè dặt hơn**, tức từ chối trả lời nhiều hơn; hàm mục tiêu mua nó bằng **phân biệt tốt hơn**.

## Bốn nhánh, in cả bốn

| nhánh | là gì | độ phủ | bỏ sót | số mức | dám quyết |
|---|---|---|---|---|---|
| 00 | nền | 0,8433 | 0,3308 | 2,152 | 0,9279 |
| 01 | đổi hàm mục tiêu | 0,8421 | 0,0377 | 2,297 | 0,9199 |
| 10 | đổi hiệu chuẩn | 0,9170 | 0,1469 | 2,684 | 0,8842 |
| 11 | cả hai | **0,9192** | **0,0283** | 2,929 | 0,8744 |

Nhánh 11 tốt nhất ở **cả hai** kết cục, nên HY6 đạt.

## Quy tắc nhất quán trong lại báo, và lần này cài đặt vô tội

Quy tắc chốt trước đòi tỉ lệ bỏ sót của nhánh 01 phải khớp `bo_sot_B` của đợt HS trong vòng 0,01.
Nó báo lệch **0,0139**. Em dừng và chẩn đoán trước khi đọc bất cứ con số nào, đúng như quy tắc đòi.

Nguyên nhân: **tiêu chí nhận ô khác nhau**, không phải cài đặt sai. HY cần từ 20 quan sát **đo chính
xác** vì nó đo cả độ phủ hai phía; HS chỉ cần 20 quan sát **tổng** vì nó chỉ đo phép quyết định. HY
có 51 ô, HS có 80, và 29 ô của HS không đủ điều kiện cho HY.

Phép kiểm quyết định: trên **23 ô chung**, hai đợt khớp **đúng 0,0** ở cả tỉ lệ bỏ sót lẫn số ca
kháng. Cài đặt đúng; quy tắc em viết mới là cái chưa đủ chặt. Lẽ ra nó phải viết là "khớp trên các ô
chung", không phải "khớp theo thuốc".

Lưu ý: đây là lần chạy **thứ hai**. Lần đầu có lỗi thật, dùng tập test đo chính xác cho **cả** phép
quyết định, và chính quy tắc này bắt được (lệch 0,0133, `n_khang` tụt từ 132 xuống 49 ở cefoxitin).
Tệp cũ giữ lại với tên `hy_theo_o_LOI_TAP_TEST.csv`. Nên trong một buổi, quy tắc ấy bắt một lỗi thật
và một báo động giả, và cả hai lần em đều phải dừng để biết là cái nào.

## Chấm

| | nội dung | tin | kết quả |
|---|---|---|---|
| HY1 | tác động chính của dòng lên độ phủ, từ 7 thuốc | 70 | **ĐẠT**, 7 trên 7, +0,0754 |
| HY2 | tác động chính của lớp lên bỏ sót, từ 4 thuốc | 65 | **ĐẠT**, 4 trên 5, am 0,2059 |
| HY3 | không có tác động chéo từ dòng sang bỏ sót | 55 | **TRƯỢT**, am 0,0967, tức 47% tác động chính |
| HY4 | không có tác động chéo từ lớp sang độ phủ | 55 | **ĐẠT**, +0,0005, tức 0,7% |
| HY5 | tương tác nhỏ | 45 | **TRƯỢT**, +0,1746, lớn hơn nửa tác động chính |
| HY6 | nhánh 11 tốt nhất ở cả hai kết cục | 60 | **ĐẠT** |

Sáu phép thử thật, 2 sai.

## Phải sửa luận điểm của bản thảo

Câu cũ: "hai kiểu hỏng độc lập nhau, mỗi kiểu một phép chữa". Câu ấy **quá mạnh một nửa**.

Câu đúng, theo đúng số đo của đợt này:

> **Sửa hàm mục tiêu không động tới độ phủ. Sửa hiệu chuẩn CÓ động tới tỉ lệ bỏ sót, nhưng nó mua
> bằng dè dặt chứ không bằng phân biệt, và đắt hơn 8,7 lần.**

Và tương tác dương 0,1746 nói rằng hai phép chữa **dưới cộng tính**: cộng cả hai được ít hơn tổng hai
phần riêng, vì chúng chữa một phần trùng nhau. Cộng vẫn đáng, vì nhánh 11 vẫn tốt nhất ở cả hai cột,
nhưng không được hứa là cộng dồn.

**Còn mở:** độ phủ của nhánh 11 là 0,9192, vẫn dưới 0,90 ở vài thuốc, và chưa biết vì sao amox clav
đứng ở 0,8654 không nhúc nhích qua cả bốn nhánh.
