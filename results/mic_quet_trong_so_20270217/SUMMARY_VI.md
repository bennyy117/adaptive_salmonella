# Quét hệ số trọng số lớp: cân bằng là một mức sàn hay một núm vặn được

Đo 14:06 ngày 14/12/2026. **Đây là phép đo mô tả, KHÔNG chốt trước**, nên không có dự đoán nào vào sổ
cái. Nó ra đời từ một phép kiểm khả thi đã giết một đợt khác.

## Vì sao có phép đo này

Phần Giới hạn của bản thảo tự nhận: **siêu tham số được cố định chứ không dò**, và "một bản dò có thể
tốt hơn". Đó là một chỗ hở thật, và người phản biện sẽ chọc đúng vào đó.

Em định chốt trước một đợt hỏi quan hệ bề rộng với giá có đúng **bên trong** một phép chữa không, chứ
không chỉ giữa bốn phép chữa. Phép kiểm khả thi cho thấy tỉ số giá sẽ suy biến (chỉ 23 ô đủ ca kháng,
và trọng số cân bằng kéo bỏ sót từ 0,1167 xuống 0,0192 ngay trong một bước, nên quá đó mẫu số gần như
bằng không). Đợt chết. **Nhưng cái quét ấy vẫn chạy được như một phép đo**, và nó trả lời cả hai câu.

## Cách đo

Trọng số là `cân_bằng ** ts`, chuẩn lại cho tổng bằng n. `ts = 0` là không trọng số, `ts = 1` là cân
bằng đầy đủ, `ts = 2` là quá mức. Năm hệ số, đường ống chia đôi chuẩn, bỏ một serovar, **bảy thuốc có
điểm gãy CLSI** (không phải mười, vì ba thuốc kia không có điểm gãy; và `H.CLSI` còn chứa ba thuốc
ngoài bộ mười thuốc của bài nên phải giao lại). Còn **22 ô** sau chặn nghiệm suy biến, trên 5 thuốc.

## Kết quả một: nửa trọng số ăn đứt trọng số đầy đủ

| hệ số | bề rộng | tỉ số bề rộng | dám quyết | bỏ sót | giá mỗi đơn vị |
|---|---|---|---|---|---|
| 0,0 | 1,896 | 1,000 | 0,886 | 0,1131 | nền |
| **0,5** | **1,925** | **1,015** | **0,875** | **0,0269** | **0,129** |
| 1,0 (cân bằng) | 2,168 | 1,143 | 0,869 | 0,0269 | 0,196 |
| 1,5 | 2,393 | 1,262 | 0,808 | 0,0126 | 0,780 |
| 2,0 | 2,971 | 1,567 | 0,659 | 0,0126 | 2,262 |

**Hệ số 0,5 cho đúng cùng tỉ lệ bỏ sót với cân bằng đầy đủ (0,0269), mà nới tập ít hơn gần mười lần
(1,015 so với 1,143) và mất ít lời gọi chắc hơn (0,0111 so với 0,0169).** Giá 0,129 so với 0,196.

Tức **trọng số cân bằng vọt quá mức**. Cấu hình bài đang khuyến nghị không phải cấu hình tốt nhất, và
bài phải nói thế.

Quá mức cân bằng thì giá nổ: hệ số 2,0 tốn **2,262** mỗi đơn vị, gấp mười bảy lần hệ số 0,5, để đổi
lấy thêm 0,0143 bỏ sót. Nên **cân bằng không phải một núm vặn được theo hướng tăng**; hướng duy nhất
còn lợi là **giảm**.

## Kết quả hai: quan hệ bề rộng với giá đúng cả bên trong một phép chữa

| | xếp hạng, rho | độ lớn, r |
|---|---|---|
| **trong** một phép chữa, 4 điểm | **1,000** | 0,977, p 0,023 |
| **giữa** bốn phép chữa, 4 điểm | 0,800 | 0,993, p 0,007 |

Xếp hạng **hoàn hảo** bên trong một phép chữa, tức **sạch hơn** so với giữa các phép chữa, nơi có một
cặp đảo. Nên quan hệ ấy là tính chất của chính cơ chế đánh đổi, không phải sự trùng hợp của bốn phép
chữa khác loại.

Nhưng **độ dốc không chuyển được**: 4,103 bên trong so với 0,712 giữa các phép chữa, và chặn tại tỉ số
1,0 là am 0,172 chứ không phải 0,027. Khác ô, khác nền, và đường cong bên trong dốc hơn vì nó đang leo
một đường lợi ích bão hoà. **Cái chuyển được là hình dạng và chiều, không phải con số.**

## Cái này sửa gì trong bản thảo

1. Phần Giới hạn phải bớt câu "siêu tham số không dò" và nói rõ: siêu tham số quan trọng nhất **đã**
   được quét, và kết quả là cấu hình đang dùng **hơi quá tay**.
2. Luận điểm trung tâm mạnh thêm một bậc: quan hệ đúng cả giữa lẫn trong phép chữa.
3. Thêm một khuyến nghị dùng được: **dùng nửa trọng số cân bằng**, không phải cân bằng đầy đủ.

## Điều phép đo này KHÔNG nói

Nó chạy trên **22 ô, 5 thuốc**, đường ống chia đôi chuẩn, một hạt giống chia. Nó **không** là phép thử
chốt trước, nên nó là giả thuyết cho một đợt sau chứ không phải kết luận. Và nó không nói hệ số 0,5 là
tối ưu; nó chỉ nói 0,5 **trội hơn** 1,0 trên bộ ô này.
