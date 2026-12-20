# Chốt trước, đợt BN: thêm cột beta lactamase vào ma trận rồi chạy lại (08/12/2026, đêm thứ mười ba)

## Chuyện gì đang treo

Đêm qua đợt BK thấy ma trận accessory 4.073 cột **không có một cột beta lactamase nào**, và mức phạt
thời kỳ tách hoàn toàn theo ranh giới ấy: ba thuốc có cột cơ chế phạt trung bình +0,0900, bốn thuốc
beta lactam không có cột nào phạt trung bình +0,2559. Deck 71 ghi rằng đêm sau phải kiểm bằng cách
thêm cột vào rồi chạy lại, có chốt trước.

Và còn một chỗ nữa, sẵn trong dữ liệu, em thấy khi chuẩn bị đợt này: **ma trận 30 cột họ gene có đủ
tám họ beta lactamase** (`blaCARB` 73 bộ gen, `blaCMY` 66, `blaTEM` 48, cùng `blaCTX-M`, `blaFOX`,
`blaHERA`, `blaOXA`, `blaSHV`). Nghĩa là mô hình "30 cột" mà đợt P thấy gần như không bị phạt thời kỳ
(+0,010 so với +0,173) **có** cơ chế, còn mô hình 4.073 cột thì không. Điều đọc thứ nhất của đợt P
("mức phạt tỉ lệ với số chiều") vì thế có một lời giải thích cạnh tranh: không phải số chiều, mà là
**có cơ chế trong không gian hay không**.

Đợt này tách hai thứ ấy bằng một thiết kế chéo.

## Những gì em đã biết trước khi chạy

- Số bộ gen nội bộ mang từng họ beta lactamase (đã đếm): `blaCARB` 73, `blaCMY` 66, `blaTEM` 48,
  `blaCTX-M` 2, `blaFOX` 1, `blaHERA` 1, `blaOXA` 1, `blaSHV` 1.
- Mức phạt thời kỳ theo thuốc ở ma trận accessory (đợt BK): FIS 0,0700; CHL 0,0816; TET 0,1183;
  AMP 0,1340; FOX 0,2857; AUG 0,2963; AXO 0,3077.
- Đợt P: ma trận 30 cột cho mức phạt gộp +0,010 ở thời kỳ cũ, ma trận accessory +0,173 (đợt S sửa
  thành +0,115 gộp).
- Em **chưa** chạy một mô hình nào trên ma trận accessory có thêm cột beta lactamase, và chưa chạy ma
  trận 30 cột đã bỏ cột beta lactamase.

## Định nghĩa, chốt trước khi chạy

**Bốn không gian đặc trưng**, thiết kế chéo giữa số chiều và có cơ chế hay không:

| | **có** cột beta lactamase | **không** có |
|---|---|---|
| nhiều chiều | (c) accessory 4.073 cột **cộng tám cột họ beta lactamase** | (a) accessory 4.073 cột |
| ít chiều | (b) ma trận 30 cột họ gene | (d) ma trận 30 cột **bỏ tám cột beta lactamase**, còn 22 |

Tám cột thêm vào ở (c) lấy thẳng từ ma trận họ gene 30 cột, nhị phân, không đổi gì.

**Đo.** Như mọi đợt: bỏ sót gộp ở ngưỡng 0,5, nhánh chia ngẫu nhiên (CV 5 phần, ba hạt 20261208, 1, 2,
lấy trung bình xác suất) và nhánh vượt thời kỳ. **Mức phạt** = vượt thời kỳ trừ chia ngẫu nhiên, trên
cùng tập kiểm. Mô hình: L2 ở C bằng 1 (mốc của đợt P) và L1 với C chọn trung thực trên lưới 0,01 tới
10 bằng CV trong tập huấn luyện.

**Bốn thuốc beta lactam** = AMP, AUG, AXO, FOX. **Ba thuốc đối chứng** = CHL, FIS, TET.

## Dự đoán, viết trước khi chạy

**BN1, phép chính.** Với bốn thuốc beta lactam, thêm tám cột vào ma trận accessory (từ (a) sang (c))
cắt mức phạt thời kỳ **ít nhất một nửa**. Tin chừng 65 phần trăm.

**BN2.** Bỏ tám cột khỏi ma trận 30 cột (từ (b) sang (d)) làm mức phạt của bốn thuốc beta lactam
**tăng ít nhất 0,05**. Tin chừng 60 phần trăm.

**BN3.** Ở không gian (c) với L1, cột beta lactamase được chọn với hệ số dương ở ít nhất 3 trong 4
thuốc beta lactam. Tin chừng 70 phần trăm.

**BN4, đối chứng âm.** Với ba thuốc đối chứng, mức phạt đổi dưới 0,03 giữa (a) và (c). Tin chừng 60
phần trăm.

**BN5.** Trong thiết kế chéo, hiệu "có cơ chế trừ không có cơ chế" (trung bình qua hai mức chiều) lớn
hơn hiệu "ít chiều trừ nhiều chiều" (trung bình qua hai mức cơ chế), tính trên bốn thuốc beta lactam.
Tin chừng 55 phần trăm.

**BN6.** Dù thêm cột, không không gian nào ở không mô hình nào bỏ sót ít hơn luật tra gene (0,0702 ở
thời kỳ cũ). Tin chừng 75 phần trăm.

## Luật đọc kết quả, chốt trước

- BN1 và BN2 đạt: điều đọc thứ nhất của đợt P phải viết lại thành "mức phạt phụ thuộc việc không gian
  có chứa cơ chế hay không", và giả thuyết đêm qua trở thành một kết quả có chốt trước.
- BN1 trượt: giả thuyết đêm qua sai, mối liên hệ giữa cột cơ chế và mức phạt chỉ là trùng hợp trên bảy
  thuốc, và phải ghi đúng như vậy.

## Phải báo dù kết quả thế nào

- Bảng bốn không gian nhân hai mô hình nhân hai thời kỳ nhân hai nhánh.
- Mức phạt theo từng thuốc cho cả bốn không gian.
- Hệ số của tám cột beta lactamase ở không gian (c), cho cả L1 và L2.

## Không được nói

- Một cohort Typhimurium và một cách cắt thời kỳ; không nói gì về cohort khác.
- Tám cột lấy từ ma trận họ gene nên chúng là **mức họ**, không phải mức allele; thêm chúng vào không
  phải là chú giải lại.
