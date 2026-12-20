# Chốt trước, đợt BP: hai luật còn thiếu của danh mục máy (08/12/2026, đêm thứ mười ba)

## Chuyện gì đang treo

Đợt AW để lại hai chỗ hở trong danh mục máy, và cả hai đã nằm trong danh sách còn treo từ đêm thứ bảy:

1. **Spectinomycin không có luật nào.** Không allele nào trong 114 allele có chữ SPECTINOMYCIN trong
   `Subclass`; NCBI xếp các gene `aadA` vào STREPTOMYCIN. Hậu quả: 16 trên 16 ô kháng spectinomycin bị
   bỏ sót, và chúng chiếm 16 trong 21 ô bỏ sót gộp của tám thuốc mới.
2. **Luật macrolide quá rộng.** Nó nhận mọi allele có chữ MACROLIDE trong `Class`, nên lôi cả `estX`
   (Subclass TYLOSIN) vào azithromycin; `estX` gây 3 trong 7 ô báo nhầm azithromycin.

Hai sửa này **do kết quả của đợt AW gợi ra**, nên phần lợi đo được là chặn trên, không phải ước lượng
không thiên lệch. Em ghi rõ điều đó và thêm một phép kiểm giữ lại một serovar để xem phần lợi có đều
không.

## Những gì em đã biết trước khi chạy

- Đợt AW: spectinomycin 264 ô có nhãn, 16 ô kháng, 16 ô bỏ sót, 0 báo nhầm; 15 trên 16 bộ gen ấy mang
  `aadA1`. Vì thế dự đoán BP2 dưới đây **được thông tin sẵn**.
- Đợt AW: azithromycin 1.342 ô, 3 ô kháng, 0 bỏ sót, 7 báo nhầm, trong đó `estX` 3 ô, `ere(A)` 2 ô,
  `acrB_R717L` 1 ô, `mph(E)` với `msr(E)` 1 ô.
- Em **chưa** đếm có bao nhiêu bộ gen **nhạy** spectinomycin mang `aadA`, nên chi phí báo nhầm của
  luật mới là chỗ chưa biết, và đó là phần có thông tin nhất của đợt này.

## Định nghĩa, chốt trước khi chạy

**Danh mục máy v2** = danh mục của đợt AV, đổi đúng hai chỗ:

- **Thêm SPT**: allele có `Subclass` chứa STREPTOMYCIN **và** ký hiệu có gốc họ là `aadA` hoặc
  `ant(3'')`. Cơ chế: ANT(3'') adenylyltransferase gây kháng cả streptomycin lẫn spectinomycin.
- **Siết AZM**: chỉ nhận allele có `Subclass` chứa AZITHROMYCIN hoặc ERYTHROMYCIN, bỏ điều kiện "Class
  chứa MACROLIDE".

Mọi luật khác giữ nguyên. Cột STR không đổi.

**Chấm.** Mười sáu thuốc của đợt BA, cohort ngoài. Báo v1 và v2 cạnh nhau. Thêm phép giữ lại một
serovar (tám vòng) để xem phần lợi có đều giữa các serovar không; luật không học từ nhãn nên giữ lại
serovar chỉ là cách chia để nhìn, không phải để chọn.

## Dự đoán, viết trước khi chạy

**BP1, phép chính (chỗ chưa biết).** Sau khi thêm luật, tỉ lệ báo nhầm của spectinomycin **không quá
0,10**. Tin chừng 55 phần trăm.

**BP2 (được thông tin sẵn từ đợt AW).** Ô bỏ sót spectinomycin xuống còn **không quá 2**. Tin chừng 70
phần trăm.

**BP3.** Siết luật macrolide bỏ được **ít nhất 3** ô báo nhầm azithromycin mà **không** thêm ô bỏ sót
nào. Tin chừng 60 phần trăm.

**BP4.** Tổng ô sai trên mười sáu thuốc giảm **ít nhất 10** ô. Tin chừng 60 phần trăm.

**BP5.** Phần lợi đều: ít nhất 6 trên 8 serovar có số ô sai giảm hoặc giữ nguyên. Tin chừng 60 phần
trăm.

**BP6.** Cột streptomycin **không đổi một ô nào** giữa v1 và v2. Tin chừng 85 phần trăm.

## Luật đọc kết quả, chốt trước

- BP1 và BP4 đạt: v2 vào bản bàn giao như danh mục được khuyến nghị, kèm câu "hai dòng này do kết quả
  gợi ra, nên phần lợi là chặn trên".
- BP1 trượt: luật spectinomycin đổi 16 ô bỏ sót lấy quá nhiều báo nhầm, và tốt hơn là ghi rằng
  spectinomycin **không dự đoán được** bằng danh mục gene trên dữ liệu này.

## Phải báo dù kết quả thế nào

- Bảng mười sáu thuốc, v1 so với v2: ô kháng, bỏ sót, báo nhầm.
- Danh sách allele mà hai luật mới thêm vào hoặc bỏ ra.
- Bảng tám serovar.

## Không được nói

- Hai sửa này do kết quả gợi ra; không được gọi phần lợi là bằng chứng ngoài mẫu.
- Spectinomycin chỉ có nhãn chữ, không có ô nguồn MIC, nên không kiểm được ngưỡng của phòng ghi.
