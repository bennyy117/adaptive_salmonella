# Chốt trước, đợt AW: thử luật tra gene trên chín thuốc chưa từng dùng (08/12/2026, đêm thứ bảy)

## Chuyện gì đang treo

Mọi phép chấm của dự án tới giờ dùng mười thuốc, và danh mục đã được sửa trên chính mười thuốc ấy. Cohort
ngoài có nhãn phòng thí nghiệm cho những thuốc khác mà chưa đêm nào chấm. Viết luật trước, đoán trước tỉ
lệ bỏ sót và báo nhầm, rồi mới đọc nhãn: đó là phép thử ngoài mẫu thật sự của chính sản phẩm của dự án.

## Những gì em đã biết trước khi chạy

- Số bộ gen trong cohort ngoài có bản ghi lab (đã đếm, chưa nhìn tỉ lệ kháng): ceftiofur 1.806,
  trimethoprim với sulfamethoxazole 1.795, streptomycin 1.440, azithromycin 1.344, kanamycin 586,
  cefotaxime 299, trimethoprim 299, meropenem 267, spectinomycin 264 (bốn thuốc sau chỉ có chữ ghi).
- **Streptomycin không mới:** đêm 29/11 đã chấm nó trên nhãn broth của cohort ngoài (381 bộ gen): `aadA`
  một mình kháng chừng một nửa, cặp strA strB kháng 95 phần trăm, báo nhầm chủ yếu do `aadA1`. Nên mọi dự
  đoán về streptomycin không đếm là phép thử mới, và nó không vào con số gộp chính.
- Nội bộ: trimethoprim với sulfamethoxazole (chữ `Cot`) đã được đêm 06/12 chấm; ceftiofur (chữ `Tio`, 9
  bộ gen) chưa ai chấm.
- Ngưỡng (trang NARMS, đã đọc): ceftiofur nhạy đến 2, trung gian 4, kháng từ 8; trimethoprim với
  sulfamethoxazole nhạy đến 2/38, kháng từ 4/76; azithromycin nhạy đến 16, kháng từ 32; kanamycin nhạy đến
  16, trung gian 32, kháng từ 64; streptomycin (từ 2014) nhạy đến 16, kháng từ 32; cefotaxime và meropenem
  nhạy đến 1, trung gian 2, kháng từ 4.

## Định nghĩa, chốt trước khi chạy

**Nhãn.** Cohort ngoài 2.518 bộ gen. Với mỗi (bộ gen, thuốc): nếu có bản ghi không phải máy ghi chữ
Resistant hay Susceptible thì dùng chữ ấy (đa số nếu nhiều bản ghi, hòa thì bỏ); bản ghi chữ Intermediate
thì bỏ ô. Nếu không có chữ, dùng MIC đơn vị mg/L của bản ghi `Laboratory Method`, xếp lớp theo ngưỡng trên
(dấu `<=` với giá trị đến ngưỡng nhạy là S; dấu `>` với giá trị từ ngưỡng kháng trừ một bậc là R; không dấu
thì theo giá trị; trung gian bỏ). Cột `nguồn` ghi "chữ" hay "MIC".

**Luật.** Danh mục máy của đợt AV (cùng bảng allele, cùng cách gán 35 allele thiếu), với luật từ Subclass
sang thuốc viết trước:

| thuốc | allele được tính |
|---|---|
| ceftiofur, cefotaxime | BETA-LACTAM và Subclass có CEPHALOSPORIN hoặc CARBAPENEM |
| meropenem | Subclass có CARBAPENEM |
| trimethoprim với sulfamethoxazole, trimethoprim | Subclass có TRIMETHOPRIM |
| azithromycin | Class hoặc Subclass có MACROLIDE, hoặc Subclass có AZITHROMYCIN |
| kanamycin | Subclass có KANAMYCIN |
| streptomycin | Subclass có STREPTOMYCIN |
| spectinomycin | Subclass có SPECTINOMYCIN |

**Cổng chấm.** Độ nhạy của một thuốc chỉ chấm khi có từ 10 ô kháng; tỉ lệ báo nhầm khi có từ 10 ô nhạy.
**Gộp chính** = cộng ô của tám thuốc mới trừ streptomycin.

## Dự đoán, viết trước khi chạy

**AW1, phép chính.** Gộp tám thuốc: tỉ lệ bỏ sót không quá 0,08 và tỉ lệ báo nhầm không quá 0,03. Tin
chừng 55 phần trăm.

**AW2.** Ceftiofur: bỏ sót không quá 0,05 và báo nhầm không quá 0,01. Tin chừng 65 phần trăm.

**AW3.** Trimethoprim với sulfamethoxazole: bỏ sót không quá 0,10 và báo nhầm không quá 0,05. Tin chừng 60
phần trăm.

**AW4.** Kanamycin: bỏ sót không quá 0,15 và báo nhầm không quá 0,05. Tin chừng 50 phần trăm.

**AW5.** Azithromycin có dưới 30 ô kháng; nếu có từ 10 ô kháng thì độ nhạy từ 0,5. Tin chừng 50 phần trăm.

**AW6 (không phải phép thử mới).** Streptomycin: báo nhầm từ 0,05. Tin chừng 70 phần trăm.

**AW7.** Nội bộ, ceftiofur: chỉ chấm các năm có ít nhất một chữ `Tio` trong kiểu hình (ngoài các năm ấy coi
như không thử); luật bỏ sót không quá 1 bộ gen kháng và báo nhầm không quá 3. Tin chừng 60 phần trăm.

## Luật đọc kết quả, chốt trước

- AW1 đạt: luật tra gene, với danh mục viết từ Subclass mà không nhìn nhãn, giữ được chất lượng trên thuốc
  chưa từng dùng; đây là bằng chứng ngoài mẫu mạnh nhất dự án có cho luật.
- AW1 trượt: em liệt thuốc và allele gây hụt; câu "luật tra gene khái quát được" phải hẹp lại theo đó.

## Phải báo dù kết quả thế nào

- Bảng mỗi thuốc: ô có nhãn (chữ, MIC), ô kháng, bỏ sót, báo nhầm, tỉ lệ, F1.
- Các ô bỏ sót và báo nhầm của từng thuốc mới, nhóm theo allele mang và serovar.
- Chạy cả hai nhánh nhãn (chỉ chữ, chỉ MIC) cho các thuốc có đủ ô.

## Không được nói

- Chữ ghi của các phòng có thể theo ngưỡng khác NARMS; với thuốc chỉ có chữ, em không kiểm được ngưỡng.
- Đây là một cohort, tám serovar; "khái quát" chỉ có nghĩa là sang thuốc khác trong cùng cohort.
