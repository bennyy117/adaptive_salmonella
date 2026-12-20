# Bổ sung O (làm sau khi đã thấy J tới N): danh mục ở mức allele

Viết sau khi đã thấy toàn bộ kết quả J tới N. **Không phải chốt trước.** Ghi rõ để khỏi bị đọc lẫn.

## Đã thấy gì mà dẫn tới phần này

1. Ba cặp liệt sai và một cặp thiếu đều nằm ở kháng sinh aminoglycoside hoặc quinolone, không ở
   bảy thuốc chính.
2. Danh mục sửa hạ báo nhầm gộp từ 0,0360 xuống 0,0067 ngoài mẫu, nhưng mô hình học **vẫn** hơn
   luật sửa ở gentamicin (+0,0588 AP) và sulfisoxazole (+0,0395 AP).
3. Đợt N cho thấy thêm **một** họ nữa vào luật sửa không cải thiện gì ngoài mẫu ở cả 9 thuốc đo
   được. Vậy phần còn lại không nằm ở mức họ.
4. Đếm allele trong `unified_raw_calls.csv` (đếm trước khi viết phần này): họ `aph` ở cohort ngoài
   gồm `aph(3'')-Ib` 423, `aph(6)-Id` 417, `aph(3')-Ia` 104, `aph(6)-Ic` 77, `aph(3')-IIa` 76,
   `aph(4)-Ia` 60. Họ `aac` gồm `aac(3)-VIa` 146, `aac(3)-IId` 75, `aac(3)-IVa` 60,
   `aac(6')-Ib4` 24, `aac(3)-IIg` 3, `aac(6')-IIc` 3, `aac(3)-Id` 2.

## Giả thuyết, viết trước khi đo phần O

`canon.canon` gộp theo tiền tố ba chữ, nên một họ có thể trộn các enzyme có phổ khác nhau. Cụ thể,
`aph(3'')-Ib` và `aph(6)-Id` là strA và strB, phosphotransferase của **streptomycin**; `aph(3')` và
`aph(4)` là của kanamycin, neomycin, hygromycin. Không enzyme nào trong số đó nhận gentamicin làm
chất nền. Trong khi đó AAC(3) nhận gentamicin, AAC(6')-II nhận gentamicin, còn **AAC(6')-I thì
không** (nó acetyl hoá amikacin và tobramycin mà bỏ qua gentamicin), và ANT(2'') thì nhận.

Nếu đúng vậy thì luật mức allele cho gentamicin là `aac(3)`, `aac(6')-II`, `ant(2'')`, và nó phải
hơn cả luật họ gốc lẫn luật họ sửa; đồng thời người mang `aac(6')-Ib` phải **không** kháng
gentamicin, dù `aac` đang được liệt cho gentamicin trong cả hai danh mục.

Phần này đo bốn thứ:
- **O1.** Tỉ lệ kháng của tập đơn từng allele aminoglycoside, kèm khoảng Wilson.
- **O2.** Luật allele cho gentamicin, viết từ cơ chế **chứ không khớp số**, so với hai luật họ, trên
  cohort ngoài và trên cohort nội bộ.
- **O3.** Mô hình học trên ma trận allele, giao thức giữ lại một serovar, có còn hơn luật allele ở
  gentamicin và sulfisoxazole không. Nếu không còn thì phần hơn của mô hình học ở hai thuốc đó cũng
  là độ phân giải của tầng từ vựng, không phải sinh học.
- **O4.** Họ nào trong 30 họ là họ trộn: so tỉ lệ kháng giữa các allele trong cùng một họ.

## Không được nói
- Cơ chế viết ở trên là tri thức sẵn có về enzyme, không phải phát hiện của đợt này. Phần đo được
  là **tầng từ vựng của dự án đã bỏ mất nó**, và bỏ mất bao nhiêu.
