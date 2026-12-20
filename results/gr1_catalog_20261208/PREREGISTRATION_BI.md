# Chốt trước, đợt BI: 52 ô bỏ sót ở bộ gen mang allele thật ra là gì (08/12/2026, đêm thứ mười một)

## Chuyện gì đang treo

Đợt BA chia sai số còn lại của luật làm hai dân số: 50 ô bỏ sót ở 984 bộ gen trống allele (chuyện cấp
mẫu) và **52 ô ở 1.534 bộ gen mang allele**. Nhóm thứ hai chưa ai mở ra xem. Nó là nhóm duy nhất có
thể chứa một **dòng danh mục còn thiếu**, nên nó là chỗ quyết định xem danh mục máy của đợt AV đã xong
hay còn việc.

## Những gì em đã biết trước khi chạy

- 52 ô, trên mười sáu thuốc, ở các bộ gen mang ít nhất một allele ngoài `mdsA` và `mdsB` (đợt BA).
- Bốn bộ gen trong số đó sai ở cả hai nửa thuốc (đợt BC): `590.12278` Infantis, `590.12579` Anatum,
  `192955.369` Kentucky, `58712.82` Anatum.
- Danh sách 21 bộ gen đáng ngờ ở `hoi_lab_ngoai_cohort.csv` (9 bộ bỏ sót nhiều, 12 bộ báo nhầm nhiều).
- Em **chưa** phân loại một ô nào trong 52 ô ấy.

## Định nghĩa, chốt trước khi chạy

Với mỗi ô bỏ sót (bộ gen `g`, thuốc `d`) ở bộ gen mang allele, xếp vào **đúng một** nhóm, xét theo thứ
tự này:

1. **Lỗ danh mục.** `g` mang một allele mà cột `Class` của NCBI trùng nhóm thuốc của `d` (BETA-LACTAM
   cho AMP, AUG, AXO, FOX, ceftiofur, cefotaxime; AMINOGLYCOSIDE cho GEN, kanamycin, streptomycin;
   QUINOLONE cho NAL; PHENICOL cho CHL; SULFONAMIDE cho FIS; TRIMETHOPRIM cho hai thuốc trimethoprim;
   MACROLIDE cho azithromycin; TETRACYCLINE cho TET) nhưng luật máy **không** tính allele ấy cho `d`.
2. **Allele không gán được.** `g` mang một trong 9 allele mà đợt AV không gán được (`oqxA`, `oqxB`,
   `catB3`, `catB11`, `aac(6')-Ib-cr5`, `lnu(F)`, ba biến thể `ramR`).
3. **Không có allele liên quan.** `g` chỉ mang allele của các nhóm thuốc khác.

**Khoảng cách tới ngưỡng** cho các ô có nguồn MIC, tính theo định nghĩa của đợt BH (bậc kháng thấp
nhất của chính thuốc ấy).

## Dự đoán, viết trước khi chạy

**BI1, phép chính.** **Dưới 10** trong 52 ô thuộc nhóm 1 (lỗ danh mục). Tin chừng 55 phần trăm.

**BI2.** Nhóm 3 (không có allele liên quan) là nhóm đông nhất. Tin chừng 60 phần trăm.

**BI3.** Ít nhất 20 trong 52 ô nằm ở bậc kháng thấp nhất của thuốc ấy, hoặc không có nguồn MIC. Tin
chừng 50 phần trăm.

**BI4.** 52 ô rải trên ít nhất 5 thuốc, và không thuốc nào giữ quá 40 phần trăm. Tin chừng 55 phần
trăm.

**BI5.** Ít nhất 10 trong 52 ô nằm ở các bộ gen đã có tên trong `hoi_lab_ngoai_cohort.csv`. Tin chừng
60 phần trăm.

**BI6.** Nhóm 1, nếu có, không tập trung vào một allele duy nhất chiếm quá nửa nhóm ấy. Tin chừng 50
phần trăm.

## Luật đọc kết quả, chốt trước

- BI1 đạt: danh mục máy của đợt AV gần như đã vét hết phần làm được bằng danh mục, và việc còn lại là
  chuyện mẫu cộng chuyện phép đo. Bản bàn giao nói đúng thế.
- BI1 trượt: có một hay vài dòng danh mục còn thiếu; em liệt chúng kèm allele và số ô, và đó là việc
  cụ thể tiếp theo cho `canon.py`.

## Phải báo dù kết quả thế nào

- Bảng 52 ô: bộ gen, thuốc, nhóm, allele mang, serovar, nguồn nhãn, khoảng cách tới ngưỡng.
- Đếm theo nhóm và theo thuốc.
- Nhóm 1 liệt riêng từng allele, kèm số ô và số bộ gen.

## Không được nói

- Nhóm 1 chỉ nói rằng luật **của em** không tính allele ấy, không nói rằng allele ấy thật sự gây kháng.
- 52 ô là một mẫu nhỏ; mọi tỉ lệ trong đợt này có sai số lấy mẫu lớn.
