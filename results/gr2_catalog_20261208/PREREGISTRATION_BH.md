# Chốt trước, đợt BH: phép đo khoảng cách tới ngưỡng theo từng thuốc, thử trên dữ liệu mới (08/12/2026, đêm thứ mười một)

## Chuyện gì đang treo

Đêm qua đợt BF hỏi sai số còn lại của luật có nằm sát ngưỡng không, và em chọn sai đại lượng: em gộp
tám thuốc bằng số bậc pha loãng tới ngưỡng, trong khi dải đo của mỗi thuốc dừng ở một chỗ khác nhau so
với ngưỡng của nó. Bản sửa hậu nghiệm so, **trong từng thuốc**, bậc kháng thấp nhất mà chính thuốc ấy
quan sát được với các bậc cao hơn, và nó cho 0,0476 so với 0,0190, tức gấp 2,50 lần. Deck 69 ghi rằng
đêm sau phải chốt trước phép ấy.

Chốt lại trên chính dữ liệu đã thấy kết quả thì không phải phép thử. Nên đợt này chốt phép đo rồi chạy
trên **hai tập dữ liệu mà phép đo chưa hề chạm tới**: MIC của cohort **nội bộ** (bảy thuốc NARMS, chưa
đêm nào tính khoảng cách tới ngưỡng), và các thuốc **mới** của đợt AW có nhãn suy từ MIC.

## Những gì em đã biết trước khi chạy

- Kết quả hậu nghiệm của đợt BF trên cohort ngoài, mười thuốc cũ: 6 ô bỏ sót trên 126 ô ở bậc thấp
  nhất (0,0476) so với 27 trên 1.420 ở bậc cao hơn (0,0190); 5 trên 7 thuốc cùng hướng.
- Cohort nội bộ có 45 ô bỏ sót trên mười thuốc, trong đó 38 ở bộ gen trống allele (đợt BE). Bảng nội
  bộ có cột MIC thô (`AMP_mic` tới `TET_mic`) cho bảy thuốc.
- Đợt AW: nhánh "chỉ MIC" có ceftiofur 2 ô bỏ sót, trimethoprim với sulfamethoxazole 1, kanamycin 1,
  streptomycin 25.
- Em **chưa** tính một khoảng cách tới ngưỡng nào ở cohort nội bộ, và chưa tính cho thuốc mới nào.

## Định nghĩa, chốt trước khi chạy

**Bậc kháng thấp nhất của một thuốc** = giá trị MIC nhỏ nhất, trong các ô **kháng** của chính thuốc ấy
trong tập đang xét, mà ô ấy có nhãn kháng. Mọi ô kháng có MIC bằng giá trị ấy thuộc nhóm "bậc thấp
nhất"; các ô kháng có MIC lớn hơn thuộc nhóm "bậc cao hơn".

**Tỉ số BH** = (tỉ lệ bỏ sót ở nhóm bậc thấp nhất) chia (tỉ lệ bỏ sót ở nhóm bậc cao hơn), gộp các
thuốc có cả hai nhóm khác rỗng, cộng dồn ô chứ không lấy trung bình của tỉ lệ.

**Ba tập dữ liệu.**
- **Nội bộ**: bảy thuốc có `Concl` và `Rslt` (AMP, AUG, AXO, CHL, FIS, FOX, TET); nhãn kháng là
  `Concl` bằng R; MIC là cột `Rslt`. Ngưỡng kháng là `K.CLSI_R`.
- **Thuốc mới**: các ô của đợt AW có nguồn nhãn `MIC` (ceftiofur, trimethoprim với sulfamethoxazole,
  azithromycin, kanamycin, streptomycin), ngưỡng NARMS như đợt AW đã chốt.
- **Cohort ngoài, mười thuốc cũ**: chạy lại y nguyên, chỉ để đối chiếu; **không** tính là phép thử.

**Luật**: danh mục máy của đợt AV, không sửa gì.

**Chiều báo nhầm**: cùng cách, nhưng là **bậc nhạy cao nhất** của mỗi thuốc so với các bậc thấp hơn.

## Dự đoán, viết trước khi chạy

**BH1, phép chính.** Cohort nội bộ, bảy thuốc: tỉ số BH từ **2,0** trở lên. Tin chừng 60 phần trăm.

**BH2.** Các thuốc mới của đợt AW: tỉ số BH từ **2,0** trở lên. Tin chừng 55 phần trăm.

**BH3.** Gộp nội bộ và thuốc mới thành một tập: tỉ số BH từ **1,5** trở lên. Tin chừng 65 phần trăm.

**BH4.** Chiều báo nhầm ở cohort nội bộ: tỉ lệ báo nhầm ở bậc nhạy cao nhất từ 2 lần tỉ lệ ở các bậc
thấp hơn. Tin chừng 55 phần trăm.

**BH5.** Ở cohort nội bộ, ít nhất 4 trong 7 thuốc tính riêng có tỉ lệ bỏ sót ở bậc thấp nhất cao hơn ở
bậc cao hơn. Tin chừng 50 phần trăm.

**BH6.** Ở cohort nội bộ, **dưới một nửa** số ô bỏ sót nằm ở bậc kháng thấp nhất (vì 84 phần trăm ô bỏ
sót nội bộ ở bộ gen trống allele, và nhóm ấy rải khắp dải). Tin chừng 60 phần trăm.

## Luật đọc kết quả, chốt trước

- BH1 và BH2 đạt: "một phần sai số còn lại của luật là độ phân giải của phép đo" là câu đã qua phép thử
  chốt trước trên dữ liệu mới, và nó vào bản bàn giao kèm con số.
- BH1 và BH2 cùng trượt: phát hiện hậu nghiệm của đợt BF chỉ đứng ở cohort ngoài với mười thuốc cũ, và
  phải viết đúng như vậy.

## Phải báo dù kết quả thế nào

- Bảng mỗi thuốc, mỗi tập: bậc thấp nhất là bao nhiêu mg/L, số ô và số bỏ sót ở hai nhóm.
- Tỉ số BH cho từng tập và gộp, kèm khoảng tin cậy Wilson của hai tỉ lệ.
- Chiều báo nhầm cho cả ba tập.

## Không được nói

- MIC đo theo bậc pha loãng gấp đôi và sai số thường của kháng sinh đồ là một bậc; "ở bậc thấp nhất"
  không có nghĩa là "đo sai".
- Dải đo của NARMS và của BV-BRC không giống nhau, nên không so trực tiếp con số giữa hai cohort.
