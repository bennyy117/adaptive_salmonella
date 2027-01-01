# Chốt trước, đợt AT: hai chỗ hở nhỏ của danh mục (08/12/2026, đêm thứ sáu)

## Chuyện gì đang treo

1. **Dòng `ant` vào GEN** chỉ được đề nghị khi có Saintpaul. Một đọc giả đêm qua chỉ ra rằng phép dò
   của đợt J chạy **một lượt**: lúc tạo tập đơn cho `ant`, họ `aph` vẫn còn được liệt cho GEN, nên mọi
   bộ gen mang cả `ant` lẫn `aph` bị loại khỏi tập đơn của `ant`. Nếu dò **hai lượt** (lượt hai tạo tập
   đơn từ danh mục đã bỏ `aph`) thì bằng chứng cho `ant` có thể đến từ nhiều serovar hơn, và dòng ấy có
   thể sống qua phép bỏ Saintpaul.
2. **`blaFOX` không có trong cột AMP và AUG** của `canon.FAM_DRUG`, dù nó là một AmpC đã được liệt cho
   AXO và FOX. Đây là chỗ thiếu nhất quán về cơ chế.

## Những gì em đã biết trước khi chạy

- Phép dò một lượt (đợt J): `ant` cho GEN có tập đơn 24 bộ gen, 21 kháng; khi bỏ Saintpaul còn 5 bộ
  (Heidelberg, 4 kháng), dưới ngưỡng 10. Kiểm toán: Heidelberg là 3 chủng sau khi gộp bản trùng; nội
  bộ 0 trên 3 bộ gen mang `ant(2'')-Ia` kháng.
- Kiểm toán cũng ghi: bắt đầu dò lại từ danh mục sửa thì không cặp nào bị gắn cờ thêm (danh mục là
  điểm bất động trên toàn bộ dữ liệu), và 15 trong 16 bộ gen kháng của tập đơn `aph` cũng mang `ant`.
- Một trong bốn ô AUG còn bỏ sót ở nội bộ (2017AM-2318) mang `blaFOX`. Em chưa đếm bộ gen nào khác
  mang `blaFOX`, ở cả hai cohort.

## Định nghĩa, chốt trước khi chạy

- **Dò hai lượt** trên một tập bộ gen: lượt một `K.revise(K.audit(X, Y, FAM_DRUG), FAM_DRUG)`; lượt
  hai `K.revise(K.audit(X, Y, cat1), cat1)` với `cat1` là kết quả lượt một. Ngưỡng giữ nguyên.
- **Bỏ từng serovar:** như đợt AL, dò trên bảy serovar, chấm trên serovar bị bỏ, gộp tám lần; chạy
  cho cả dò một lượt và dò hai lượt.
- **Thêm `blaFOX`:** danh mục sửa 08/12 cộng `blaFOX` vào cột AMP và AUG. Chấm trên cohort ngoài (mọi
  nhãn lab, kể cả AUG) và cohort nội bộ (`Concl`, bỏ I).

## Dự đoán, viết trước khi chạy

**AT1.** Ở lần bỏ Saintpaul, dò hai lượt đề nghị thêm `ant` vào GEN. Tin chừng 45 phần trăm.

**AT2.** Trên toàn bộ cohort ngoài, sau lượt một, tập đơn của `ant` cho GEN có từ 40 bộ gen. Tin chừng
55 phần trăm.

**AT3.** Dò hai lượt không đề nghị dòng nào ngoài năm dòng đã biết (bốn dòng của đợt J, và nếu có thì
`ant`), ở cả tám lần bỏ serovar. Tin chừng 75 phần trăm.

**AT4.** Thêm `blaFOX` vào AMP và AUG làm số ô bỏ sót giảm ít nhất 1 và số ô báo nhầm tăng không quá
1, gộp hai cohort. Tin chừng 70 phần trăm.

## Phải báo dù kết quả thế nào

- Bảng tập đơn của `ant` cho GEN sau lượt một: theo serovar, số kháng; và trên nhãn suy từ MIC.
- Bảng bỏ từng serovar của dò hai lượt: số ô sai gộp, so với dò một lượt (184).
- Mọi bộ gen mang `blaFOX` ở hai cohort: nhãn AMP, AUG, AXO, FOX và các họ khác.

## Không được nói

- `ant` ở đây gần như chỉ là `ant(2'')-Ia`; không suy sang allele khác.
- Ít bộ gen mang `blaFOX`; không suy ra tác dụng định lượng của nó.
