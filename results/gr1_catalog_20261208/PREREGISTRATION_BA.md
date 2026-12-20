# Chốt trước, đợt BA: các ô bỏ sót có dồn vào một số bộ gen không, đo trên mười sáu thuốc (08/12/2026, đêm thứ tám)

## Chuyện gì đang treo

Đợt AM đã thấy 47,2 phần trăm ô bỏ sót của luật nằm ở các bộ gen trống họ gene, trên mười thuốc. Đợt
AW vừa thêm bảy thuốc nữa, và trong hai ô bỏ sót ceftiofur có một bộ gen **không mang allele kháng
thuốc nào**, đúng hình của nhóm bất thường đợt AM và AR. Nếu các ô bỏ sót dồn vào một ít bộ gen chứ
không rải đều, thì vấn đề là **ở mẫu** (nhầm mẫu, mất plasmid, nhãn sai), không phải ở luật thiếu
một dòng. Mười sáu thuốc cho độ phân giải gấp rưỡi so với đợt AM, và đây là lần đầu hai nhóm thuốc
được đặt chung một bảng.

## Những gì em đã biết trước khi chạy

- Đợt AM: 47,2 phần trăm ô bỏ sót nằm ở bộ gen trống họ gene (mười thuốc, gộp hai nửa nhãn). Vì thế
  dự đoán BA2 dưới đây **được thông tin sẵn một phần**, em ghi rõ ở đây.
- Đợt AV và AW cho tổng số ô bỏ sót theo thuốc, nhưng em **chưa** đếm một lần nào theo bộ gen, và
  chưa chạy một phép hoán vị nào cho câu hỏi này.

## Định nghĩa, chốt trước khi chạy

**Thuốc.** Mười sáu thuốc: chín thuốc của đợt AV (AMP, AUG, AXO, CHL, FIS, FOX, TET, NAL, GEN) cộng
bảy thuốc của đợt AW có luật (ceftiofur, cefotaxime, trimethoprim với sulfamethoxazole, trimethoprim,
azithromycin, kanamycin, streptomycin). **Bỏ** ciprofloxacin (nhãn gộp trung gian vào nhạy, đợt AS),
spectinomycin (không có luật nào) và meropenem (không ô kháng nào).

**Luật.** Danh mục máy của đợt AV, mức allele, không sửa gì.

**Đếm.** Với mỗi bộ gen cohort ngoài: `n_nhan` số thuốc có nhãn, `n_sot` số thuốc nhãn kháng mà luật
nói không, `n_nham` số thuốc nhãn nhạy mà luật nói có.

**Phép hoán vị.** Giữ nguyên số ô bỏ sót của **từng thuốc**, rồi rải lại chúng ngẫu nhiên trong các
bộ gen có nhãn kháng ở thuốc ấy, độc lập giữa các thuốc. 10.000 lượt, hạt 20261209. Thống kê chính:
số bộ gen có `n_sot` từ 3. Thống kê phụ: tổng `n_sot` nhân (`n_sot` trừ 1), tức số cặp ô bỏ sót cùng
bộ gen.

**Trống allele.** Bộ gen không mang allele nào ngoài `mdsA` và `mdsB` (hai bơm đẩy nhiễm sắc thể của
mọi Salmonella).

## Dự đoán, viết trước khi chạy

**BA1, phép chính.** Số bộ gen có từ 3 ô bỏ sót vượt phân vị 97,5 của phân bố rỗng. Tin chừng 70
phần trăm.

**BA2 (được thông tin một phần từ đợt AM).** Từ 40 phần trăm ô bỏ sót nằm ở bộ gen trống allele. Tin
chừng 60 phần trăm.

**BA3.** Phép thử tương tự cho ô **báo nhầm** **không** có ý nghĩa (số bộ gen có từ 3 ô báo nhầm nằm
trong khoảng 2,5 tới 97,5 phần trăm của phân bố rỗng). Nếu đạt thì báo nhầm là chuyện của luật và của
từng thuốc, còn bỏ sót là chuyện của từng mẫu. Tin chừng 55 phần trăm.

**BA4.** Có ít nhất 5 bộ gen với từ 5 ô bỏ sót. Tin chừng 50 phần trăm.

**BA5.** Trong các bộ gen có từ 3 ô bỏ sót, từ một nửa là bộ gen trống allele. Tin chừng 55 phần trăm.

**BA6.** Các bộ gen nhiều ô bỏ sót **không** tập trung vào một serovar (serovar đông nhất chiếm dưới
60 phần trăm trong số đó). Tin chừng 55 phần trăm.

## Luật đọc kết quả, chốt trước

- BA1 đạt và BA3 đạt: câu được phép nói là "phần lớn ô bỏ sót còn lại của luật là chuyện cấp mẫu,
  không phải chuyện danh mục thiếu dòng", và danh sách bộ gen ấy đi kèm bản bàn giao như một câu hỏi
  cho phòng thí nghiệm.
- BA1 trượt: ô bỏ sót rải đều, nên mỗi ô phải được giải thích bằng cơ chế của chính thuốc ấy, và câu
  chuyện bộ gen bất thường chỉ giới hạn ở nhóm đã biết.

## Phải báo dù kết quả thế nào

- Phân bố `n_sot` thật so với phân bố rỗng.
- Danh sách bộ gen có từ 3 ô bỏ sót: serovar, các thuốc, allele mang, nguồn nhãn, có nằm trong cặp
  BioSample trùng của đợt AZ không.
- Cùng bảng cho ô báo nhầm.

## Không được nói

- Nhãn của các thuốc khác nhau đến từ các lần thử khác nhau; một bộ gen nhiều ô bỏ sót có thể chỉ là
  một bảng kết quả bị nhập nhầm, và đợt này không phân biệt được chuyện ấy với nhầm mẫu.
- Đây là cohort ngoài; nhóm mười sáu bộ gen bất thường của đợt AR là cohort nội bộ, hai chuyện khác nhau.
