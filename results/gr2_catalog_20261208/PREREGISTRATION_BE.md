# Chốt trước, đợt BE: lặp lại đợt BC ở cohort nội bộ (08/12/2026, đêm thứ mười)

## Chuyện gì đang treo

Đêm qua đợt BC cho kết quả sạch nhất của cả tuần: ở cohort ngoài, một bộ gen **mang allele** mà luật đã
bỏ sót ở chín thuốc cũ thì bỏ sót ở bảy thuốc mới với tỉ số chênh 33. Nhưng đêm qua cũng dạy em một
chuyện: đợt BD thử lặp lại phát hiện mạnh nhất của đêm thứ sáu ở cohort thứ hai và **trượt**. Nên luật
của chính dự án là: một phát hiện chỉ đáng tin khi nó đứng ở cohort thứ hai. Đợt này thử BC ở cohort
nội bộ.

Cohort nội bộ khác cohort ngoài ở ba chỗ, và cả ba đều làm phép thử **khó hơn**: chỉ một serovar
(Typhimurium, nên không có biến thiên giữa các dòng để nhầm lẫn), 915 trên 1.167 bộ gen trống allele
(so với 984 trên 2.518), và hai nửa thuốc của phép chính đến từ **cùng một nguồn nhãn**, chứ không phải
hai nguồn như ở cohort ngoài.

## Những gì em đã biết trước khi chạy

- Cohort nội bộ: 1.167 bộ gen, **915 trống allele**. Số ô có nhãn và số ô kháng theo thuốc: AMP 1.167
  và 199, AUG 1.099 và 71, AXO 1.167 và 71, CHL 1.156 và 115, FIS 1.167 và 207, FOX 1.159 và 63, TET
  1.163 và 195, CIP 1.167 và 6, NAL 1.167 và 28, GEN 1.167 và 13.
- Kết quả đợt BC ở cohort ngoài: tỉ số chênh 33 cho bỏ sót (p 0,00006) và 15,4 cho báo nhầm.
- Em **chưa** lập một bảng chéo nào ở cohort nội bộ.

## Định nghĩa, chốt trước khi chạy

**Chia chính.** Nửa A = AMP, AUG, AXO, CHL (chữ cái đầu bảng). Nửa B = FIS, FOX, TET. Cả hai lấy nhãn
từ cột `Concl` của NARMS, bỏ trung gian. Chia theo thứ tự chữ cái để khỏi có chỗ cho em chọn.

**Chia phụ.** Nửa A = bảy thuốc có `Concl`; nửa B = CIP, NAL, GEN, lấy từ chữ trong kiểu hình. Hai
nguồn nhãn khác nhau, giống thiết kế của đợt BC, nhưng rất ít ô kháng.

**Luật.** Danh mục máy của đợt AV, mức allele, không sửa gì.

**Tập xét và phép thử.** Y hệt đợt BC: chỉ bộ gen **mang ít nhất một allele** ngoài `mdsA` và `mdsB`,
có ít nhất một ô kháng ở cả hai nửa. Bảng 2 nhân 2, Fisher hai phía, tỉ số chênh. Cùng phép ấy cho ô
báo nhầm (tập xét là bộ gen có ít nhất một ô nhạy ở cả hai nửa). Nhóm trống allele chấm riêng. Chiều
ngược cũng chạy.

**Chỉnh theo cơ hội.** Hồi quy logistic: có bỏ sót ở nửa B, giải thích bởi (có bỏ sót ở nửa A) cộng log
số ô kháng ở nửa B cộng log số allele mang; báo hệ số và p bằng kiểm định tỉ số hợp lý.

## Dự đoán, viết trước khi chạy

**BE1, phép chính.** Ở cohort nội bộ, bộ gen mang allele có bỏ sót ở nửa A thì tỉ lệ bỏ sót ở nửa B cao
hơn, p Fisher dưới 0,05. Tin chừng 60 phần trăm.

**BE2.** Tỉ số chênh từ 3 trở lên. Tin chừng 45 phần trăm.

**BE3.** Điều tương tự đúng cho ô báo nhầm, p dưới 0,05. Tin chừng 55 phần trăm.

**BE4.** Trong hồi quy có chỉnh, hệ số của "có bỏ sót ở nửa A" vẫn dương với p dưới 0,05. Tin chừng 50
phần trăm.

**BE5.** Tỉ số chênh ở cohort nội bộ **nhỏ hơn** 33 của cohort ngoài. Tin chừng 65 phần trăm.

**BE6.** Chia phụ (bảy thuốc MIC đoán ba thuốc chữ) **không** đạt p dưới 0,05, vì quá ít ô kháng (6, 28
và 13). Tin chừng 60 phần trăm.

**BE7 (được thông tin một phần từ đợt AM).** Từ 40 phần trăm ô bỏ sót của cohort nội bộ nằm ở bộ gen
trống allele. Tin chừng 65 phần trăm.

## Luật đọc kết quả, chốt trước

- BE1 đạt: câu "sai số còn lại của luật là một tính chất của mẫu, và đoán trước được" đứng ở **hai**
  cohort, và nó vào bản bàn giao như một khuyến nghị sàng lọc.
- BE1 trượt: câu ấy chỉ đứng ở cohort ngoài, và phải viết đúng như thế, giống hệt cách em đã phải viết
  lại cho đợt BD đêm qua.

## Phải báo dù kết quả thế nào

- Bảng 2 nhân 2 đầy đủ cho cả hai chiều, cả hai loại sai, cả hai cách chia.
- Danh sách bộ gen nội bộ mang allele sai ở cả hai nửa, kèm thuốc và allele.
- Số ô bỏ sót và báo nhầm theo thuốc, để so với cohort ngoài.

## Không được nói

- Một serovar duy nhất, nên "bộ gen đáng ngờ" ở đây không thể là chuyện nhầm giữa hai serovar.
- Hai nửa của phép chính cùng một nguồn nhãn, nên một liên hệ dương cũng có thể là dấu của một lần đo
  hỏng chung cho cả bảng kháng sinh đồ của mẫu ấy, chứ không phải của chính chủng.
