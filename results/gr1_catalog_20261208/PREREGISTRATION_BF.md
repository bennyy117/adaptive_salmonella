# Chốt trước, đợt BF: sai số còn lại của luật có nằm sát ngưỡng không (08/12/2026, đêm thứ mười)

## Chuyện gì đang treo

Dự án đã đi rất xa trong việc hỏi **ai** sai (đợt BA và BC: vài chục bộ gen) nhưng chưa bao giờ hỏi
**sai bao nhiêu**. Một ô bỏ sót mà MIC đúng bằng ngưỡng kháng, và một ô bỏ sót mà MIC cao gấp mười sáu
lần ngưỡng, là hai chuyện khác hẳn nhau: cái đầu có thể chỉ là chuyện pha loãng gấp đôi và chuyện lấy
ngưỡng ở đâu, cái sau là một cơ chế kháng mà luật không thấy.

Đợt AX đã chạm vào chuyện này ở một thuốc: đổi ngưỡng gentamicin từ 16 xuống 8 thì 34 ô đúng ở mức 8
đổi lớp. Đợt này hỏi câu ấy cho cả bảy thuốc có nhãn suy từ MIC, và hỏi cho cả hai chiều sai.

Và nó tách được hai lời giải thích đang chồng lên nhau. Nếu ô bỏ sót dồn ở sát ngưỡng thì phần lớn sai
số còn lại là **độ phân giải của phép đo**. Nếu ô bỏ sót ở các bộ gen trống allele lại nằm xa ngưỡng
thì nhóm ấy là chuyện khác hẳn, đúng như đợt BA và BC đã gợi.

## Những gì em đã biết trước khi chạy

- Bảy thuốc có nhãn nguồn MIC ở cohort ngoài, với số ô: AMP 1.449, AXO 1.449, CHL 1.430, FIS 1.338,
  FOX 1.439, TET 1.441, NAL 1.450, GEN 1.420. AUG và CIP **không** có ô nguồn MIC nào.
- Ngưỡng kháng CLSI dự án đang dùng (`K.CLSI_R`): AMP 32, AXO 4, CHL 32, FIS 512, FOX 32, TET 16,
  NAL 32, GEN 16.
- Đợt AX: 34 ô gentamicin nằm đúng ở MIC 8, tức một bậc dưới ngưỡng 16. Vì thế dự đoán BF5 dưới đây
  **được thông tin sẵn một phần** cho gentamicin.
- Em **chưa** tính khoảng cách tới ngưỡng cho một ô nào, và chưa nhìn phân bố ấy ở các ô sai.

## Định nghĩa, chốt trước khi chạy

**Ô xét.** Ô (bộ gen, thuốc) của cohort ngoài có nguồn nhãn là `MIC` (theo
`external_labels_lab_plus_mic_clsi_source.csv`) và có một giá trị MIC đơn mg/L đọc được trong
`external_amr_raw.csv`. Bản ghi nhiều giá trị thì bỏ ô.

**Khoảng cách.** `d = log2(MIC) trừ log2(ngưỡng kháng)`, làm tròn tới bậc pha loãng gần nhất. Ô kháng
có `d` từ 0; ô nhạy có `d` âm. `d` bằng 0 nghĩa là MIC đúng bằng ngưỡng kháng; `d` bằng trừ 1 là một
bậc dưới. Bản ghi có dấu `>` tính là `d` của chính giá trị ấy cộng 1; dấu `<=` tính là `d` của chính
giá trị ấy.

**Luật.** Danh mục máy của đợt AV. Ô bỏ sót = nhãn kháng mà luật nói không; ô báo nhầm = nhãn nhạy mà
luật nói có.

**Trống allele.** Không mang allele nào ngoài `mdsA` và `mdsB`, như mọi đợt trước.

## Dự đoán, viết trước khi chạy

**BF1, phép chính.** Trong các ô **kháng** nguồn MIC, tỉ lệ bỏ sót ở `d` bằng 0 lớn **ít nhất gấp đôi**
tỉ lệ bỏ sót ở `d` từ 1 trở lên. Tin chừng 65 phần trăm.

**BF2.** Từ một nửa số ô bỏ sót nguồn MIC nằm ở `d` bằng 0. Tin chừng 55 phần trăm.

**BF3.** Trong các ô **nhạy** nguồn MIC, tỉ lệ báo nhầm ở `d` bằng trừ 1 lớn ít nhất gấp đôi tỉ lệ báo
nhầm ở `d` từ trừ 2 trở xuống. Tin chừng 60 phần trăm.

**BF4.** Hình ấy (tỉ lệ bỏ sót ở `d` bằng 0 cao hơn ở `d` từ 1) đúng ở ít nhất 4 trong 7 thuốc tính
riêng. Tin chừng 50 phần trăm.

**BF5 (được thông tin một phần từ đợt AX).** Gentamicin là thuốc có nhiều ô kháng ở `d` bằng 0 nhất
trong bảy thuốc. Tin chừng 55 phần trăm.

**BF6, phép tách hai lời giải thích.** Các ô bỏ sót ở bộ gen **trống allele** có `d` trung vị **lớn
hơn** các ô bỏ sót ở bộ gen mang allele. Nếu đạt thì nhóm trống allele là kháng thật ở mức cao, không
phải chuyện sát ngưỡng. Tin chừng 60 phần trăm.

## Luật đọc kết quả, chốt trước

- BF1 và BF2 đạt: một phần lớn sai số còn lại của luật là **độ phân giải của phép đo**, và bản bàn giao
  phải nói tỉ lệ bỏ sót kèm câu "trong đó bao nhiêu nằm đúng ở ngưỡng".
- BF1 trượt: sai số còn lại không phải chuyện sát ngưỡng, và mọi ô bỏ sót đều cần một lời giải thích
  bằng cơ chế hoặc bằng mẫu.
- BF6 đạt: hai nhóm của đợt BA tách ra được cả theo độ lớn, không chỉ theo cách đếm.

## Phải báo dù kết quả thế nào

- Phân bố `d` của ô kháng và ô nhạy, cho từng thuốc và gộp.
- Tỉ lệ bỏ sót theo `d`, và tỉ lệ báo nhầm theo `d`.
- Bảng riêng cho bộ gen trống allele và bộ gen mang allele.

## Không được nói

- MIC đo theo bậc pha loãng gấp đôi, nên `d` bằng 0 và `d` bằng 1 cách nhau đúng một bậc; sai số đo
  thường của kháng sinh đồ là một bậc. Không được nói ô ở `d` bằng 0 là "đo sai", chỉ được nói nó nằm
  trong khoảng sai số thường.
- AUG và CIP không có ô nguồn MIC nào, nên đợt này không nói gì về hai thuốc ấy.
