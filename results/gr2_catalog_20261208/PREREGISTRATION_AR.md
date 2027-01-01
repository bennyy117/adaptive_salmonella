# Chốt trước, đợt AR: kiểu hình bất thường có phải là kiểu gene của mẫu đứng cạnh không (08/12/2026, đêm thứ sáu)

## Chuyện gì đang treo

Mười sáu bộ gen nội bộ (Z16) có kiểu hình kháng mà không mang họ gene AMR nào. Các đêm trước loại
dần hai lời giải thích: chúng nằm trong dòng của chủng nhạy, không trong dòng của chủng kháng (đêm
06/12, A3 và A16), và chúng đi thành chuỗi số mẫu liền nhau, mỗi chuỗi trong một vùng gửi (đợt AO).
Còn lại ba cơ chế mà dữ liệu chưa tách được:

- **(a) Lẫn với mẫu đứng cạnh ở bước đo kháng sinh đồ** (nhiễm chéo, cấy lẫn, nhầm ống trong cùng
  một lô): kiểu hình ghi cho bộ gen g là kiểu hình của một mẫu j đứng cạnh trong lô.
- **(b) Đổi chủng ở bước hồi sinh để giải trình tự:** kiểu hình là của chính mẫu g, còn bộ gen là
  của một chủng khác.
- **(c) Mất plasmid** ở chính chủng g.

Ba đọc giả độc lập của đêm qua đều đề nghị cùng một phép thử chưa ai làm: kiểu hình bất thường của
g có trùng **kiểu gene** của một mẫu đứng cạnh hơn mức tình cờ không.

## Phép thử tách được gì, và không tách được gì (viết trước để không đọc quá tay)

- Trùng nhiều hơn tình cờ với mẫu đứng cạnh thuộc **dòng khác** g: ủng hộ (a) hoặc (b) khi các mẫu
  cùng lô có chung dịch tễ. Hai cơ chế ấy em **không** tách được bằng phép này.
- Trùng với mẫu đứng cạnh **cùng dòng, gần như cùng chủng** với g: hợp với (c) trong một ổ dịch.
- Không trùng hơn tình cờ: cơ chế (a) dạng "lẫn với mẫu kề số" không được ủng hộ ở độ phân giải này.

## Những gì em đã biết trước khi chạy

- Danh sách Z16, bốn chuỗi C1 tới C4 (2015AM-0169 tới 0171; 0361, 0362; 2016AM-1392, 1393; 2416,
  2417), kiểu hình của cả 16 bộ gen (bảng `hoi_lab_bo_gen.csv`).
- **Hai giai thoại em đã thấy:** 2016AM-2415 kháng AMP, mang `blaTEM-1B`, đứng ngay trước 2416 và
  2417 (cả hai chỉ kháng AMP). Tức là theo định nghĩa dưới, **ít nhất 2 trên 16** bộ gen Z16 đã có
  một mẫu đứng cạnh trùng kiểu gene. Và 2015AM-0168 (kiểu hình ST, mang `tet(A)` cùng hai gene `aph`)
  đứng ngay trước chuỗi C1 (kháng AMP và TET): trên bảy thuốc, kiểu gene của nó chỉ là {TET}, không
  trùng {AMP, TET}.
- 2016AM-2418 tới 2420 (vùng 4, không họ gene, không kháng) đứng ngay sau chuỗi C4.
- Đêm 06/12: chiều ngược lại (mang gene mà nhạy) **không** dồn vào lô 2015 và 2016 (1 trên 416 bộ gen
  hồi cứu so với 9 trên 751), tức hiện tượng một chiều.
- Em **chưa** nhìn kiểu gene hay MIC của bất kỳ mẫu đứng cạnh nào khác, và chưa tính phân bố rỗng.

## Định nghĩa, chốt trước khi chạy

- Cohort nội bộ 1.167 bộ gen, `C.load()` và `K.load_internal()`; danh mục sửa 08/12 (`cat_sua`).
- **Bảy thuốc** AMP, AUG, AXO, CHL, FIS, FOX, TET. **Kiểu hình** P_h = tập thuốc có `Concl == R`.
  **Kiểu gene** G_h = tập thuốc luật tra gene gọi kháng với bộ gen h.
- **Tập bất thường** của g trong Z16: U_g = P_g (vì g không mang họ nào, luật không gọi gì).
- **Mẫu đứng cạnh** của g: mọi bộ gen j khác g có cùng tiền tố (`^(\d{4}AM)-(\d+)$`) và số hiệu
  lệch không quá **2**. Nhánh phụ: lệch không quá 1 và không quá 5.
- **Trùng đúng:** có một mẫu đứng cạnh j với G_j khác rỗng và **G_j bằng U_g**. **Trùng phủ:** G_j
  chứa U_g.
- **Thống kê chính T** = số bộ gen Z16 có ít nhất một mẫu đứng cạnh trùng đúng.
- **Phân bố rỗng chính:** với mỗi bộ gen Z16, giữ nguyên U_g (và vector MIC của nó) nhưng đặt nó vào
  một vị trí rút ngẫu nhiên trong các bộ gen **không mang họ nào cùng tiền tố**, rồi tính T. 10.000
  lần, hạt 20261210, p = (số lần T rỗng từ T quan sát trở lên cộng 1) chia 10.001. **Nhánh phụ:** rút
  trong các bộ gen không mang họ nào cùng tiền tố **và cùng vùng gửi**, để trừ đi việc các mẫu cùng
  vùng có chung kiểu kháng.
- **Khác dòng:** mẫu j trùng đúng thuộc cụm K150 khác cụm của g. **Cùng chủng:** khoảng cách
  Hamming trên dải accessory (1 tới 99 phần trăm, như đêm 06/12) không quá 10 gene.
- **Vector MIC** của một bộ gen: bảy giá trị `Rslt`. **Trùng MIC đúng:** bằng nhau ở cả bảy thuốc.
- **Ô báo nhầm** của j: thuốc mà luật gọi kháng nhưng `Concl == S`.
- **Bộ thuốc mở rộng** (nhánh phụ): bảy thuốc cộng STR (chữ `S` trong kiểu hình; kiểu gene: mang
  `aadA` hoặc `aph`) và GEN (chữ `Gen`; kiểu gene theo danh mục sửa: `aac` hoặc `ant`). Chỉ dùng cho
  thống kê T mở rộng, với cùng phân bố rỗng.

## Dự đoán, viết trước khi chạy

**AR1, phép chính.** T vượt phân bố rỗng chính, p dưới 0,05. Tin chừng 45 phần trăm.

**AR2.** Trong các bộ gen Z16 có mẫu đứng cạnh trùng đúng, từ một nửa có ít nhất một mẫu trùng
**khác dòng**. Tin chừng 65 phần trăm. Chỉ chấm nếu T từ 2.

**AR3.** Có ít nhất một bộ gen Z16 mà một mẫu đứng cạnh **có mang gene** trùng MIC đúng cả bảy thuốc
với nó. Tin chừng 30 phần trăm.

**AR4.** T mở rộng (chín thuốc) vượt phân bố rỗng chính, p dưới 0,05. Tin chừng 35 phần trăm.

**AR5.** Không có dấu đảo chiều: trong các mẫu đứng cạnh có mang gene của Z16, tỉ lệ mẫu có ít nhất
một ô báo nhầm không cao hơn ở phần còn lại của 2015 và 2016 (Fisher hai phía p trên 0,05). Tin chừng
75 phần trăm. *Nếu kết quả bị dời một hàng thì mẫu cho phải nhận kiểu hình nhạy của mẫu nhận.*

**AR6.** T vẫn vượt phân bố rỗng ở nhánh phụ cùng vùng gửi, p dưới 0,05. Tin chừng 30 phần trăm.
Chỉ chấm nếu AR1 đạt.

## Luật đọc kết quả, chốt trước

- AR1 đạt, AR2 đạt, AR6 đạt: kiểu hình bất thường trùng kiểu gene của mẫu khác dòng đứng cạnh, kể cả
  khi đã trừ chung dịch tễ của vùng. Em sẽ viết rằng hiện tượng là **lẫn trong chuỗi xử lý mẫu theo
  lô** (cơ chế a hoặc b), gọi tên từng cặp (g, j) để phòng lab kiểm, và nói rõ phép này không tách được
  bước đo với bước hồi sinh.
- AR1 đạt, AR2 trượt (mẫu trùng phần lớn cùng dòng): hợp với mất nguyên tố trong một ổ dịch, cơ chế
  (c) được ủng hộ trở lại.
- AR1 đạt mà AR6 trượt: trùng nhiều hơn tình cờ nhưng không hơn mức chung của vùng; chỉ nói "cùng lô
  có chung kiểu kháng", không nói lẫn mẫu.
- AR1 trượt: không thấy dấu lẫn với mẫu kề số. Không được viết thành "không có lẫn mẫu".

## Phải báo dù kết quả thế nào

- Bảng 16 bộ gen: U_g, các mẫu đứng cạnh trong vòng 2 số với kiểu gene, kiểu hình, cụm, khoảng cách
  accessory, có trùng đúng hay trùng phủ không.
- T quan sát, trung bình và phân vị 95 của phân bố rỗng, p, cho ba cửa sổ (1, 2, 5) và hai phân bố
  rỗng, cho bảy thuốc và chín thuốc.
- Bảng vector MIC của mỗi chuỗi C1 tới C4.
- **Mô tả, không chấm:** trong năm 2016, số bộ gen Z16 ở luồng giải trình tự ngay (`WGS ID` khác số
  mẫu) và luồng hồi cứu. Em đã biết bốn bộ Z16 của năm 2016 đều ở luồng hồi cứu, nên con số này không
  được đếm như phép thử.

## Không được nói

- Không được gọi một cặp trùng là bằng chứng cho từng ca. Trùng có thể là tình cờ; phép thử nói về
  cả nhóm.
- Không được nói phép này tách được bước đo với bước hồi sinh.
- 16 bộ gen là số nhỏ; p hoán vị là của phép đặt lại vị trí, không phải của quá trình sinh dữ liệu.
