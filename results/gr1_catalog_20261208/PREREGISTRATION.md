# Chốt trước đợt J tới N, đêm 07 sang 08/12/2026

Viết trước khi chạy bất kỳ phép đo nào dưới đây. Mã sẽ ở `code/gr1_catalog/`.
Tiếp nối `results/gr1_transfer_20261207/`, nơi tìm ra `blaHERA` bị liệt sai vào AXO.

## Vì sao có đợt này

Đêm 07/12 cho một kết quả hẹp nhưng khó chịu: chỗ **duy nhất** mô hình học hơn luật tra gene về xếp
hạng (AXO, +0,0996 AP) biến mất khi bỏ một họ gene bị liệt sai khỏi `canon.FAM_DRUG`. Tức phần "mô
hình học mua thêm được" trên dữ liệu này là các lỗi của danh mục, không phải sinh học mà luật không
biết. Nếu vậy thì câu hỏi đúng không phải "mô hình nào tốt hơn" mà **"danh mục sai ở đâu nữa"**, và
đó là câu hỏi chưa ai trong dự án đặt một cách hệ thống.

## Đã biết trước khi viết (không tính là dự đoán)

1. `canon.FAM_DRUG` gồm 10 thuốc, 51 cặp (họ, thuốc). Ma trận họ thống nhất có 30 họ, 2.518 bộ gen
   ngoài và 1.167 bộ gen nội bộ.
2. Bảng nhãn đo mở rộng CLSI của 06/12 có đủ 10 thuốc: AMP 2.275 nhãn (627 kháng), AUG 430 (53),
   AXO 1.954 (202), CHL 2.253 (126), FIS 1.761 (269), FOX 1.933 (169), TET 2.264 (965), CIP 798 (87),
   NAL 1.992 (156), GEN 2.202 (316). Các đợt trước chỉ dùng 7 thuốc chính.
3. Tần suất họ ở cohort ngoài (đã xem trước khi viết tệp này, để biết họ nào đủ số mà xét):
   tet 38,8%, fosA 20,5%, aph 19,5%, sul 17,6%, aadA 17,4%, blaTEM 13,6%, aac 11,9%, blaCMY 6,8%,
   floR 6,6%, gyrA 6,2%, dfrA 5,2%, rồi dưới 3%. Nội bộ: sul 17,6%, tet 16,3%, floR 9,2%, aph 8,7%,
   aadA 8,1%, blaCARB 6,3%, blaCMY 5,7%, blaTEM 4,1%.
4. `canon.canon` gộp theo tiền tố, nên `aph(3'')-Ib` và `aph(6)-Id` (tức strA và strB, gây kháng
   streptomycin) rơi vào cùng họ `aph` với `aph(3')-Ia`; và `aac(6')-II` rơi vào cùng họ `aac` với
   `aac(3)-IV`. Danh mục liệt cả `aac` và `aph` cho gentamicin.
5. 17 bộ gen chỉ mang `blaHERA` trong các bla thì kháng AMP 17 trên 17 và kháng AXO 0 trên 17.
6. CHƯA xem: bất kỳ tỉ lệ kháng theo họ nào, bất kỳ kết quả nào của J tới N.

## Định nghĩa dùng chung

Với thuốc `d` và họ `f`, **tập đơn** của (f, d) là các bộ gen có nhãn đo cho `d`, mang `f`, và không
mang họ nào khác đang được liệt cho `d`. Tỉ lệ kháng trên tập đơn là `p_đơn(f, d)`. **Nền** của `d`
là các bộ gen có nhãn `d` và không mang họ nào được liệt cho `d`; tỉ lệ kháng của nền là `p_nền(d)`.

- (f, d) là **liệt sai** nếu `f` đang ở trong `FAM_DRUG[d]`, tập đơn từ 10 bộ gen, và
  `p_đơn(f, d)` không quá 0,25.
- (f, d) là **thiếu** nếu `f` không ở trong `FAM_DRUG[d]`, tập đơn từ 10 bộ gen,
  `p_đơn(f, d)` từ 0,75, và `p_nền(d)` dưới 0,25.

Ngưỡng 0,25 và 0,75 chọn trước, không đổi về sau. Mọi khoảng tin cậy là Wilson 95%.

## Đợt J: soát toàn bộ danh mục trên nhãn đo của cohort ngoài

Quét mọi cặp (30 họ × 10 thuốc), báo `n_đơn`, `p_đơn` kèm khoảng Wilson, và `p_nền` của từng thuốc.

- **J1.** Số cặp liệt sai tìm được, ngoài (blaHERA, AXO) đã biết, **từ 2 trở lên**. Tin vừa.
- **J2.** Số cặp thiếu tìm được **từ 1 trở lên**. Tin vừa.
- **J3.** Gentamicin là thuốc có tỉ lệ báo nhầm cao nhất trong 10 thuốc dưới danh mục gốc.
  Dự đoán: đúng. (Vì mục 4 ở trên; ghi để khỏi tự khen sau.)
- **J4.** Không có cặp nào trong 7 thuốc chính bị liệt sai với tập đơn từ 100 bộ gen.
  Tức các lỗi là ở họ hiếm hoặc ở 3 thuốc mới. Dự đoán: đúng.

## Đợt K: danh mục sửa phải được kiểm ngoài mẫu, không được kiểm trên chính chỗ tìm ra nó

Vì luật sửa suy từ dữ liệu, so nó với luật gốc trên cùng dữ liệu là gian lận. Nên làm
**giữ lại một serovar để suy danh mục**: với mỗi serovar giữ lại, chạy lại toàn bộ phép soát J chỉ
trên bảy serovar kia, ra một danh mục sửa, rồi đo danh mục đó trên serovar giữ lại. Gộp 8 serovar.

- **K1.** Danh mục sửa ngoài mẫu hạ tỉ lệ báo nhầm gộp **ít nhất 0,02** so với danh mục gốc, và làm
  tỉ lệ bỏ sót gộp tăng **dưới 0,02**. Dự đoán: đạt.
- **K2.** Ổn định: mỗi cặp bị gắn cờ trên toàn bộ dữ liệu cũng bị gắn cờ ở **ít nhất 6 trên 8** lần
  giữ lại. Dự đoán: từ 80% số cặp đạt.
- **K3.** Thay luật gốc bằng luật sửa trong phép so của đợt E rồi chạy lại: AP của hồi quy logistic
  trừ AP của luật sửa (có phá hoà ngẫu nhiên), khoảng bootstrap **chứa 0 hoặc nghiêng về luật**.
  Dự đoán: đạt. Nếu mô hình học vẫn hơn sau khi sửa thì kết luận đêm 07/12 phải rút lại.

## Đợt L: chuyển danh mục sửa sang cohort nội bộ, nơi nó không hề được suy ra

Cohort nội bộ là Typhimurium, không có trong 8 serovar ngoài, và danh mục sửa không dùng một dòng
dữ liệu nội bộ nào. Đây là phép kiểm ngoài mẫu mạnh nhất có được.

- **L1.** Trên 1.167 bộ gen nội bộ, danh mục sửa hạ số ô báo nhầm **ít nhất 20%** so với danh mục
  gốc, và làm số ô bỏ sót tăng **không quá 5 ô**. Dự đoán: đạt.
- **L2.** 20 bộ gen "kháng mà trống gene" của 06/12: danh mục sửa cứu được **0** bộ gen trong số đó.
  Dự đoán: 0. (Luật sửa chủ yếu bỏ họ; thêm họ chỉ cứu được bộ gen có mang họ đó.)

## Đợt M: các cặp liệt sai có thật sự vô can, hay có đẩy MIC mà chưa vượt ngưỡng

Với mỗi cặp bị gắn liệt sai và thuốc có MIC đo (dùng `external_amr_raw.csv` như 06/12): so phân phối
MIC của tập đơn với nền của cùng thuốc, Mann Whitney hai phía, hiệu chỉnh Holm trên số cặp xét.

- **M1.** Ít nhất một cặp liệt sai vẫn đẩy MIC lên có ý nghĩa (p sau Holm dưới 0,05), tức họ đó có
  tác dụng dưới ngưỡng. Dự đoán: có, và (blaHERA, AXO) là một trong số đó.
- **M2.** Không cặp nào bị gắn liệt sai mà lại có trung vị MIC của tập đơn **từ** ngưỡng R của CLSI.
  Dự đoán: đúng (nếu sai thì ngưỡng 0,25 của em chọn quá lỏng).

## Đợt N: còn gì sót lại cho mô hình học, sau khi danh mục đã sửa

Với mỗi thuốc, sau khi áp danh mục sửa, thêm **đúng một** họ còn lại vào luật (quét cả 30 họ) và đo
trên serovar giữ lại. Đây là chặn trên cho phần "mô hình học có thể thêm" dưới dạng người đọc được.

- **N1.** Có **nhiều nhất 1 trong 10 thuốc** mà một họ đơn lẻ thêm được từ 0,02 F1 ngoài mẫu.
  Dự đoán: đạt.

## Không được nói

- Danh mục sửa suy từ **kiểu hình đo của 8 serovar ngoài**. Nó không phải tri thức sinh học mới, và
  không được trình bày như khuyến nghị lâm sàng. Mọi phát biểu phải kèm cỡ tập đơn.
- Cặp bị gắn "liệt sai" chỉ có nghĩa: trong cohort này, mang họ đó một mình thì phần lớn **không**
  vượt ngưỡng kháng. Không được đọc thành "gene này không có chức năng".
- Không được dùng K1 hay L1 làm bằng chứng rằng luật tra gene thay thế được phòng thí nghiệm.
- Tập đơn nhỏ thì khoảng Wilson rất rộng; cặp có `n_đơn` dưới 20 phải ghi rõ là tín hiệu yếu.
