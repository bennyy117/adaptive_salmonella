# Chốt trước, đợt AS: ciprofloxacin ba lớp, và đưa 157 bộ gen bị rơi trở lại (08/12/2026, đêm thứ sáu)

## Chuyện gì đang treo

Kiểm toán đêm thứ năm cho thấy CIP chưa đánh giá được ở cả hai cohort: nhãn gộp trung gian vào nhạy,
và cohort ngoài mất 86 trên 87 bộ gen kháng CIP khi nối nhãn vào ma trận họ gene. Em đã rút dòng "bỏ
`qnr` khỏi CIP" và đặt điều kiện cho dòng "bỏ `gyrA` khỏi CIP". Điều treo số 4 của bản bàn giao:
dựng nhãn CIP ba lớp từ MIC và đưa các bộ gen bị rơi trở lại.

Sách nói (em sẽ kiểm chứng ở phần y văn, không dùng để chấm): ngưỡng CLSI cho *Salmonella* từ 2012
là nhạy đến 0,06, trung gian 0,12 tới 0,5, kháng từ 1 mg/L; một đột biến QRDR đơn lẻ hoặc một gene
`qnr` đơn lẻ thường cho mức trung gian, hai đột biến trở lên hoặc đột biến cộng `qnr` thường cho
kháng.

## Những gì em đã biết trước khi chạy

- Đêm thứ năm (`xac_minh_dem5.py`), trên 2.518 bộ gen của cohort, theo **họ gene của ma trận thống
  nhất**: mang riêng `gyrA` thì MIC CIP 1 S, 15 I, 1 R; mang riêng `qnr` thì 0 S, 7 I, 1 R; không mang
  họ nào được liệt thì 1.650 S, 2 I, 0 R. Phần "họ khác hoặc tổ hợp" em chưa xem.
- 157 bộ gen bị rơi: Kentucky 100, Infantis 19, Saintpaul 12, các serovar khác 26. Bảng nhãn có 87
  bộ gen kháng CIP, 86 trong số bị rơi (Kentucky 78, Infantis 8). Kentucky ST198 là dòng kháng
  ciprofloxacin được biết rộng rãi.
- Độ phủ (vừa đếm, chưa ghép với nhãn): MIC CIP broth dilution có ở 1.717 bộ gen (1.677 trong cohort,
  40 trong số bị rơi); bảng gốc QRDR phủ 2.441 bộ gen (141 bộ bị rơi); bảng gene cũ
  `external_determ.csv` phủ cả 2.675 nhưng chỉ có cột `gyrA`, `parC`, `qnrS` cho nhóm quinolone.
- Bản tóm tắt cũ (Direction AD) báo liên hệ QRDR với kháng CIP trên một bảng nhãn cũ có lẫn nhãn
  máy; em không dùng con số ấy.

## Định nghĩa, chốt trước khi chạy

- **Tập bộ gen:** cả 2.675 bộ gen của bảng nhãn ngoài (cohort 2.518 cộng 157 bộ bị rơi). Khóa đọc
  dạng chuỗi.
- **Lớp CIP từ MIC:** bản ghi `Laboratory Method`, kháng sinh `ciprofloxacin`, đơn vị mg/L, có giá
  trị. Mỗi bản ghi xếp lớp CLSI: dấu `<=` hoặc `<` với giá trị đến 0,06 là S; dấu `>` với giá trị từ
  0,5 trở lên là R; không dấu hoặc dấu bằng thì S nếu đến 0,06, I nếu 0,12 tới 0,5, R nếu từ 1; mọi
  trường hợp khác là không xếp được. Bộ gen có hai bản ghi xếp khác lớp thì bỏ.
- **Số đột biến QRDR** `n_dot` = số vị trí trong `gyrA` 83 (S), `gyrA` 87 (D), `parC` 80 (S), `parC`
  84 (E) có residue khác kiểu dại, theo `external_qrdr_residues.csv`. Bộ gen thiếu bảng này thì không
  chấm luật có đột biến.
- **Gene trên plasmid (PMQR):** với bộ gen trong cohort, cột `qnr`, `aac6Ib-cr`, `oqx` của ma trận
  thống nhất; với bộ gen bị rơi, cột `qnrS` của `external_determ.csv` (bảng ấy không có `aac6Ib-cr`
  hay `oqx`). `n_pmqr` = số gene trong ba họ ấy.
- `n_qd = n_dot + n_pmqr`.
- **Luật ba lớp:** `n_qd` bằng 0 là S; bằng 1 là I; từ 2 là R.
- **Hai mục tiêu nhị phân:** không nhạy (I hoặc R) so với S; kháng (R) so với S hoặc I.
- **Tập chấm chính:** bộ gen có lớp CIP từ MIC và có bảng QRDR.

## Dự đoán, viết trước khi chạy

**AS1.** Luật ba lớp trùng lớp MIC ở từ 97 phần trăm bộ gen của tập chấm chính. Tin chừng 85 phần
trăm. *Gần như chắc vì nhóm nhạy áp đảo; em ghi để có mốc.*

**AS2.** Với mục tiêu không nhạy, luật "`n_qd` từ 1" có độ nhạy từ 0,90 và độ đặc hiệu từ 0,99. Tin
chừng 75 phần trăm.

**AS3, phép chính.** Trong các bộ gen kháng (MIC từ 1) của tập chấm chính, từ 80 phần trăm có `n_qd`
từ 2. Tin chừng 60 phần trăm.

**AS4.** Trong các bộ gen có đúng một yếu tố (`n_qd` bằng 1), không quá 10 phần trăm là kháng. Tin
chừng 70 phần trăm.

**AS5.** Trong các bộ gen có `n_dot` bằng 1 và `n_pmqr` bằng 0, từ 85 phần trăm là không nhạy. Tin
chừng 75 phần trăm. *Phần lớn đã biết ở mức họ gene (16 trên 17); ở đây đếm bằng residue QRDR, nên
có thể khác.*

**AS6, nalidixic acid.** Với NAL (kháng từ 32 mg/L theo MIC, xếp lớp cùng cách), trong các bộ gen có
`n_dot` bằng 1 và `n_pmqr` bằng 0, từ 90 phần trăm kháng NAL; trong các bộ gen chỉ mang PMQR (`n_dot`
bằng 0, `n_pmqr` từ 1), không quá một nửa kháng NAL. Tin chừng 60 phần trăm cho cả hai vế.

## Luật đọc kết quả, chốt trước

- AS2 và AS3 đạt: với nhãn ba lớp và luật đếm yếu tố, CIP **đánh giá được** và luật tra gene theo
  kiểu đếm chạy được; khuyến nghị số 4 của bản bàn giao đổi từ "chưa đánh giá được" thành "dùng luật
  đếm, không dùng danh mục nhị phân".
- AS2 đạt, AS3 trượt: luật tách được nhạy với không nhạy nhưng không tách được trung gian với kháng.
  Khi đó em chỉ khuyến nghị mục tiêu "không nhạy".
- AS2 trượt: có cơ chế CIP mà bảng QRDR và ba họ PMQR không thấy; em liệt từng bộ gen.

## Phải báo dù kết quả thế nào

- Bảng chéo `n_qd` (0, 1, 2, từ 3) với lớp MIC (S, I, R), tách cohort và bộ gen bị rơi.
- Bảng chéo theo tổ hợp: chỉ đột biến, chỉ PMQR, cả hai.
- Cùng các bảng ấy trên **nhãn chữ** (kiểu hình lab ghi S, I, R) cho bộ gen không có MIC, báo riêng.
- Serovar và ST của các bộ gen kháng.
- Lại bảng của đêm thứ năm theo họ gene, để so với cách đếm bằng residue.

## Không được nói

- Nhãn chữ có thể theo ngưỡng cũ (trước 2012 nhạy đến 1 mg/L). Không được trộn nhãn chữ với lớp MIC.
- Bảng QRDR chỉ có bốn vị trí; đột biến ngoài QRDR, bơm đẩy, `gyrB`, `parE` không được tính.
- Không có MIC CIP nội bộ; đợt này không nói gì về cohort nội bộ.
