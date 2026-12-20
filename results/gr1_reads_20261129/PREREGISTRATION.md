# Chốt trước: gene kháng có nằm trong read thô của các bộ gen "kháng mà trống determinant" không

Viết ngày 29/11/2026, trước khi tải read nào.

## Câu hỏi
Cohort nội bộ (1.167 Typhimurium) có 36 bộ gen kháng ít nhất một thuốc theo cột
`Resistance Pattern` mà cột `Resistance Determinants` ghi "No determinants detected".
27/36 thuộc 2015–2016. Ba cách giải thích loại trừ nhau ở mức từng bộ gen:
(a) gene có trong read nhưng rơi khỏi bản lắp ráp hoặc chú giải (lắp ráp thiếu);
(b) gene chỉ có ở độ sâu thấp (quần thể hỗn hợp, mất plasmid, nhiễm chéo);
(c) read không có gene (kiểu hình sai, ghép nhầm mẫu, hoặc cơ chế ngoài catalog).

## Phương pháp (cố định)
- Read: tệp `_1.fastq.gz` của run đầu tiên ENA trả về cho BioSample, đọc tối đa 600.000 read đầu.
- Map bằng minimap2 (mappy, preset `sr`, best_n 20) vào `AMR_CDS.fa` của AMRFinderPlus
  2026-08-07.1 cộng 5 đoạn 3 kb của nhiễm sắc thể LT2 (NC_003197.2, vị trí 0,5 / 1,5 / 2,5 /
  3,5 / 4,5 Mb) làm mốc độ sâu một bản sao.
- Chỉ nhận phép gióng có độ tương đồng ≥ 0,97 và dài ≥ 60 nt.
- Mỗi họ gene (trường họ trong tiêu đề FASTA) lấy allele có độ phủ chiều dài lớn nhất.
- `đủ` = phủ ≥ 0,90 chiều dài VÀ độ sâu ≥ 0,25 lần trung vị năm đoạn mốc.
  `thấp` = phủ ≥ 0,50 nhưng không `đủ`. Còn lại `vắng`.
- Họ kỳ vọng theo kiểu hình: A → `bla*`; S → `aadA*`, `ant(3'')`, `aph(3'')-I*`, `aph(6)-I*`;
  Su → `sul*`; T → `tet(*)`; C → `floR`, `cat*`, `cml*`; Gen → `aac(3)*`, `ant(2'')*`.
  Nal và Col không đánh giá được bằng có/vắng gene, loại khỏi mẫu số.

## Nhóm
- Ca: cả 36 bộ gen.
- Đối chứng dương: 12 bộ gen kháng CÓ determinant, bốc ngẫu nhiên hạt giống 20261129,
  9 từ 2015–2016 và 3 từ các năm sau.
- Đối chứng âm: 12 bộ gen không kháng thuốc nào và trống determinant, cùng cách bốc.

## Quy tắc phán xử
- R1 (phương pháp hợp lệ): ở đối chứng dương, ≥ 95% họ gene mà bảng NARMS ghi được gọi `đủ`;
  ở đối chứng âm, 0 họ gene thu nhận nào trong danh sách kỳ vọng được gọi `đủ`.
  R1 trượt thì dừng, không đọc nhóm ca.
- R2 (ca có kiểu hình đánh giá được, không tính ca chỉ kháng STR): giả thuyết "lắp ráp thiếu"
  được ủng hộ nếu ≥ 50% ca có ít nhất một họ kỳ vọng `đủ`; bị bác nếu ≤ 25%.
  Dự đoán của em: ≤ 25%.
- R3 (14 ca chỉ kháng STR): dự đoán ≤ 2/14 có họ STR `đủ`.
- Báo riêng số ca `thấp`, không gộp vào `đủ`.

## Không được nói
Vắng trong 600.000 read đầu của R1 không chứng minh kiểu hình sai; nó chỉ loại (a).
