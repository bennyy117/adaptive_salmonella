# Ngày 06/12/2026: hai phép đo mới từ lỗ hổng của deck 53

Mã: `code/gr1_reads/newgap_20261206.py`. Slide: `slides/54_nghien_cuu_moi_tu_lo_hong.pptx`.

1. AUG ba mức bằng allele (blaCMY thì R, chỉ blaCARB thì I, còn lại S), 1.167 bộ gen nội bộ:
   đúng 0,988. 64/68 ca I gọi đúng. Cùng luật: bỏ sót 0,036 khi gộp I vào R, 0,070 khi bỏ I.
   Khác biệt AUG giữa hai nhánh code chỉ là định nghĩa nhãn. Bảng: `aug_3lop_bang.csv`, `aug_dinh_nghia.csv`.
2. STR, cohort ngoài, nhãn broth đo thật: MIC 32 đo chính xác chỉ có ở bộ gen mang gene (7/7, 6 aadA1).
   Chủng không gene đo chính xác ở MIC 4 đến 16. Dùng breakpoint NARMS (kháng từ 32): báo nhầm
   20 xuống 13, tỉ lệ 0,0755 xuống 0,0504. Giả thuyết ca bỏ sót nội bộ là chủng hoang dã ở MIC 32
   không được ủng hộ (suy luận chéo cohort, 124 giá trị bị chặn ở 32). Bảng: `str_breakpoint.csv`.

## Đợt 2 (`code/gr1_reads/newgap2_20261206.py`, `console2.txt`)
3. Mức I của thuốc khác: CHL 0/11 ca I có floR, cmlA, catA; TET 0/4; FOX 5/8 có blaCMY.
   Gộp I vào R: 11/14 ca bỏ sót CHL là ca I không gene. Bảng `muc_I_theo_thuoc.csv`.
4. LR ba lớp trên 18.125 cột, phép chia AUG cố định, 234 test: 0,9615; luật 0,9872.
   Luật đúng 6 ca LR sai, ngược lại 0; McNemar p 0,031. Bảng `aug_lr_vs_luat.csv`.
5. Luật AUG trên cohort ngoài (1.451 bộ gen, MIC đo thật, CLSI): accuracy 0,933; R chính xác 120/122.
   I không chuyển được: blaCARB chỉ 1 bộ gen; 81 ca I không có allele của luật, 61 chỉ mang blaTEM-1,
   65 thuộc Saintpaul. blaTEM-1 ở Saintpaul: 99 bộ gen MIC 8, 57 bộ gen MIC 16. Bảng `aug_3lop_ngoai.csv`.

## Đợt 3 (`code/gr1_reads/newgap3_20261206.py`, `console3.txt`)
6. Dự đoán test đã lưu, ngưỡng 0,5; trung bình khớp số đã báo (0,0942; 0,6767; 0,8543; 0,8475).
   Bỏ ca I: CHL VME của G3 0,240 xuống 0,136, LR 0,200 xuống 0,091. Bảng `mo_hinh_bo_I_va_luat.csv`.
7. Luật tra cột Resistance Determinants của NARMS, cùng 234 test: F1 trung bình 0,9581, VME 0,0714,
   ME 0,0010; G3 đạt 0,8543. Luật đúng 24 ca G3 sai, ngược lại 0; McNemar gộp p 1,2e-7.
   Lưu ý: cột determinant là chú giải AMRFinder của NARMS trên cùng bộ gen, là tri thức có sẵn chứ không học từ nhãn.

## Đợt 4 (`code/gr1_reads/newgap4_20261206.py`, `console4.txt`)
8. Luật trên toàn 1.167 bộ gen, 7 thuốc, bootstrap 2.000: F1 từ 0,941 (CHL) đến 0,986 (AXO), cận dưới mọi thuốc trên 0,90.
   Tổng báo nhầm 9 ca. Bảng `luat_toan_cohort_ci.csv`.
9. MIC, 234 test, trung bình 5 thuốc: mức sàn EA 0,884 (ca khó 0,428, đúng bậc 0,726);
   hồi quy GCN gốc EA 0,780 (ca khó 0,711, đúng bậc 0,229); bảng tra MIC theo tổ hợp allele học từ train
   EA 0,980 (ca khó 0,927, đúng bậc 0,814). Bảng `mic_bang_tra_vs_gcn.csv`.
