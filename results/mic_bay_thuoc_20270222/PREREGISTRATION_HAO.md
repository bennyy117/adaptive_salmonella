# Chốt trước đợt HAO: quy tắc gene, đường ống và phép ghép trên BẢY thuốc với nhãn kháng đúng

Viết 20:54 ngày 14/12/2026. KHÔNG sửa tệp này sau khi có bất kỳ kết quả nào của đợt.

## Vì sao

Đợt HAH tìm ra lỗi nhãn kháng của toàn dự án: số đo chặn phải `> v` có MIC thật ít nhất 2v, nên khi 2v
bằng ngưỡng kháng R thì ca ấy kháng theo CLSI mà quy ước cũ `t >= log2(R)` gọi là không kháng. Điều phối
đã kiểm lại: sulfisoxazole có **227** ca kháng chứ không phải 0, cefoxitin **142** chứ không phải 132,
tổng **868** chứ không phải 631. Mọi con số của mục 8 bản thảo (cơ chế, quy tắc gene, phép ghép) tính
trên sáu thuốc với nhãn cũ. Đợt này tính lại trên bảy thuốc với nhãn đúng.

## Nguồn lời gọi, không khớp lại mô hình nào trừ một chỗ

- Năm thuốc nhãn không đổi (amox clav, chloramphenicol, ciprofloxacin, nalidixic, gentamicin): lời gọi
  đã lưu ở `results/mic_co_che_bo_sot_20270219/hae_theo_ca.csv`, vì trọng số lớp không đổi.
- Sulfisoxazole và cefoxitin, nhánh có trọng số lớp: `chac_kn` trong
  `results/mic_kiem_soat_rui_ro_20270221/hah_thu_kiem_duyet.csv`, tức đường ống khuyến nghị chạy lại với
  nhãn đúng (đợt HAH đã kiểm rằng với nhãn cũ nó tái lập khít 9.999 lời gọi đã lưu).
- Nhánh nền (không trọng số): không dùng nhãn khi khớp, nên cefoxitin lấy từ `hae_theo_ca.csv`;
  sulfisoxazole chưa từng chạy, nên chạy `BoDuDoanMIC(can_bang=False)` bỏ một serovar.
- Cơ chế: danh mục allele của dự án, thêm sulfisoxazole sang mã FIS.

## Đã đếm, trước khi nhìn kết cục (20:52)

868 ca kháng; 30 ca không mang allele nào của thuốc (amox clav 16, sulfisoxazole 6, gentamicin 4,
nalidixic 3, cefoxitin 1). Nên quy tắc gene bỏ sót đúng **30 trên 868**, tức 0,0346: **đã biết, không phải
phép thử**.

## Dự đoán

- **HAO1** (tin 70) Phép ghép, nhánh có trọng số, bỏ sót **không quá 0,015** gộp bảy thuốc.
- **HAO2** (tin 70) Phép ghép mất **không quá 0,005** tỉ lệ lời gọi chắc so với đường ống một mình, gộp
  bảy thuốc.
- **HAO3** (tin 65) Phép ghép trội đường ống một mình ở **cả bảy** thuốc (bỏ sót không cao hơn, mất không
  quá 0,02 lời gọi chắc).
- **HAO4** (tin 60) Nhánh có trọng số: tỉ lệ bỏ sót ở nhóm thiếu cơ chế gấp **từ 10 lần** nhóm mang.
- **HAO5** (tin 70) Quy tắc gene có tỉ lệ lời gọi chắc **từ 0,90** gộp bảy thuốc.

Tổng số lần sai dự báo: 1,65 trên 5.

## Quy tắc rỗng và quy tắc đọc

- HAO4 cần nhóm thiếu cơ chế từ 20 ca (đếm được 30).
- **Nhất quán:** trên năm thuốc nhãn không đổi, số lời gọi và số bỏ sót phải trùng khít đợt HAJ, HAK.
  Lệch thì nghi cài đặt.
- Nếu HAO1 hoặc HAO3 trượt thì khuyến nghị phép ghép phải viết kèm con số thuốc nào nó không trội.
- Con số 631, 24, 0,0127, 178 và 3 trong bản thảo phải thay bằng con số bảy thuốc, dù có lợi hay không.
