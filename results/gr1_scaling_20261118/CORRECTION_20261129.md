# Đính chính 29/11/2026

75,9% ô nhãn dùng trong lượt chạy này là kiểu hình do mô hình XGBoost của BV-BRC dự đoán, không
phải đo (xem `../SUMMARY_20261129_VI.md` mục 1). Chạy lại trên nhãn đo thật ở
`../gr1_scaling_lab_20261129/SUMMARY_VI.md`:

- Kết luận "700 lên 2.334 bộ gen chỉ +0,0078 AP" không còn chỗ dựa (không đủ bộ gen có nhãn đo thật).
- "175 bộ gen đạt 96,9% AP" không tái lập: 175 lên ~557 được +0,0251 AP, VME 0,30 xuống 0,17.
- Lợi ích đa dạng serovar còn +0,0280 ở ngân sách khớp (trước 0,0628).
- Phần hơn 0,1600 AP của mô hình học so với luật còn 0,0906, gần như toàn bộ từ FIS.
- Kết luận "CHL trên cohort ngoài là nhãn bẩn" đúng về hiện tượng, sai về nguyên nhân: đó là lỗi
  của mô hình BV-BRC (trùng nhãn đo thật 0,677), không phải trộn phương pháp AST.
- Tái lập được: ra ngoài serovar không mất AP; VME không bão hoà theo số bộ gen.
