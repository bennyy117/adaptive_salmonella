# Chốt trước, đợt EM (16/12/2026): luật nói gì về 91 ô trung gian mà dự án vứt đi

## Câu hỏi

Đêm thứ hai mươi tám phát hiện bốn thuốc mất hẳn một bậc khỏi lưới MIC vì dự án **bỏ ô trung gian**. Có 91 ô như vậy ở cohort nội bộ: AUG 68, CHL 11,
FOX 8, TET 4. Chưa đêm nào nhìn chúng. Đợt này hỏi luật tra gene gọi chúng là gì, và chúng nằm ở đâu giữa hai nhóm kia.

## Định nghĩa, chốt trước khi chạy

- **Ô trung gian**: cặp (bộ gen nội bộ, thuốc) mà cột `<thuốc> Concl` của NARMS ghi `I`. Dự án bỏ chúng khỏi nhãn, nên chúng không có nhãn dự án.
- **Luật tra gene**: `K.rule_pred` với danh mục `K.revise(K.audit(Xe, Ye, K.CN.FAM_DRUG))`, học trên cohort ngoài, đúng như các đêm trước.
- **Tỉ lệ gọi kháng** của một nhóm ô: số ô mà luật gọi kháng chia cho số ô trong nhóm.
- **Mang gene liên quan**: bộ gen có ít nhất một họ gene của thuốc ấy trong danh mục.

## Luật đọc, chốt trước khi chạy

- Ba nhóm so sánh là: ô trung gian, ô nhãn kháng, ô nhãn không kháng, **của cùng một thuốc**.
- Mọi con số gộp tính trên tập ô, không lấy trung bình của trung bình.
- "Nằm giữa" nghĩa là tỉ lệ gọi kháng của ô trung gian **lớn hơn hẳn** của ô không kháng và **nhỏ hơn hẳn** của ô kháng.

## Luật rỗng

Phát biểu riêng cho một thuốc cần **từ 10 ô trung gian trở lên**: chỉ AUG (68) và CHL (11) đủ. FOX (8) và TET (4) không được phát biểu riêng. Phát biểu
gộp cần từ 30 ô trở lên.

## Dự đoán

1. **EM1 (tin 72)**: Gộp bốn thuốc, luật gọi kháng **dưới 50 phần trăm** số ô trung gian.
2. **EM2 (tin 78)**: Tỉ lệ gọi kháng của ô trung gian nằm **hẳn giữa** tỉ lệ của ô không kháng và của ô kháng, tính gộp.
3. **EM3 (tin 60)**: Riêng AUG, luật gọi kháng **dưới 25 phần trăm** trong 68 ô trung gian.
4. **EM4 (tin 55)**: Ô trung gian mang gene liên quan ở tỉ lệ **ít nhất gấp đôi** ô không kháng của cùng thuốc, tính gộp.

## Không được nói gì

- Không được nói ô trung gian là ô kháng hay ô nhạy. Chúng là một lớp thứ ba mà dự án chọn vứt đi.
- Không được suy ra cho cohort ngoài, nơi chỉ có 29 bản ghi trung gian trong 64.937 bản ghi kiểu hình.
- Không được nói kết quả này đòi đổi chính sách. Đợt EN và EP mới hỏi điều đó.
