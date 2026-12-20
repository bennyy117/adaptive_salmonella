# Chốt trước, đợt CR: bảng tra gene có đoán MIC tốt hơn GCN hồi quy của GR1 không (08/12/2026, đêm thứ hai mươi)

## Chuyện gì đang treo

Đồ án GR1 trên dữ liệu Salmonella có năm GCN **hồi quy MIC** bên cạnh năm GCN phân loại. Hai mươi đêm chưa đêm nào đụng tới chúng. Kết quả đã công
bố (`results/gr1_gcn/SUMMARY_VI.md`, `AUDIT_VI.md`): R bình phương tập kiểm 0,23 tới 0,40 (đơn vị mg/L); MAE tệ hơn mốc trung vị huấn luyện ở bốn trên năm
thuốc; checkpoint tốt nhất ở epoch 158 tới 200. Chưa ai so chúng với một bảng tra gene dùng để đoán MIC.

## Những gì em đã biết trước khi chạy

- Các con số đã công bố ở trên, và RMSE (mg/L): AMP 9,4371; AUG 6,3052; AXO 3,9566; CHL 6,0922; FOX 5,6798. MAE: 5,0492; 3,3697; 1,2944; 3,8729; 2,8495.
- MIC trong `data/gr1_gcn/mic.csv` chỉ có vài mức (AMP: 1, 2, 4, 32), và mức trên cùng là đỉnh dải đo bị chặn.
- Em **chưa** dựng bộ đoán MIC từ bảng tra, và chưa xem độ phân tán của dự đoán GCN hồi quy.

## Định nghĩa, chốt trước khi chạy

- **Bộ đoán hai mức từ bảng tra:** với mỗi thuốc, bảng tra (danh mục `cat_sua`, như đợt BV) chia bộ gen thành gọi kháng và không. Trên 816 bộ gen huấn
  luyện của split GCN, lấy **trung bình** MIC (mg/L) mỗi nhóm để so RMSE, và **trung vị** mỗi nhóm để so MAE; đoán cho 234 bộ gen tập kiểm.
- So với dự đoán tập kiểm đã lưu của GCN hồi quy (`regression_{thuốc}_test_predictions.csv`), cùng đơn vị mg/L.
- **Độ phân tán:** độ lệch chuẩn của dự đoán GCN trên tập kiểm, chia độ lệch chuẩn của MIC thật trên tập kiểm.

## Dự đoán, viết trước khi chạy

**CR1.** Bộ đoán hai mức (trung bình) có RMSE tập kiểm **thấp hơn** GCN ở **ít nhất 4 trên 5** thuốc. Tin chừng 80 phần trăm.

**CR2.** Bộ đoán hai mức (trung vị) có MAE tập kiểm **thấp hơn** GCN ở **ít nhất 4 trên 5** thuốc. Tin chừng 75 phần trăm.

**CR3.** Dự đoán của GCN bị nén: độ phân tán **nhiều nhất 0,5** ở **ít nhất 3 trên 5** thuốc. Tin chừng 60 phần trăm.

## Luật đọc kết quả, chốt trước

- CR1 và CR2 đạt: kết luận trung tâm (bảng tra hơn mô hình học) mở rộng sang nhánh hồi quy của GR1; báo cáo nên so GCN hồi quy với bộ đoán hai mức này,
  không chỉ với trung bình và trung vị.
- CR3 đạt: nhánh hồi quy cũng có dấu hiệu sụp như nhánh phân loại, và nên được kiểm như thí nghiệm `readout_20261114` đã kiểm nhánh phân loại.

## Không được nói

- MIC bị chặn ở đỉnh dải, nên mọi sai số mg/L ở nhóm kháng là sai số với một con số đã bị cắt.
- Một split; bảng tra dùng danh mục đã sửa trên cohort ngoài, không nhìn nhãn nội bộ.
