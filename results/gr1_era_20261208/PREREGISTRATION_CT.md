# Chốt trước, đợt CT: GCN hồi quy của GR1 có được huấn luyện đủ lâu không (08/12/2026, viết ở đêm thứ hai mươi, chạy ở đêm thứ hai mươi mốt)

## Chuyện gì đang treo

Năm GCN hồi quy MIC đã công bố dừng ở 200 epoch, checkpoint tốt nhất ở epoch 199, 197, 158, 197, 200: bốn trong năm thuốc vẫn đang tốt lên ở cuối. Đợt CR cho thấy
bảng tra đoán MIC tốt hơn hẳn (R bình phương 0,75 tới 0,94 so với 0,23 tới 0,40). Câu hỏi giống đợt CM: con số của GCN hồi quy có phải là con số của ngân sách epoch.

## Những gì em đã biết trước khi chạy

- Kết quả đã công bố và đợt CR ở trên. Ở nhánh phân loại (đợt CM, đang chạy), em đã thấy BCE validation của AMP và AUG tiếp tục giảm sau epoch 200 (AMP 0,231 ở
  epoch 420 so với 0,283 tốt nhất của lần gốc); em chưa thấy kết quả tập kiểm nào của đợt CM.
- Em chưa thấy gì của nhánh hồi quy chạy lâu.

## Định nghĩa, chốt trước khi chạy

- `code/gr1_gcn/train_long.py --task regression`: giữ nguyên nhánh hồi quy của `train.py` (MSE trên MIC chuẩn hóa theo train, hạt 42, Adam 0,001, batch 32), ít nhất 200
  epoch, nhiều nhất 1.000, dừng khi 100 epoch liền không hạ được MSE validation; giữ checkpoint tốt nhất trong 200 epoch đầu và tốt nhất cả lần chạy. 2 luồng.
- So trên 234 bộ gen tập kiểm, đơn vị mg/L, như đợt CR.

## Dự đoán, viết trước khi chạy

**CT1.** Ít nhất 3 trên 5 thuốc có checkpoint tốt nhất **sau epoch 200**. Tin chừng 75 phần trăm.

**CT2.** Trung bình R bình phương tập kiểm của lần chạy dài **cao hơn ít nhất 0,10** so với lần đã công bố (0,327). Tin chừng 45 phần trăm.

**CT3.** Bộ đoán hai mức từ bảng tra (đợt CR) vẫn có RMSE thấp hơn lần chạy dài ở **cả năm** thuốc. Tin chừng 85 phần trăm.

## Luật đọc kết quả, chốt trước

- CT2 đạt: con số hồi quy đã công bố đo ngân sách epoch; báo cáo phải nói vậy.
- CT3 đạt: dù huấn luyện lâu hơn, bảng tra vẫn đoán MIC tốt hơn ở mọi thuốc.

## Không được nói

- Một hạt, một split; MIC nhóm kháng bị chặn ở đỉnh dải.
