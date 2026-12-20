# Chốt trước: chạy lại đường cong 18/11 trên nhãn đo thật

Viết 29/11/2026 trước khi chạy. Lý do: `results/SUMMARY_20261129_VI.md` mục 1 cho thấy 75,9% ô
nhãn của lượt 18/11 là dự đoán của mô hình BV-BRC.

## Giữ nguyên
Mã `code/gr1_scaling/run_scaling.py` và `summarise.py` không sửa một dòng; không gian họ gene;
giữ lại một serovar; quy tắc ô đủ lực (≥ 10 kháng, ≥ 10 nhạy); 5 hạt giống; hồi quy logistic C = 1.

## Thay đổi duy nhất
Nhãn = `results/gr1_evidence_20261129/external_labels_lab.csv` (chỉ bản ghi Laboratory Method).
Kết quả ghi vào thư mục này, không đè lên `gr1_scaling_20261118/`.

## Hệ quả đã biết của việc đổi nhãn (không phải kết quả)
Mỗi thuốc chỉ còn 423 tới 826 bộ gen, Saintpaul không có nhãn, nên tối đa 6 serovar cho và các
mức N = 700, 1400 của nhánh B sẽ chạm trần số bộ gen có sẵn. Vì vậy:
- P1 được đọc lại là **P1'**: AP(tất cả) trừ AP(N = 175) < 0,02. Phải báo kèm số bộ gen thật
  của mức "tất cả".
- P2 giữ nguyên: AP(K lớn nhất) trừ AP(K = 1) ≥ 0,05 ở ngân sách 200.
- P4 giữ nguyên: trần trong serovar trừ AP ngoài serovar < 0,10.

## Dự đoán của em
- P1' đạt (bão hoà theo số bộ gen vẫn đúng).
- P2 đạt nhưng nhỏ hơn 0,0628 của 18/11, vì một phần lợi ích đa dạng trước đây là học cách mô
  hình BV-BRC gán nhãn từng serovar.
- "Mô hình học trừ luật" (luật chưa phá hoà, như 18/11) giảm từ 0,1600 xuống dưới 0,10.
  Đã biết trước từ phép thăm dò hôm nay: với luật phá hoà ngẫu nhiên, 24 ô, hiệu là 0,0825 tính
  cả FIS và 0,0022 bỏ FIS; nên dự đoán này không độc lập, chỉ ghi để đối chiếu.

## Quy tắc
Kết luận 18/11 nào đổi dấu hoặc mất ý nghĩa (khoảng tin cậy bootstrap chứa 0) trên nhãn đo thật
thì phải ghi đính chính trỏ về tệp này. Kết luận nào giữ nguyên thì ghi là đã tái lập.
