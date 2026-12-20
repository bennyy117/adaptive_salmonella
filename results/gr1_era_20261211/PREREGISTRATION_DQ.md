# Chốt trước, đợt DQ: mức allele có vượt được trần không, ở đúng chỗ luật họ gene hỏng (11/12/2026, đêm thứ hai mươi tư)

## Chuyện gì đang treo

Đợt DM đêm qua đo rằng nhóm luật gọi âm **không học được từ 30 họ gene** (diện tích ROC ngoài mẫu 0,481, bắt được 0 trên 41). Điều treo số 26 viết rằng
muốn vượt trần thì phải đổi **đầu vào**. Mức allele là bậc đầu vào gần nhất đang có sẵn: 114 allele thay vì 30 họ.

## Những gì em đã biết trước khi chạy, và chỗ đã có đáp án trên đĩa

- **Đợt O (08/12, `ADDENDUM_O_allele.md`) đã đẩy lên mức allele** và trả lời hai câu mà em **không** hỏi lại đêm nay: trong 30 họ chỉ còn **một** cặp
  (thuốc, họ) mà các allele bên trong khác nhau có ý nghĩa (`aac` cho gentamicin); và mô hình học trên ma trận allele, giao thức giữ lại một serovar, gộp
  mọi ô chỉ còn hơn luật −0,0039 AP với khoảng −0,0235 tới +0,0147.
- Đợt O cũng mổ nhóm luật gọi âm **của riêng FIS** ở mức họ: 11 ca kháng không mang `sul` hầu như không mang gì, và thêm bất kỳ họ nào cũng không cứu ca
  nào.
- Chưa ai chạy mức allele **trong nhóm luật họ gọi âm**, qua **hai cohort**, cho các thuốc khác FIS. Đó là phép thử đêm nay.
- Đếm trước khi viết tệp này: 114 allele khác nhau, 44 allele có ở ít nhất 10 bộ gen, trung bình 3,79 allele mỗi bộ gen (kể cả `mdsA`, `mdsB`).

## Định nghĩa, chốt trước khi chạy

- Ma trận allele: một cột cho mỗi allele có ở **ít nhất 10 bộ gen** trong 3.685 bộ gen của hai cohort, bỏ `mdsA` và `mdsB`.
- Lặp lại đúng giao thức của đợt DM, chỉ đổi đặc trưng: giữ bộ gen **luật họ gọi âm**, huấn luyện L1 trên nhóm ấy của cohort **nội bộ**, kiểm trên nhóm ấy
  của cohort **ngoài**; C chọn bằng CV năm lớp trong tập huấn luyện trên lưới 0,01 tới 10.
- Luật rỗng giữ nguyên như DM: chỉ chấm các thuốc có ít nhất 10 ca kháng trong nhóm luật gọi âm ngoài cohort (AMP, FIS, TET).

## Dự đoán, viết trước khi chạy

**DQ1.** Diện tích ROC gộp ba thuốc **vẫn dưới 0,70**. Tin chừng 75 phần trăm.

**DQ2.** Nó **cao hơn** con số 0,481 của mức họ. Tin chừng 60 phần trăm.

**DQ3.** Ở ngân sách bằng số ca kháng, bắt được **nhiều hơn 0** (mức họ bắt được 0 trên 41). Tin chừng 55 phần trăm.

**DQ4.** Không thuốc nào trong ba thuốc đạt diện tích ROC từ 0,70 trở lên. Tin chừng 70 phần trăm.

## Luật đọc kết quả, chốt trước

- DQ1 và DQ4 đạt: mức allele **không** vượt được trần, và điều treo số 26 phải nói hẹp lại: bậc đầu vào tiếp theo không phải allele mà là thứ khác (đột
  biến điểm, dữ liệu đọc thô).
- DQ3 đạt mà DQ1 vẫn đạt: có một chút tín hiệu nhưng không dùng được; phải báo bằng số ca tuyệt đối.

## Không được nói

- 41 ca kháng là rất mỏng; mọi diện tích ROC ở đây phải báo kèm số ca.
- Mức allele của dự án là tên allele do AMRFinderPlus gọi, không phải trình tự; nó không thấy được đột biến điểm.
