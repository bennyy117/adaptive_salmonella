# Chốt trước, đợt BQ: đọc bản kiểm toán nhóm ngưỡng bị bỏ quên (08/12/2026, đêm thứ mười bốn)

## Chuyện gì đang treo

`KIEM_TOAN_VI.md` (đêm thứ năm) ghi rằng nhóm kiểm toán các đợt W, Y, Z, AA **không chạy được** vì hết
hạn mức, và chỉ mục `DEM_20261208_VI.md` vẫn liệt các đợt W tới AA là "chưa kiểm toán độc lập". Đêm nay
em thấy điều đó sai: trong `code/gr1_audit/` có mười hai tệp `audit_thr_yab_*.py` viết lúc 17:54 tới
18:48 ngày 07/12, và trong `results/gr1_audit_20261208/` có console của chín phần C1, C1b, C2C3, C4,
C5, C5b, C6, C7, C7b. Kiểm toán viên đã chạy, chỉ chưa kịp viết báo cáo, và không ai đọc kết quả.

## Những gì em đã biết trước khi viết tệp này

- Tên tệp, giờ ghi, cỡ tệp, và **docstring** của từng tệp mã kiểm toán (mục đích của từng phần).
- Docstring của C6 tự nói một phát hiện: `LogisticRegression(C=1, max_iter=3000)` với `tol` mặc định
  1e-4 dừng sau 22 tới 38 vòng lbfgs, hàm mục tiêu còn cách cực tiểu (AMP 10,104 so với 9,969), điểm
  từng bộ gen lệch tới 0,3 so với nghiệm hội tụ. Em **chưa** biết điều đó làm đổi con số nào bao nhiêu.
- Các đợt P, R, S, W, Y, AA dùng lbfgs mặc định với `max_iter=3000`; các đợt từ AY trở đi dùng
  liblinear. Đợt BN (liblinear, L2, C bằng 1) cho mức phạt gộp bảy thuốc +0,1186 ở thời kỳ cũ; đợt Y
  (lbfgs) cho +0,1162.
- Em **chưa mở một console nào** của kiểm toán viên.

## Vì sao đợt này không tính là phép thử mới

Đáp án đã nằm trên đĩa từ 07/12 trước khi em viết dự đoán. Theo đúng luật đã dùng cho mười hai dự
đoán ở đêm thứ năm, chúng được đếm vào tổng nhưng **không** vào số phép thử thật, dù em chưa nhìn.

## Dự đoán, viết trước khi đọc

**BQ1, tái lập.** Với hạt và cách khớp của bản gốc, mã độc lập của kiểm toán viên tái lập các con số
đầu đề của W (0,74; 0,72; 1,95; 2,02; 0,79), Y (+0,1162; +0,0291; AP tụt 0,042; AUC tụt 0,018), Z (AP
hơn +0,0627) và AA (EM lấy lại 0,0024; cắt phân vị theo tỉ lệ thật 0,1453 và +0,0073) trong sai số
0,002 (tỉ số trong 0,02). Con số nào kiểm toán viên không tính thì ghi "không kiểm", không tính vào.
Tin chừng 75 phần trăm.

**BQ2, hội tụ.** Khớp tới hội tụ (`tol` 1e-8), khoảng bỏ sót gộp bảy thuốc ở thời kỳ cũ giữa nhánh
vượt thời kỳ và nhánh chia ngẫu nhiên ở ngưỡng 0,5 (bản gốc +0,1162) vẫn **ít nhất 0,08**. Tin chừng 75
phần trăm.

**BQ3.** Khớp tới hội tụ, phần của khoảng ấy mà ngưỡng thần xóa được (bản gốc 75 phần trăm) vẫn nằm
**giữa 60 và 90 phần trăm**. Tin chừng 60 phần trăm.

**BQ4.** Khớp tới hội tụ, phần hơn về AP của L1 so với L2 ở thời kỳ cũ (bản gốc +0,0627) vẫn **ít nhất
0,03**. Tin chừng 65 phần trăm.

**BQ5.** Chạy EM trên mọi bộ gen của thời kỳ kiểm, kể cả ô trung gian mà bản gốc đã lọc, thì AA1 vẫn
trượt: EM lấy lại **dưới 10 phần trăm** khoảng cách tới ngưỡng thần. Tin chừng 80 phần trăm.

**BQ6.** EM sau khi hiệu chỉnh điểm bằng Platt bên trong thời kỳ huấn luyện lấy lại **dưới một nửa**
phần mà cắt phân vị theo tỉ lệ thật lấy lại được. Tin chừng 65 phần trăm.

**BQ7.** BBSE cũng lấy lại **dưới một nửa** phần ấy. Tin chừng 60 phần trăm.

**BQ8.** Đếm cả bỏ sót lẫn báo nhầm thay vì chỉ bỏ sót, phần của chỗ thua vượt thời kỳ mà ngưỡng thần
xóa được **thấp hơn 75 phần trăm**. Tin chừng 60 phần trăm.

**BQ9.** Qua nhiều hạt cắt cỡ, tỉ số khoảng cách láng giềng gần nhất của W1 (cũ tới mới chia mới tới
cũ) **dưới 1 ở ít nhất 95 phần trăm** số lần rút. Tin chừng 80 phần trăm.

**BQ10.** Đo theo **hiệu** thay vì mức tuyệt đối (C1b): khi rút bộ gen cùng thời kỳ khỏi tập tham
chiếu, khoảng cách tới láng giềng gần nhất **tăng nhiều hơn ở bộ gen thời kỳ cũ**. Tin chừng 55 phần
trăm.

## Luật đọc kết quả, chốt trước

- BQ2 trượt: mọi con số L2 dùng lbfgs từ đợt P tới AA phải tính lại khi hội tụ, và những gì deck 57
  tới 61 nói về mức phạt thời kỳ của L2 phải đính chính.
- BQ1 trượt ở con số nào: con số ấy được đính chính ở tóm tắt và deck nơi nó xuất hiện.
- Bất cứ chỗ nào kiểm toán viên nói khác bản gốc, em tự tính lại bằng mã của em trước khi ghi là đúng.

## Phải báo dù kết quả thế nào

- Từng phần C1 tới C7b: bản gốc nói gì, kiểm toán viên ra gì, em tính lại ra gì.
- Đính chính ở đầu `KIEM_TOAN_VI.md` rằng nhóm này **đã** chạy.
