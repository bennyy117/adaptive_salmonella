# Chốt trước đợt P, đêm 08/12/2026

Viết trước khi chạy bất kỳ phép đo nào dưới đây. Mã sẽ ở `code/gr1_era/`.
Tiếp nối kết quả F4 ngày 07/12 và việc còn treo từ ba đợt liền.

## Vì sao có đợt này

Ngày 07/12, mục F4: hồi quy logistic trên ma trận accessory đoán được "bộ gen này phân lập năm 2015
hoặc 2016" với AUC **0,959**, và vẫn **0,930** khi giữ trọn dòng, nên không phải chỉ là cấu trúc
quần thể. Đợt 2015 và 2016 cũng là nơi chứa 18 trên 20 bộ gen kháng mà trống gene. Tức mọi phép chia
ngẫu nhiên theo bộ gen đều nói cho mô hình biết bộ gen đến từ thời kỳ nào, mà thời kỳ thì gắn với
chất lượng nhãn. Việc này đã bị ghi là "chưa đo" ba đợt liền.

## Đã biết trước khi viết (không tính là dự đoán)

1. `results/temporal_generalization.csv` (sổ tay 04, cohort **khác**: 1.920 huấn luyện và 675 kiểm,
   tổng 2.595 bộ gen, không phải 1.167 của nhánh gr1) **đã** cho thấy chia theo thời gian làm hỏng
   kết quả, ví dụ AMP bỏ sót 0,0371 khi chia ngẫu nhiên và 0,8286 khi chỉ huấn luyện trên quá khứ.
   Nên **"chia theo thời gian thì tệ hơn" không phải phát hiện mới**, và đợt này không được trình bày
   như thế. Cái chưa ai đo là ba thứ ở mục P1 tới P3 dưới đây.
2. Cohort nội bộ gr1: 1.167 bộ gen Typhimurium, **454** phân lập 2015 hoặc 2016 và **713** từ 2017
   tới 2022. (Lần đầu em viết 416 và 751: nhầm với số bộ gen *giải trình tự muộn theo BioSample*
   của 06/12, là một định nghĩa khác. Sửa trước khi chạy P, chưa xem kết quả nào.)
3. Luật tra gene không huấn luyện gì, nên nó là mốc duy nhất không thể rò rỉ thời kỳ.
4. Danh mục gene dùng ở đây là **bản sửa của 08/12** (`gr1_catalog_20261208`), không phải bản gốc.
5. CHƯA xem: tỉ lệ kháng theo thời kỳ, và bất kỳ kết quả nào của P.

## Thiết kế

Với mỗi thời kỳ E (2015 tới 2016, và 2017 tới 2022) và mỗi thuốc, đo trên **đúng cùng một tập kiểm**
là E, ba thứ:
- `ngẫu nhiên`: dự đoán cho E lấy từ CV 5 phần chia ngẫu nhiên trên cả 1.167 bộ gen, nên tập huấn
  luyện có cả bộ gen cùng thời kỳ với E.
- `khác thời kỳ`: mô hình huấn luyện **chỉ** trên thời kỳ kia, dự đoán cho E.
- `luật`: luật tra gene, không huấn luyện.

Hiệu giữa `ngẫu nhiên` và `khác thời kỳ` trên cùng tập kiểm chính là thứ mà việc trộn thời kỳ mua
được. Mô hình: hồi quy logistic C bằng 1 trên ma trận accessory 18.125 cột (đúng mô hình mà
`lr18125` của 15/11 dùng), và trên ma trận họ gene 30 cột, để tách phần do số chiều.

## Dự đoán

- **P1.** Trên tập kiểm 2015 tới 2016, tỉ lệ bỏ sót của mô hình khi huấn luyện ở thời kỳ kia **tệ
  hơn ít nhất 0,05** so với khi chia ngẫu nhiên, trung bình 7 thuốc chính. Tin cao.
- **P2.** Khoảng cách đó trên tập kiểm 2017 tới 2022 **nhỏ hơn** khoảng cách trên 2015 tới 2016.
  Tức đợt cũ là đợt lạ, không phải hai chiều như nhau. Tin vừa.
- **P3.** Luật tra gene (không huấn luyện) **hơn** mô hình huấn luyện ở thời kỳ khác, về F1 gộp, ở
  **cả hai** thời kỳ. Tin vừa. Đây là phép kiểm có ý nghĩa nhất của đợt: nếu trượt thì mô hình học
  thật sự mang theo thứ gì đó qua được ranh giới thời kỳ.
- **P4.** Bỏ hẳn các bộ gen có ô kháng mà trống gene rồi chạy lại: khoảng cách ở 2015 tới 2016 giảm
  **dưới một nửa**. Tức hiệu ứng thời kỳ không phải chỉ do 20 bộ gen đó. Tin vừa.
- **P5.** Tỉ lệ kháng khác nhau giữa hai thời kỳ ở ít nhất 4 trên 7 thuốc chính, chênh tuyệt đối từ
  0,05. Nếu đúng thì cơ chế rò rỉ là: nhận ra thời kỳ cho mô hình một mức nền miễn phí. Tin vừa.

## Không được nói

- Không được nói "chia theo thời gian làm hỏng mô hình" như phát hiện mới: sổ tay 04 đã có, trên
  cohort khác. Phần mới là so với **luật tra gene** trên cùng tập kiểm, và việc tách hai chiều thời
  kỳ.
- Một mô hình tệ đi khi đổi cách chia **không** chứng minh nó học sai; cũng có thể bài toán khó hơn
  thật. Phải luôn báo kèm mốc luật, vì luật không huấn luyện nên nó đo độ khó của tập kiểm.
- Thời kỳ 2015 tới 2016 chỉ có 416 bộ gen, nên mọi con số huấn luyện trên nó đều ít dữ liệu hơn.
  Phải báo thêm một nhánh đối chứng: huấn luyện ngẫu nhiên nhưng **cắt xuống cùng cỡ**, để tách phần
  do ít dữ liệu khỏi phần do khác thời kỳ.
