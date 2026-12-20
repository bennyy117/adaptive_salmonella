# Chốt trước, đợt BS: cách chữa không cần nhãn có mang sang được mô hình khác và cohort khác không (08/12/2026, đêm thứ mười bốn)

## Chuyện gì đang treo

Đợt AA kết luận: "đừng cố đoán tỉ lệ kháng của nơi triển khai từ chính dữ liệu", vì EM trên điểm thô chỉ
lấy lại 3 phần trăm. Đợt BQ (bản kiểm toán bị bỏ quên, rồi em tự tính lại) cho thấy kết luận ấy chỉ đúng với
điểm **chưa hiệu chỉnh**: hiệu chỉnh điểm bằng Platt trên dự đoán CV **bên trong thời kỳ huấn luyện**, rồi
chạy EM trên tập kiểm không nhãn, rồi gọi kháng đúng tỉ lệ EM ước, thì với L2 ở C bằng 1 nội bộ:

- chiều kiểm thời kỳ cũ (tỉ lệ kháng **tăng** so với tập huấn luyện): bỏ sót 109 xuống 72, báo nhầm 19 lên
  40, lấy lại 76 phần trăm phần mà tỉ lệ thật lấy lại được;
- chiều kiểm thời kỳ mới (tỉ lệ **giảm**): bỏ sót 84 xuống 61, nhưng báo nhầm 87 lên **171**;
- gộp hai chiều, tổng lỗi 299 lên 344.

Cũng là phát hiện sau khi nhìn, trên một cấu hình. Đợt này hỏi nó có mang sang được không.

## Những gì em đã biết trước khi chạy

- Ba con số trên, và sai số tỉ lệ trung bình của EM sau Platt: 0,0110 ở chiều cũ, 0,0222 ở chiều mới.
- Tỉ lệ kháng gộp: nội bộ thời kỳ cũ 0,1312, mới 0,1023; ngoài cohort thời kỳ cũ 1.715 trên 10.661 ô,
  khoảng 0,161, mới 685 trên 4.933, khoảng 0,139. Ở cả hai cohort, thời kỳ cũ có tỉ lệ cao hơn.
- Em **chưa** chạy hiệu chỉnh hay EM trên bất cứ cấu hình nào ngoài L2 C bằng 1 nội bộ.

## Định nghĩa, chốt trước khi chạy

- **Ba cấu hình giữ lại:** nội bộ accessory L1 chọn C trung thực; ngoài 30 cột L2 C bằng 1; ngoài 30 cột L1
  chọn C trung thực. Mô hình, C, phép chia y hệt đợt BR.
- **Cách chữa không cần nhãn:** dự đoán CV 5 phần **bên trong thời kỳ huấn luyện** bằng đúng mô hình ấy;
  khớp hồi quy logistic một biến trên logit của các dự đoán ấy (Platt); áp vào điểm của tập kiểm; chạy EM
  (Saerens và cộng sự) với tỉ lệ tập huấn luyện làm tiên nghiệm; gọi kháng đúng round(n nhân tỉ lệ ước) bộ
  gen điểm cao nhất. Không một nhãn nào của tập kiểm được dùng.
- **Chiều tỉ lệ tăng** = kiểm thời kỳ cũ; **chiều tỉ lệ giảm** = kiểm thời kỳ mới (theo tỉ lệ gộp ở trên).

## Dự đoán, viết trước khi chạy

**BS1.** Ở chiều tỉ lệ tăng, cách chữa làm **giảm bỏ sót** so với ngưỡng 0,5 ở **cả 3** cấu hình. Tin chừng
60 phần trăm.

**BS2.** Ở chiều tỉ lệ giảm, cách chữa làm **báo nhầm tăng ít nhất 20 phần trăm** so với ngưỡng 0,5 ở **ít nhất
2 trên 3** cấu hình. Tin chừng 60 phần trăm.

**BS3.** Gộp hai chiều, cách chữa làm **tổng lỗi tăng** so với ngưỡng 0,5 ở **ít nhất 2 trên 3** cấu hình. Tin
chừng 55 phần trăm.

**BS4.** Tỉ lệ do EM sau Platt ước **gần tỉ lệ thật hơn** tỉ lệ tập huấn luyện (sai số tuyệt đối trung bình
qua các thuốc) ở **ít nhất 5 trên 6** ô cấu hình nhân chiều. Tin chừng 70 phần trăm.

## Luật đọc kết quả, chốt trước

- BS1 và BS4 đạt: ước tỉ lệ từ dữ liệu không nhãn **làm được** khi đã hiệu chỉnh, và câu của đợt AA phải
  rút lại ở mọi nơi nó xuất hiện, không chỉ ở L2.
- BS2 và BS3 đạt: cách chữa có giá, và giá rơi đúng vào chiều tỉ lệ giảm, nên không được khuyến nghị nó như
  một cách dùng mặc định; chỉ dùng khi có lý do tin rằng tỉ lệ ở nơi triển khai cao hơn tập huấn luyện.

## Phải báo dù kết quả thế nào

- Bảng sáu ô: bỏ sót và báo nhầm ở 0,5, ở tỉ lệ thật, ở tỉ lệ do EM sau Platt ước; sai số tỉ lệ của tập
  huấn luyện, của EM thô và của EM sau Platt.

## Không được nói

- Mọi so sánh với "tỉ lệ thật" dùng tỉ lệ của chính tập kiểm, nên đó là chặn trên, không phải cách dùng.
- Ba cấu hình, hai cohort; không nói gì về serovar hay cách chia khác.
