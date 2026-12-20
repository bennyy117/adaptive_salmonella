# Chốt trước đợt T, viết sau R, trước khi đo T

Viết sau khi đã thấy P, S và R, trước khi chạy bất kỳ phép đo nào của T.

## Câu hỏi còn lại

Mô hình 4.073 cột mất 0,115 tỉ lệ bỏ sót khi phải đoán ngược về thời kỳ cũ; mô hình 30 cột họ gene
mất 0,014; luật tra gene không mất gì. Hai lời giải thích đã bị loại: mức nền theo thời kỳ (P5, chỉ
phủ 3 trên 7 thuốc) và nhớ dòng (R1 tới R3, trượt cả ba).

Giả thuyết thứ ba: **chính các cột đánh dấu đã thay**. Mô hình học trên thời kỳ mới sẽ bám vào các
cột accessory đi kèm kháng **ở thời kỳ mới** (xương sống plasmid, phage, gene hàng xóm trên cùng
đoạn chèn). Nếu những cột ấy hiếm hoặc không còn gắn với kháng ở thời kỳ cũ, mô hình mất chỗ bám.
Họ gene thì không bị, vì họ gene **là** cơ chế chứ không phải hàng xóm của cơ chế.

## Đã biết trước khi viết

- Ma trận accessory có 18.125 cột, dải 1 tới 99 phần trăm còn 4.073 cột.
- Ma trận họ gene có 30 cột; luật tra gene dùng một tập con của chúng.
- CHƯA xem: bất kỳ hệ số hay tương quan theo cột nào, bất kỳ con số nào của T.

## Định nghĩa

Với mỗi thuốc, **dấu của thời kỳ mới** là 20 cột có |phi| lớn nhất với nhãn kháng, tính **chỉ trên
713 bộ gen thời kỳ mới**. Rồi tính lại phi của đúng 20 cột đó **chỉ trên 454 bộ gen thời kỳ cũ**.
`giữ lại` là trung bình phi ở thời kỳ cũ chia trung bình phi ở thời kỳ mới, lấy theo giá trị tuyệt
đối, trung bình 7 thuốc chính.

## Dự đoán

- **T1.** Với cột accessory, `giữ lại` **dưới 0,50**. Tức quá nửa sức gắn của dấu biến mất khi đổi
  thời kỳ.
- **T2.** Với cột họ gene, `giữ lại` **từ 0,80**. Tức cơ chế giữ nguyên sức gắn.
- **T3.** Tỉ lệ bộ gen **kháng** mang dấu: trung vị tần suất của 20 dấu accessory trong nhóm kháng
  thời kỳ cũ thấp hơn trong nhóm kháng thời kỳ mới, ở ít nhất 5 trên 7 thuốc.

Nếu T1 và T2 cùng đạt thì câu hỏi "mô hình đọc gì ở đợt cũ" có lời đáp: nó đọc hàng xóm của cơ chế,
và hàng xóm thì thay theo thời kỳ còn cơ chế thì không.

## Không được nói

- phi tính trên 454 và 713 bộ gen có sai số lấy mẫu; phải báo khoảng bootstrap, không chỉ điểm.
- Chọn 20 cột trên chính thời kỳ mới rồi đo lại trên thời kỳ cũ là một phép so **có thiên lệch hồi
  quy về trung bình**: cột được chọn vì phi lớn thì phi của nó ở tập khác sẽ nhỏ hơn kể cả khi
  không có gì đổi. Bắt buộc phải có đối chứng: chọn 20 cột trên **một nửa** thời kỳ mới rồi đo trên
  **nửa kia** của cùng thời kỳ mới. `giữ lại` của T1 chỉ có nghĩa khi so với đối chứng đó.
