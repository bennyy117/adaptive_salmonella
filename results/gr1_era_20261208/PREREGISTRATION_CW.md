# Chốt trước, đợt CW: khi GCN có họ gene (CL) và bảng tra bất đồng, bên nào đúng (08/12/2026, đêm thứ hai mươi)

## Chuyện gì đang treo

CL thêm 30 họ gene kháng làm nút cho GCN của GR1, nên nó nhìn được gene như bảng tra, và còn học được từ nhãn. Câu hỏi thực dụng: ở những bộ gen hai bên bất
đồng, bên nào đúng. Câu trả lời đổi theo nhãn: nhãn của GCN gộp trung gian vào kháng (CL được huấn luyện trên nhãn ấy), nhãn dự án bỏ ô trung gian.

## Những gì em đã biết trước khi chạy

- `gr1_newgap_20261206` mục 7 (06/12): trên 234 bộ gen tập kiểm, một luật tra cột Resistance Determinants đúng ở 24 ca mà mô hình gene set G3 sai, ngược lại 0.
  Đó là một luật khác và một mô hình khác; với CL thì chưa ai so.
- Kết quả CL đã thấy khi viết tệp này: AMP 0,987, AUG 0,968 (diện tích ROC); các thuốc khác chưa xong.
- Đợt CC: với nhãn gộp trung gian, bảng tra của dự án bỏ sót phần lớn ca trung gian AUG (mang `blaCARB`), vì danh mục cố ý không có dòng ấy.

## Định nghĩa, chốt trước khi chạy

- 234 bộ gen tập kiểm mỗi thuốc, năm thuốc, gộp. CL gọi kháng khi xác suất từ 0,5 trở lên. Bảng tra: danh mục `cat_sua` như đợt BV.
- **Bất đồng:** CL và bảng tra gọi khác nhau. **Bên đúng:** bên khớp nhãn. Tính riêng cho nhãn của GCN (mọi ô) và nhãn dự án (bỏ ô trung gian).

## Dự đoán, viết trước khi chạy

**CW1.** Với nhãn của GCN, CL đúng ở **ít nhất một nửa** số bất đồng. Tin chừng 55 phần trăm.

**CW2.** Với nhãn dự án, bảng tra đúng ở **ít nhất 70 phần trăm** số bất đồng. Tin chừng 65 phần trăm.

## Luật đọc kết quả, chốt trước

- CW1 và CW2 cùng đạt: bên thắng trong bất đồng đổi theo định nghĩa nhãn; CL thắng chỗ ca trung gian, bảng tra thắng chỗ còn lại.
- CW2 trượt: CL sửa được cả lỗi của bảng tra trên nhãn dự án, tức nó học được thứ bảng tra không có.

## Không được nói

- Vài chục bất đồng; một bộ gen kháng nhiều thuốc góp nhiều ô.
