# Chốt trước, đợt FD (20/12/2026): hiệu năng có đi theo đường thấy không

## Câu hỏi

Đợt FC đo khi nào phép soát **thấy** cặp đáng bỏ. Đợt này hỏi điều người dùng thật sự quan tâm: khi nào số ô sai **giảm**, và giảm có đúng bằng phần của
cặp ấy không.

## Định nghĩa, chốt trước khi chạy

- **Chia đôi cố định**: xáo 2.518 bộ gen ngoài bằng hạt giống 2026, nửa đầu là **kho soát A** (1.259 bộ gen), nửa sau là **tập chấm B** (1.259 bộ gen).
- **Tập ô chấm**: các ô của đợt EQ đêm thứ ba mươi thuộc bộ gen trong B. Dưới danh mục chuẩn `K.CN.FAM_DRUG` có **54** ô sai trên 3.663 ô (16 bỏ sót,
  38 báo nhầm).
- **Bốc cỡ N từ A**: N trong 100, 200, 400, 600, 800, 1000, 1259; 20 lần bốc độc lập mỗi cỡ.
- **Chấm**: soát trên mẫu, áp lên tập ô chấm B, đếm ô sai.
- **Cải thiện**: số ô sai nhỏ hơn 54.

## Luật đọc, chốt trước khi chạy

- Tập ô chấm **không đổi** theo N, nên mọi cỡ so được với nhau và với danh mục chuẩn.
- Bộ gen trong B **không bao giờ** nằm trong mẫu soát, nên không rò rỉ.
- Báo cáo trung vị và khoảng giữa 10 và 90 phần trăm của 20 lần bốc ở mỗi cỡ.

## Luật rỗng

Tập ô chấm cần từ 20 ô sai trở lên dưới danh mục chuẩn; hiện có 54.

## Dự đoán

1. **FD1 (tin 72)**: Trung vị số ô sai **không đổi** so với 54 ở **mọi** cỡ từ 400 trở xuống.
2. **FD2 (tin 60)**: Ở cỡ lớn nhất (toàn bộ A, 1.259 bộ gen), **dưới một nửa** số lần bốc có cải thiện.
3. **FD3 (tin 65)**: Mỗi khi có cải thiện, phần cải thiện **chỉ** do bỏ (AXO, blaHERA), không do cặp nào khác.
4. **FD4 (tin 50)**: **Không lần bốc nào** ở bất kỳ cỡ nào làm số ô sai **lớn hơn** 54.

## Không được nói gì

- Không được so con số của đợt này với con số 100 hay 77 của các đêm trước; tập ô chấm ở đây chỉ là một nửa.
- Không được nói phép soát "vô dụng" ở cỡ nhỏ; nó chỉ không đổi gì, và không đổi gì cũng là một kết quả an toàn.
