# Soát lần mười ba: kiểm ba khẳng định mới viết hôm nay (13/12/2026)

Theo đúng bài học của lần mười hai (chỗ vừa viết là chỗ hay sai nhất), em cho một agent độc lập soi **riêng** ba khẳng định mới: C47 (dòng của
mười sáu bộ gen), phần đối chiếu cohort ngoài, và C48 (đọc thô mức protein). **Mười vấn đề.**

Agent xác nhận **mọi con số đầu đề của cả ba khẳng định đều khớp console**, sổ dự đoán (229 trên 728; 216 trên 670 từ đêm hai), con số kiểm
1.315, danh sách mười sáu dự đoán trượt ở Text S4, và tóm tắt 243 chữ. Vấn đề nằm ở **chữ, xuất xứ, một phép đếm, và hai chỗ hai bản chỏi nhau**.

## Nặng nhất: em gọi sai loại cụm dòng, và lỗi ấy có từ trước

Em viết C47 là "accessory-genome cluster" (cụm gene phụ trợ). **Sai.** Cụm `cluster_L150` và `cluster_L300` đến từ
`code/seqgraph_pipeline/lineage_cluster.py`, mà dòng đầu tệp ghi rõ: *"Build lineage clusters from the **core-SNP** matrix"* — ma trận SNP bộ
gen lõi 126.087 vị trí trên 1.167 bộ gen, gom bằng liên kết trung bình trên khoảng cách Hamming. Đó là **cụm SNP bộ gen lõi**, không phải cụm
gene phụ trợ.

Và lỗi này **không phải mới**: C15 ("a preregistered mixture model on accessory-genome clusters") và cả Phương pháp ("lineages were clusters of
the accessory genome") đều gọi sai từ trước. Em kiểm `code/gr1_residual/part_a.py` dòng 51: mô hình hỗn hợp của C15 chạy trên `s.k150`, tức
đúng cụm SNP lõi ấy.

Đã sửa ở cả bảy tệp, và Phương pháp nay nói rõ đây là cụm **của chính dự án** dựng trên 126.087 vị trí, **không phải cụm SNP chuẩn của NCBI** —
câu cảnh báo mà tệp nguồn có mà bản thảo chưa chép.

## Và vì thế lý do em gộp C15 với C47 cũng sai

Em viết: *"because the clustering and the nearest-neighbour lineage result rest on the same accessory-genome data, they are one line of
evidence"*. Sai hai lần: cụm là SNP lõi, còn phép hàng xóm gần nhất thì đúng là chạy trên gene phụ trợ — **hai bảng dữ liệu khác nhau**.

Lý do đúng, và tệp nguồn viết đúng từ đầu: chúng là **một sự thật nhìn hai lần**, không phải một bảng dùng hai lần. Cụ thể: mô hình hỗn hợp của
C15 chạy trên **cùng** cụm SNP lõi ấy (nên hai cái này thật sự không độc lập), còn phép hàng xóm gần nhất tính từ gene phụ trợ nhưng phản ánh
**cùng một quan hệ họ hàng**. Đã viết lại đúng thế.

## Tám chỗ còn lại

| Mã | Chỗ sai | Đã sửa |
|---|---|---|
| 1 | Bàn luận bản đầy đủ nói "mười sáu dự đoán trượt" rồi **liệt kê mười ba**. Thiếu GU2, GU3 và cả GV3 (chỗ thiếu GV3 có từ lần sửa trước, khi em chỉ thêm vào Text S4) | Thêm đủ, đếm lại: **đúng 16** ở cả Bàn luận lẫn Text S4 |
| 4 | Cả hai bản mở đầu C48 bằng *"The measure is sound in both directions"* — mà chiều **đặc hiệu** chính là chiều vòng này chứng minh là hỏng (0 trên 32 đối chứng âm sạch) | "The measure is sensitive… As registered it is not specific enough to answer the question" |
| 5 | **Phương pháp không mô tả cả hai thủ tục mới**: không có dịch sáu khung, 7-mer axit amin, ngưỡng bốn khớp, luật 15 đọc, phép trừ nền 32 sinh đôi, cũng không có phép hoán vị hay Fisher của C47 | Thêm hai đoạn vào cả hai bản |
| 6 | Giới hạn **bản gọn** mất nhãn "hậu nghiệm" mà bản đầy đủ có, nên người đọc bản gọn thấy nó như kết quả thường | Thêm "A further confounder emerged post hoc and we report it against ourselves" |
| 7 | "fourfold depleted" trong khi 8,03 so với 28,44 phần trăm là **3,54 lần**; bản gọn lại nói chắc hơn bản đầy đủ ("roughly fourfold") | "depleted three and a half times over" ở cả hai |
| 8 | Bản gọn nói quy tắc đọc không áp cho **cả hai** dự đoán trượt; thật ra chỉ GU3 có quy tắc ấy | "the reading rule we had fixed for the second of them" |
| 9 | Hai tệp Kết quả còn ghi tiêu đề nội bộ "claims C1 to C38" | Thành C1 tới C48 |
| 10 | Mục lục trong KHUNG còn một dòng lặp và dừng ở C38 | Bỏ dòng lặp, thêm C44 tới C48 vào đúng mục |

## Nhận xét

Lần này **không** có lỗi số: mọi con số khớp console. Lỗi tập trung vào **tên gọi** (cụm gì), **xuất xứ** (lấy từ bảng nào), và **phạm vi**
(quy tắc đọc áp cho dự đoán nào). Ba thứ ấy không lộ ra khi soát số, chỉ lộ ra khi có người đi ngược từ câu chữ về tận mã dựng dữ liệu — và lỗi
gọi sai loại cụm đã sống qua **mười hai** lần soát trước mà không ai bắt.

Thêm một lần nữa: hai trong mười vấn đề là **bản gọn và bản đầy đủ chỏi nhau** (mục 6 và 8). Đó đúng là cơ chế mà lần mười hai đã chỉ ra.
