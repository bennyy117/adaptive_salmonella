# Chốt trước đợt HAJ: làm lại HAE, HAF và nhánh quy tắc gene bằng danh mục allele đúng

Viết 18:59 ngày 14/12/2026. KHÔNG sửa tệp này sau khi có bất kỳ kết quả nào của đợt.

## Vì sao đợt này tồn tại

Ba kết quả chiều nay (đợt HAE, đợt HAF, và nhánh đối chứng theo quy tắc gene) dùng bản đồ thuốc với
họ gene `FAM_DRUG` trong `code/seqgraph_pipeline/canon.py`. **Bản đồ ấy đã bị chính dự án đính chính
từ 08/12/2026**, ở dòng đầu của `results/gr1_reannot_20261120/SUMMARY_VI.md`: nó gộp theo tiền tố ba
chữ, nên gán `aph` (strA, strB, gene streptomycin) cho gentamicin và bỏ `ant(2'')-Ia`, cơ chế
gentamicin thật. Danh mục đúng của dự án là **danh mục máy ở mức allele** (đợt AV,
`results/gr1_catalog_20261208/av_bang_allele.csv`), gán allele vào thuốc theo trường `Subclass` của
NCBI. Em đã không đọc dòng đính chính ấy trước khi dùng bản đồ.

## Đã đếm, TRƯỚC khi nhìn bất kỳ kết cục nào (18:57)

Phân nhóm lại 631 ca kháng bằng danh mục máy, chỉ đếm nhóm, chưa tính tỉ lệ bỏ sót nào:

- Nhóm thiếu cơ chế co từ **46 xuống 24** ca. Đổi nhóm 24 ca: 23 ca gentamicin đi từ "thiếu" sang
  "mang" (21 allele `ant(2'')-Ia`), 1 ca amox clav đi từ "mang" sang "thiếu".
- **17 trên 23 ca gentamicin đổi nhóm là Saintpaul.** Nhóm thiếu mới: Saintpaul 13 trên 24, tức 0,542.
- Theo thuốc, nhóm thiếu mới: amox clav 16, gentamicin 4, nalidixic 3, cefoxitin 1.
- Trên dữ liệu bỏ hai dòng của HAF: Saintpaul thiếu 13, mang 98; bảy dòng kia thiếu 11, mang 509; chỉ
  Heidelberg và Saintpaul có từ ba bộ gene ở cả hai nhóm.
- Quy tắc gene theo danh mục máy bỏ sót đúng **24 trên 631** ca kháng, tức 0,0380. Con số này **đã
  biết từ phép đếm**, nên mọi dự đoán về nó là **không phải phép thử mới**.

## Đo gì

Lời gọi của đường ống trong `hae_theo_ca.csv` và `haf_theo_bo_gene.csv` **không phụ thuộc** bản đồ cơ
chế, nên không khớp lại mô hình nào. Chỉ phân nhóm lại bằng danh mục máy rồi tính lại các bảng. Nhánh
quy tắc gene tính lại trên đúng 9.999 quan sát bộ-gene-thuốc của sáu thuốc.

## Dự đoán, mỗi cái một độ tin

- **HAJ1** (tin 65) Trên `hae_theo_ca.csv`, nhánh có trọng số lớp: tỉ lệ bỏ sót ở nhóm **thiếu** cơ chế
  cao hơn ở nhóm **mang**.
- **HAJ2** (tin 50) Tỉ số nguy cơ thiếu trên mang ở nhánh ấy **từ 10 trở lên** (đợt HAE đo 22,9 với bản
  đồ sai).
- **HAJ3** (tin 55) Trọng số lớp cắt bỏ sót ở nhóm **mang** cơ chế **nhiều hơn**, tính theo tỉ lệ tương
  đối, so với ở nhóm **thiếu** cơ chế.
- **HAJ4** (tin 85) Nhánh quy tắc gene theo danh mục máy làm phép đổi chác **tệ hơn** cho đường ống so
  với con số 48 xét nghiệm mỗi ca kháng bắt thêm, tức con số mới **trên 48**.
- **HAJ5** (tin 75) Tỉ lệ lời gọi chắc của quy tắc gene theo danh mục máy **từ 0,9035 trở lên**, vì bỏ
  `aph` khỏi gentamicin làm bớt các ca bị gọi kháng oan.
- **HAJ6** (tin 60) Trên dữ liệu bỏ hai dòng, ở **bảy dòng ngoài Saintpaul** gộp lại: tỉ lệ fold bị bỏ
  sót ở nhóm thiếu cao hơn nhóm mang.

Tổng số lần sai dự báo: 2,10 trên 6.

## Quy tắc rỗng

- HAJ1, HAJ2: nhóm thiếu cần **từ 20 ca** (đếm được 24). HAJ3: nhóm thiếu ở nhánh nền cần **từ 3 ca
  bị bỏ sót**, nếu không thì tỉ lệ tương đối không định nghĩa. HAJ6: nhóm thiếu cần **từ 10 bộ gene**
  (đếm được 11).
- **Tầng Saintpaul giữ đúng ngưỡng của HAF**, từ 15 bộ gene mỗi nhóm. Đếm được 13, nên **không phải phép
  thử**, và em không hạ ngưỡng để có phép thử.
- Mọi dự đoán về số ca bỏ sót của quy tắc gene là **không phải phép thử mới**, vì phép đếm đã cho nó.

## Quy tắc đọc

- Lời gọi của đường ống phải **trùng khít** với lời gọi đã lưu: tỉ lệ bỏ sót gộp của nhánh có trọng số
  phải đúng **0,0222** và tỉ lệ lời gọi chắc đúng **0,7504**. Lệch thì nghi cài đặt.
- Nếu **HAJ1 TRƯỢT** thì mọi câu "phép chữa chỉ với tới ca có cơ chế nhìn thấy được" phải **gỡ khỏi bản
  thảo**, cùng hình 6.
- Nếu HAJ1 đạt mà nhóm thiếu chỉ còn 24 ca, thì bản thảo phải **viết con số 24 và nói nó nhỏ**, không
  được giữ các con số 46, 22,9 hay 6,4 của bản đồ sai.
- **Kết quả đợt HAF trên sổ cái giữ nguyên** như đã chấm theo chốt trước của nó, vì chốt trước ấy ghi
  rõ bản đồ `FAM_DRUG`. Nhưng bản tóm tắt HAF phải mang đính chính ở đầu: phần "nhiễu Saintpaul" mà HAF
  phân tầng phần lớn là **tạo tác của bản đồ sai**, vì 17 trên 23 ca xếp nhầm là Saintpaul mang
  `ant(2'')-Ia`.
- Con số "48 xét nghiệm" trong tóm tắt, đoạn tầm quan trọng, Kết quả, Bàn luận và thư gửi toà soạn phải
  thay bằng con số tính theo danh mục máy, dù kết quả có lợi hay bất lợi cho đường ống.
