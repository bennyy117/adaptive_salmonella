# Quy tắc gán allele cho bộ gen mới, đợt HAL

Viết 20:59 ngày 14/12/2026, **trước khi** đo độ đồng thuận với AMRFinderPlus và trước mọi kết quả của đợt.
Không sửa sau khi `hal_dong_thuan.csv` tồn tại.

## Vấn đề phải giải trước

Lời dặn của phiên điều phối: lấy allele từ "ký hiệu phần tử NDARO" của `sp_gene` BV-BRC, khớp với cột
`allele` của `results/gr1_catalog_20261208/av_bang_allele.csv`, ký hiệu không có trong bảng thì dùng quy tắc
gốc họ (`goc`) của `code/gr1_catalog/part_av.py`, và báo bao nhiêu ký hiệu không gán được.

Đã đếm (chỉ đếm dữ liệu đặc trưng, chưa nhìn nhãn hay kết quả nào): trong 39.397 bản ghi NDARO của
`hag_sp_gene_ndaro.csv`, **36.809 bản ghi để trống trường `gene`**, chỉ có 28 ký hiệu khác nhau. Nhưng mỗi
bản ghi có `source_id` là mã protein tham chiếu NDARO (WP_...), và chính mã ấy là cột `Closest reference
accession` trong ba tệp gọi AMRFinderPlus cục bộ mà `part_av.py` đọc. 30.617 bản ghi (113 trên 179 mã) có
mã đã gặp trong ba tệp ấy.

## Biến thể A, đúng chữ lời dặn

Ký hiệu của một bản ghi, theo thứ tự:
1. ký hiệu phần tử mà AMRFinderPlus cục bộ báo nhiều nhất cho mã tham chiếu `source_id` của bản ghi;
2. nếu mã chưa gặp: trường `gene` nếu không trống;
3. nếu vẫn không có: bản ghi **không có ký hiệu**, đếm vào "không gán được".

Gán thuốc cho ký hiệu, theo thứ tự, chép quy tắc `part_av.py`:
1. có trong cột `allele` của `av_bang_allele.csv`: lấy cột `thuoc`;
2. có trong bảng NCBI cục bộ (ba tệp gọi của `part_av.py`, bộ ba Class, Subclass, Element name nhiều nhất):
   hàm `thuoc` chép nguyên của `part_av.py`;
3. dạng `gyrA_`, `gyrB_`, `parC_`, `parE_`: CIP NAL; `acrB_R717`: AZM; `ramR_`: không thuốc nào;
4. gốc họ: các ký hiệu của bảng NCBI cục bộ có cùng `goc` (bỏ chữ số cuối và gạch nối trước nó), lấy bộ ba
   nhiều nhất, rồi hàm `thuoc`;
5. nếu không: **không gán được**.

## Biến thể B, A cộng hai mở rộng cho cách BV-BRC đặt tên

Chỉ áp cho bản ghi mà A để không gán được (không ký hiệu, hoặc ký hiệu không gán được):
1. ký hiệu đúng là `gyrA`, `gyrB`, `parC` hoặc `parE`, hoặc sản phẩm là "DNA gyrase subunit A", "DNA gyrase
   subunit B", "DNA topoisomerase IV subunit A": coi là lời gọi đột biến QRDR, CIP NAL. Lý do: BV-BRC ghi gene
   nhưng không ghi đột biến, và đợt HAG đã thấy họ gyrA của BV-BRC khớp với đột biến điểm của X ở mức thuốc
   (kappa 0,8871 cho NAL và CIP);
2. đọc văn bản sản phẩm theo một bảng cố định các mệnh đề có trong dữ liệu (`hal_allele.SAN_PHAM`), mỗi mệnh
   đề cho một hay vài tiền tố ký hiệu (ví dụ "AAC(3)-II,III,IV,VI,VIII,IX,X" cho `aac(3)-II`, `aac(3)-IV`,
   `aac(3)-VI`, `aac(3)-VIII`, `aac(3)-IX`, `aac(3)-X`; "FloR family" cho `floR`; "CMY/CMY-2/CFE/LAT family"
   cho `blaCMY`; "Sulfonamide resistance protein" cho `sul`); ứng viên là các ký hiệu bảng NCBI cục bộ bắt
   đầu bằng tiền tố, lấy bộ ba nhiều nhất như bước 4. Mệnh đề không nêu họ nào (SMR, protein giả định,
   BasS/PmrB, AcrR, AcrB, VanR, "Subclass B3 beta-lactamase") vẫn không gán được.

Không lọc độ đồng nhất hay độ phủ, cho khớp với đặc trưng P1a mà đường ống dùng ở đợt HAG.

## Chọn biến thể và loại thuốc, viết trước khi đo

- Đo trên các bộ gen huấn luyện của cohort (8 serovar, có MIC, có `sp_gene`): mang allele của thuốc theo
  BV-BRC (A hoặc B) so với mang allele theo AMRFinderPlus (`AMR_genotypes` của `unified_raw_calls.csv`, tách
  như `haj_co_che_allele.tach`, gán bằng cột `thuoc` của `av_bang_allele.csv`), cho bảy thuốc AUG, FOX, CHL,
  CIP, NAL, GEN, FIS. Đại lượng: kappa Cohen theo thuốc.
- **Chọn** biến thể có nhiều thuốc đạt kappa từ 0,80 hơn; hoà thì kappa trung bình cao hơn; vẫn hoà thì A.
- Thuốc có kappa **dưới 0,80** ở biến thể được chọn: **loại khỏi phân tích chính của mọi nhánh** (cả đường
  ống, để bốn nhánh chấm trên cùng tập thuốc), vẫn báo trong phân tích phụ đủ bảy thuốc.
- Báo số ký hiệu và số bản ghi không gán được ở cả A và B.
