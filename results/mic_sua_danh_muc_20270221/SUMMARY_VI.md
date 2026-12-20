# Đợt HAJ và HAK: ba kết quả chiều nay dùng nhầm danh mục gene, và cách sửa đẻ ra một cải tiến thật

Chấm xong 19:01 ngày 14/12/2026. Chốt trước ở `PREREGISTRATION_HAJ.md` (18:59) và
`PREREGISTRATION_HAK.md` (19:01).

## Câu một dòng

**Đợt HAE, đợt HAF và nhánh quy tắc gene của bản thảo hai đều dùng bản đồ `FAM_DRUG`, mà chính dự án đã
đính chính từ 08/12.** Làm lại bằng danh mục allele đúng thì hiệu ứng chính **sống và mạnh hơn**, câu
"Saintpaul là tầng yếu nhất" **là tạo tác**, quy tắc gene **mạnh hơn hẳn** so với điều bài đang nói, và
khi ghép quy tắc với đường ống thì được một cấu hình **bỏ sót ít hơn 43 phần trăm mà gần như không mất
lời gọi chắc nào**.

## Chuyện gì đã sai

`FAM_DRUG` trong `code/seqgraph_pipeline/canon.py` gộp họ gene theo tiền tố ba chữ. Dòng đầu của
`results/gr1_reannot_20261120/SUMMARY_VI.md` đã ghi từ 08/12: nó gán `aph` (strA, strB, gene
streptomycin) cho gentamicin và **bỏ `ant(2'')-Ia`**, cơ chế gentamicin thật. Danh mục đúng là **danh mục
máy ở mức allele** của đợt AV (`results/gr1_catalog_20261208/av_bang_allele.csv`), gán allele vào thuốc
theo trường `Subclass` của NCBI. Em đã không đọc dòng đính chính ấy trước khi dùng bản đồ.

Phân nhóm lại 631 ca kháng: nhóm thiếu cơ chế co từ **46 xuống 24**. **Hai mươi hai** ca gentamicin bị
xếp nhầm là "thiếu" trong khi mang allele gentamicin (21 ca `ant(2'')-Ia`, 1 ca `grdA`), và **17 trong
số ấy là Saintpaul**; thêm một ca amox clav mang `blaFOX-5`, enzyme lớp C mà bản đồ cũ bỏ sót. Đi chiều
ngược lại có một ca gentamicin chỉ mang `aph(3')-Ia`.

> Chốt trước HAJ ghi "23 ca gentamicin" ở phần đếm. Sai: 23 là tổng số ca đổi từ thiếu sang mang, trong
> đó 22 là gentamicin. `verify.py` bắt được. Em không sửa chốt trước vì đợt đã có kết quả.

## HAJ: làm lại, đúng cả sáu

| | bản đồ sai (HAE) | danh mục allele đúng |
|---|---|---|
| nhóm thiếu cơ chế | 46 ca | **24 ca** |
| bỏ sót nhóm mang, có trọng số | 0,0085 | **0,0099** |
| bỏ sót nhóm thiếu, có trọng số | 0,1957 | **0,3333** |
| tỉ số nguy cơ, có trọng số | 22,9 | **33,7** |
| tỉ số nguy cơ, nhánh nền | 6,4 | **10,8** |
| trọng số lớp cắt bớt, nhóm mang | 75% | **71%** |
| trọng số lớp cắt bớt, nhóm thiếu | 10% | **11%** |
| ca còn bỏ sót mà thiếu cơ chế | 9 trên 14 | **8 trên 14** |

**Khẳng định chính sống, và mạnh hơn.** Phép chữa thống kê chỉ với tới được ca mà đặc trưng mang cơ chế.

**Nhưng câu của HAF về Saintpaul là tạo tác.** HAF viết Saintpaul là tầng yếu nhất (tỉ số 5,7) và kéo con
số gộp xuống. Với danh mục đúng, tỉ số trong Saintpaul là **128**, vì 17 ca Saintpaul mang allele gentamicin
bị xếp nhầm vào nhóm thiếu, mà đường ống lại bắt đúng chúng, nên chúng làm loãng nhóm thiếu. Tầng
Saintpaul nay chỉ còn 13 bộ gene thiếu, dưới ngưỡng 15 đã chốt, nên **không phải phép thử**. Bảy dòng kia
vẫn đúng chiều: 0,5714 so với 0,0185.

**Và quy tắc gene mạnh hơn hẳn điều bài đang nói:**

| | lời gọi chắc | bỏ sót |
|---|---|---|
| quy tắc theo bản đồ sai | 0,9035 | 0,0729 |
| **quy tắc theo danh mục allele** | **0,9286** | **0,0380** |
| đường ống, có trọng số | 0,7504 | 0,0222 |

Phép đổi chác của đường ống so với quy tắc đúng: **1.782 lời gọi chắc lấy 10 ca kháng, tức 178 xét
nghiệm mỗi ca**, chứ không phải 48. Bản thảo phải sửa ở năm chỗ.

## HAK: ghép quy tắc với đường ống, đúng cả ba

Hai thứ bỏ sót những ca **khác nhau**: quy tắc bỏ sót đúng 24 ca thiếu cơ chế, đường ống bỏ sót 8 ca thiếu
và **6 ca mang cơ chế mà vẫn bị gọi chắc**. Nên chỉ gọi nhạy khi **cả hai** cùng nói nhạy:

| | lời gọi chắc | bỏ sót |
|---|---|---|
| đường ống một mình | 0,7504 | 0,0222 (14 ca) |
| **ghép quy tắc với đường ống** | **0,7487** | **0,0127 (8 ca)** |

Mất **17** lời gọi chắc trên 9.999 quan sát để bắt thêm **6** ca kháng, tức **3 xét nghiệm mỗi ca**, và
trội đường ống một mình ở **cả sáu** thuốc. Không có tham số nào, không học gì, chỉ dùng danh mục có sẵn
của dự án. Lời gọi của đường ống đã là ngoài fold, nên đây là ước lượng ngoài mẫu trung thực.

Theo quy tắc đọc đã chốt, **phép ghép thành cấu hình khuyến nghị mới** của bản thảo.

## Cái đợt này không nói

Số ca bỏ sót của phép ghép (8) đã biết từ phép đếm trước khi chốt, nên không tính là phép thử; chỉ tỉ lệ
lời gọi chắc là chưa biết. Nhóm thiếu cơ chế chỉ 24 ca, nhỏ, và 13 trong đó là Saintpaul.

## Sổ cái

HAJ: sáu phép thử, sai không, dự báo sai 2,10. HAK: ba phép thử, sai không, dự báo sai 1,10. **Kết quả HAF
trên sổ cái giữ nguyên** như đã chấm theo chốt trước của nó, kèm đính chính ở đầu tóm tắt HAF.
