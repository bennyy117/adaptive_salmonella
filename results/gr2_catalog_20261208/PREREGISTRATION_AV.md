# Chốt trước, đợt AV: danh mục máy dựng từ trường Subclass của NCBI (08/12/2026, đêm thứ bảy)

## Chuyện gì đang treo

Mọi dòng danh mục mà dự án sửa (bỏ `blaHERA` khỏi AXO, bỏ `aph` khỏi GEN, thêm `ant` vào GEN, thêm
`blaFOX` vào AMP và AUG, không thêm `blaCARB` vào AUG) đều được dò ra từ nhãn. Nhưng gốc của lỗi là
`canon.canon` gộp allele theo ba chữ đầu và `FAM_DRUG` viết tay. AMRFinderPlus ghi sẵn cho từng allele
một cột `Class` và `Subclass` do NCBI tuyển chọn. Nếu danh mục dựng **máy móc** từ cột ấy, không nhìn nhãn
nào, mà làm được như danh mục đã sửa, thì bản bàn giao nên là "dùng Subclass của NCBI" thay vì "sửa
bốn năm dòng", và mối lo "danh mục được dò rồi chấm trên cùng dữ liệu" biến mất.

## Những gì em đã biết trước khi chạy

- Các tệp gọi gene của AMRFinderPlus trên máy (`gr2_reannot_20261120/amrfinder_full_calls.tsv`,
  `amrfinder_calls.tsv`, `results/fis_amrfinderplus2026_calls.tsv`) có cột `Element symbol`, `Class`,
  `Subclass`, `Element name`. Đã đếm: các bộ gen của hai cohort mang 114 allele khác nhau
  (`unified_raw_calls.csv`, cột `AMR_genotypes`); 79 allele có `Class` và `Subclass` trong ba tệp ấy; 35
  allele không có, phần lớn là đột biến điểm (`gyrA_D87Y` 94 bộ gen, `gyrA_D87N` 25, `gyrA_S83Y` 24,
  `gyrA_S83F` 14, ...) cùng `aac(6')-Ib4` (24), `dfrA51` (9), `estX-3` (6) và các gene lẻ.
- Em **chưa** in giá trị `Subclass` của allele nào. Nhưng em biết khá rõ quy ước của NCBI từ trước:
  `aph(3'')-Ib` và `aph(6)-Id` thuộc STREPTOMYCIN, `ant(2'')-Ia` có GENTAMICIN, `blaHER` chỉ là
  BETA-LACTAM, AmpC như `blaCMY` và `blaFOX` có chữ "class C" trong tên. Vì thế dự đoán AV1 dưới đây
  **không** phải phép thử mới.

## Định nghĩa, chốt trước khi chạy

**Bảng allele.** Gộp ba tệp gọi gene, một dòng mỗi `Element symbol` (nếu hai tệp ghi khác nhau thì lấy
giá trị xuất hiện nhiều hơn và báo ra). Với 35 allele thiếu:

- Đột biến điểm `gyrA_*`, `gyrB_*`, `parC_*`, `parE_*`: Class QUINOLONE, Subclass QUINOLONE.
  `acrB_R717*`: Class MACROLIDE, Subclass AZITHROMYCIN. `ramR_*`: không gán thuốc nào.
- Gene: lấy **gốc họ** bằng cách bỏ đuôi số allele (`re.sub(r"-?\d+$", "", symbol)`, ví dụ `aadA12`
  thành `aadA`, `blaCTX-M-9` thành `blaCTX-M`, `aac(6')-Ib4` thành `aac(6')-Ib`). Gán `Class`, `Subclass`,
  `Element name` của các allele cùng gốc họ có trong bảng (lấy giá trị nhiều nhất). Không có allele cùng
  gốc họ thì để trống, không gán thuốc nào.

**Allele của mỗi bộ gen.** Cột `AMR_genotypes` của `unified_raw_calls.csv`, bỏ hậu tố sau dấu bằng
(`=PARTIAL`, `=HMM`, ...). Mọi lời gọi, có hậu tố hay không, đều tính là có, đúng như cách ma trận họ
thống nhất được dựng. Nhánh phụ: bỏ các lời gọi có hậu tố.

**Luật từ Subclass sang thuốc** (viết từ ngữ nghĩa của NCBI, chưa nhìn nhãn):

| thuốc | allele được tính |
|---|---|
| AMP | Class BETA-LACTAM |
| AUG, FOX | BETA-LACTAM và ("class C" trong Element name, hoặc Subclass có CARBAPENEM) |
| AXO | BETA-LACTAM và Subclass có CEPHALOSPORIN hoặc CARBAPENEM |
| CHL | Subclass có CHLORAMPHENICOL |
| FIS | Subclass có SULFONAMIDE |
| TET | Subclass có TETRACYCLINE |
| CIP, NAL | Class hoặc Subclass có QUINOLONE |
| GEN | Subclass có GENTAMICIN |

**So sánh.** Bốn danh mục trên mười thuốc: gốc (`FAM_DRUG`, mức họ), sửa (danh mục sửa 08/12, mức họ),
sửa cộng `blaFOX` (đợt AT), và danh mục máy (mức allele). Chấm như mọi đợt: cohort ngoài với bảng nhãn
lab, cohort nội bộ với `Concl` (bỏ I) cho bảy thuốc và chữ trong kiểu hình cho CIP, NAL, GEN. **Ô sai** =
bỏ sót cộng báo nhầm. **Gộp chín thuốc** = mười thuốc trừ CIP (nhãn CIP của cả hai cohort gộp trung gian
vào nhạy, đợt AS); CIP báo riêng.

## Dự đoán, viết trước khi chạy

**AV1 (không phải phép thử mới, dựa trên hiểu biết có sẵn).** Ở mức allele, danh mục máy không tính
`blaHER` cho AXO, không tính `aph(3'')-Ib` hay `aph(6)-Id` cho GEN, tính `ant(2'')-Ia` cho GEN, tính
`blaFOX` cho AMP và AUG, và không tính `blaCARB` cho AUG. Tin chừng 85 phần trăm.

**AV2.** Cohort ngoài, gộp chín thuốc: ô sai của danh mục máy không quá 1,10 lần ô sai của danh mục sửa
cộng `blaFOX`. Tin chừng 60 phần trăm.

**AV3.** Cohort nội bộ, gộp chín thuốc: cùng điều kiện. Tin chừng 60 phần trăm.

**AV4.** Danh mục máy có ít ô sai hơn danh mục gốc ít nhất 30 phần trăm ở cohort ngoài, và ít hơn ở cohort
nội bộ, gộp chín thuốc. Tin chừng 75 phần trăm.

## Luật đọc kết quả, chốt trước

- AV2 và AV3 đạt: khuyến nghị cho `canon.py` đổi thành "lấy danh mục từ `Subclass` của NCBI ở mức allele",
  và các dòng sửa tay chỉ còn là kiểm tra chéo.
- AV2 hoặc AV3 trượt: em liệt từng thuốc và từng allele gây chênh, và bản bàn giao giữ các dòng sửa tay.

## Phải báo dù kết quả thế nào

- Bảng Subclass của mọi allele mang bởi từ 5 bộ gen, kèm thuốc mà luật máy gán.
- Bảng ô sai theo thuốc cho bốn danh mục, cả hai cohort; CIP riêng.
- Các allele mà danh mục máy và danh mục sửa xử lý khác nhau, kèm số bộ gen và số ô đổi.

## Không được nói

- Danh mục máy vẫn dựa vào một bảng luật từ Subclass sang thuốc do em viết; nó "máy" ở chỗ không nhìn nhãn,
  không phải ở chỗ không có lựa chọn của người.
- 35 allele được gán bằng gốc họ, không phải bằng catalog gốc của NCBI.
