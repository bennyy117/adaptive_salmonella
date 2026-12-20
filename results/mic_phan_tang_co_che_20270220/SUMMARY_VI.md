> **Đính chính 19:05 ngày 14/12/2026, đọc trước.** Phần lớn "nhiễu Saintpaul" mà đợt này phân tầng là
> **tạo tác của bản đồ sai** `FAM_DRUG`: 17 trên 22 ca gentamicin bị xếp nhầm vào nhóm thiếu cơ chế là
> Saintpaul mang allele gentamicin (gần hết là `ant(2'')-Ia`). Với danh mục allele đúng (đợt HAJ, `results/mic_sua_danh_muc_20270221/`),
> nhóm thiếu là 24 bộ gene, tỉ số trong Saintpaul là **128** chứ không phải 5,7, và câu "Saintpaul là tầng
> yếu nhất, kéo con số gộp xuống" **sai**. Tầng Saintpaul nay chỉ 13 bộ gene thiếu, dưới ngưỡng 15, nên
> không phải phép thử. Bảy dòng kia vẫn đúng chiều (0,5714 so với 0,0185). Kết quả trên sổ cái giữ nguyên
> vì chốt trước ghi rõ bản đồ `FAM_DRUG`; em không sửa số bên dưới.

# Đợt HAF: hiệu ứng "thiếu cơ chế thì hay bị bỏ sót" sống qua phân tầng theo dòng

Chạy xong 16:03, chấm xong 16:04 ngày 14/12/2026. Chốt trước ở `PREREGISTRATION_HAF.md`, viết 15:41 và
**sửa một chỗ lúc 15:43, trước khi có bất kỳ kết quả nào**, lý do ghi trong chính tệp ấy.

## Câu một dòng

**Khẳng định sống.** Ca kháng thiếu họ gene cơ chế của thuốc bị bỏ sót nhiều hơn ca mang cơ chế, và
điều đó đúng **cả trong Saintpaul** lẫn **ở bảy dòng kia gộp lại**, nên nó không phải là chuyện của
riêng một dòng. Nhưng **độ lớn thì rất khác nhau**: tỉ số 5,7 trong Saintpaul so với 33,1 ở bảy dòng
kia.

## Vì sao đợt này tồn tại

Đợt HAE (mô tả) cho tỉ số 22,9 lần. Rồi lúc 15:38 em kiểm nhóm "thiếu cơ chế" gồm những ai và thấy
**Saintpaul đóng 29 trên 46**, trong khi chỉ chiếm 17,6 phần trăm ca kháng (tỉ số chênh 10,5, Fisher p
dưới 10 mũ trừ 12). Nên hiệu ứng có thể chỉ là "Saintpaul" đội lốt "thiếu cơ chế". Đợt này phân tầng
để biết.

## Thiết kế, và một chỗ em phải nói rõ

Fold bỏ **hai** serovar, nên mỗi bộ gene được chấm ở **6 hoặc 7 fold** thay vì một. **Đơn vị phân tích
là BỘ GENE**, mỗi bộ cho một trị duy nhất là tỉ lệ fold mà nó bị bỏ sót. Nếu lấy đơn vị là
bộ-gene-nhân-fold thì cùng một bộ được đếm bảy lần và mọi trị p đều vô nghĩa; em viết chuyện này vào
chốt trước **trước khi chạy** để khỏi bị cám dỗ về sau.

631 bộ gene kháng, 8 dòng, 6 thuốc, 8.830 cặp bộ-gene-nhân-fold.

## Chấm sáu dự đoán: đúng cả bốn cái chấm được, dự báo sai 1,80

| | nội dung | đo được | kết quả |
|---|---|---|---|
| HAF1 | gộp mọi dòng, thiếu cao hơn mang | **0,2174** so với **0,0141** | ĐẠT |
| HAF2 | **trong Saintpaul** vẫn đúng | 0,0591 so với 0,0105 | **ĐẠT** |
| HAF3 | ở bảy dòng kia gộp lại vẫn đúng | 0,4874 so với 0,0147 | ĐẠT |
| HAF4 | Breslow Day cho p dưới 0,05 | chỉ **2 dòng** đủ cả hai nhóm | **không phải phép thử** |
| HAF5 | chiều giữ ở từ 5 dòng | chỉ 2 dòng đủ | **không phải phép thử** |
| HAF6 | tỉ số trong Saintpaul nhỏ hơn | **5,66** so với **33,11** | ĐẠT |

**Quy tắc rỗng lại bắn**, và lần này vì nhóm thiếu cơ chế quá nhỏ ở hầu hết các dòng: Infantis 1 bộ,
Montevideo 1, Newport 2, Enteritidis 5 (mà nhóm mang của nó chỉ có 1), Anatum 0, Kentucky 0. Chỉ
Heidelberg và Saintpaul có từ 3 bộ ở **cả hai** nhóm, mà ngưỡng đòi 4 dòng.

Nên **không đo được tính không đồng nhất một cách hình thức**, dù bảng cho thấy nó rất lớn.

## Bảng đầy đủ, nhánh có trọng số

| dòng | mang cơ chế | thiếu cơ chế |
|---|---|---|
| Kentucky | 84 bộ, 0,0000 | không có |
| Anatum | 21 bộ, 0,1213 | không có |
| Montevideo | 23 bộ, 0,0062 | 1 bộ, 1,0000 |
| Infantis | 78 bộ, 0,0147 | 1 bộ, 1,0000 |
| Newport | 103 bộ, 0,0125 | 2 bộ, 1,0000 |
| Enteritidis | 1 bộ, 0,0000 | 5 bộ, 0,6000 |
| Heidelberg | 193 bộ, 0,0118 | 8 bộ, 0,1607 |
| **Saintpaul** | **82 bộ, 0,0105** | **29 bộ, 0,0591** |

Mọi dòng có cả hai nhóm đều cùng chiều. Nhưng Saintpaul là dòng **yếu nhất**, và nó lại chiếm phần lớn
nhóm thiếu cơ chế, nên con số gộp bị nó kéo xuống chứ không phải kéo lên. **Tức nếu có thiên lệch thì
thiên lệch theo hướng làm hiệu ứng trông nhỏ đi.**

## Đối chiếu nhánh nền

| | mang | thiếu | tỉ số |
|---|---|---|---|
| gộp | 0,0737 | 0,2205 | 3,0 |
| Saintpaul | 0,0401 | 0,0640 | 1,6 |
| bảy dòng kia | 0,0792 | 0,4874 | 6,2 |

Trọng số lớp nâng tỉ số từ 3,0 lên 15,4 khi gộp, và từ 6,2 lên 33,1 ở bảy dòng kia. **Phép chữa làm
nhóm mang cơ chế tốt lên nhiều, nhóm thiếu cơ chế gần như không.** Đó chính là khẳng định của hình 6,
nay đã qua phân tầng.

## Chuyện này sửa gì trong bản thảo

Mục 8 và Bàn luận đang ghi con số của đợt HAE là **mô tả**. Nay phần phân tầng đã **qua chốt trước**,
nên phải viết lại cho đúng: khẳng định về **chiều** là kết quả có chốt trước trên 631 bộ gene; khẳng
định về **độ lớn** vẫn phải báo theo tầng, vì tính không đồng nhất không đo được hình thức mà bảng thì
cho thấy nó lớn.

## Sổ cái

Bốn phép thử thật, sai không, dự báo sai 1,80. Hai dự đoán thành "không phải phép thử", không vào sổ
cái. Buổi này (HR tới HAF): **67 phép thử, 26 sai, dự báo 29,6**.
