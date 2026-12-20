# Bảng S3 của bài báo gốc, đo lại trên cùng cohort

Ghi chú A8 trong `PLAN.md`. Code: `code/gr1_lineage/annotate_paper.py`.
Bảng số: `paper_s3_crosscheck.csv`.

Phụ lục bài báo gốc (`1-s2.0-S209580992500030X-mmc1.docx`, bảng S3) liệt kê 5 đặc
trưng tương quan nhất với kháng thuốc cho mỗi thuốc, kèm chú giải chức năng. Dự
án này đọc ra 5 cột cassette từ trọng số mô hình tuyến tính và suốt nhiều tháng
ghi là "cần sequence để chú giải". Bảng S3 chú giải sẵn hai trong năm cột đó.

## 1. Bốn trên bốn: chú giải của họ trùng phép đo chứa của A5

A5 đo `P(allele | cột)` trên bảng 71 allele có tên. Bảng đó là bản giải mã cột
`Resistance Determinants` của bảng mẫu NARMS, tức chú giải kiểu gen do NCBI sinh
ra và đi kèm sẵn bộ dữ liệu, không phải một pipeline trình tự do dự án tự chạy
(đã kiểm lại 17/11, có unit test dựng lại từng ô). Bảng S3 chú giải cột bằng pipeline chú giải của NCBI. Hai con đường
khác nhau hoàn toàn, và chúng khớp nhau ở từng cột có tên gene:

| cột | chú giải của bài báo | allele mà A5 đo được | `P(allele \| cột)` |
|---|---|---|---|
| `FKE51_24750` | C class beta lactamase CMY-2 | `blaCMY-2` | 1,0000 |
| `EEK86_04735` | IS1380 like element ISEc9 family transposase | `blaCMY-2` | 1,0000 |
| `CKP39_24515` | A class broad spectrum beta lactamase TEM-1 | `blaTEM-1B` | 0,9697 |
| `floR` | Chloramphenicol/Flufenicol efflux MFS transporter FloR | `floR` | 1,0000 |

Đây là đối chứng mà A3 đã đi tìm và thất bại. A3 đòi khớp hai chiều và trượt vì
Roary xé gene. Phép đo một chiều của A5 thì đúng, và bảng S3 xác nhận nó bằng một
nguồn bên ngoài.

Điều này đổi được câu chữ ở **một** chỗ, và chỉ một chỗ. Trước đây câu tối đa
được phép là "cột `FKE51_24750` đánh dấu đúng những bộ gen mang `blaCMY-2`". Nay
có thể nói thêm: "và pipeline chú giải của NCBI, theo bảng S3 của bài báo gốc,
chú giải chính locus tag đó là beta lactamase lớp C CMY-2". Vẫn **không** phải là
một phép xác nhận trình tự do dự án này tự làm; đó là chú giải của người khác,
trích dẫn được.

Phần mới thật sự là `EEK86_04735`: một **transposase họ ISEc9**. ISEcp1 và ISEc9
là đúng những nguyên tố di động vận chuyển `blaCMY-2`. Nên cassette không phải
năm cột ngẫu nhiên đi cùng nhau, nó là gene kháng cộng với bộ máy di chuyển nó.
Đó là lý do cơ chế cho điều đã đo được từ trước: không bộ gen nào mang lẻ **một**
cột trong năm cột. Phân bố chính xác là

| số cột cassette mang | số bộ gen |
|---|---|
| 0 | 1.102 |
| 1 | 0 |
| 2 | 3 |
| 3 | 6 |
| 4 | 44 |
| 5 | 12 |

## 2. Bảng S3 trộn ba loại đặc trưng rất khác nhau

Hai phép đo tách được chúng: độ chứa trong allele có tên, và precision khi dùng
cột một mình.

**Loại một, determinant thật.** `FKE51_24750` (CMY-2), `CKP39_24515` (TEM-1),
`floR`. Precision khi dùng một mình bằng 1,00 ở đúng thuốc mà dược lý nói nó
phải đúng. `CKP39_24515` là ví dụ đẹp: precision 1,00 ở AMP, nhưng chỉ 0,09 ở
AUG và 0,06 ở AXO. Đúng như một penicillinase phải hành xử, vì AUG có chất ức
chế và AXO là cephalosporin.

**Loại hai, hành khách đi cùng nguyên tố di động.** `merT` và `merA` là gene
kháng thuỷ ngân, không liên quan gì tới beta lactam, nhưng bài báo xếp chúng hạng
3 và 4 cho AXO. Phép đo nói vì sao: `P(sul2 | merA) = 0,9512`,
`P(blaCMY-2 | merA) = 0,90`. Chúng nằm trên cùng một integron. Cùng loại:
`HF382_003898` (endonuclease, `P(sul2|cột) = 0,9762`), `FER41_22475`,
`CYN48_22375`, `GY345_004353` (cả ba `P(sul2|cột)` khoảng 0,98),
`GRX98_004990` ("recombinase", `P(blaTEM-1B|cột) = 0,9688`, precision AMP 1,00),
và `HF382_003966` ("LysR family regulator", `P(floR|cột) = 1,0000`).

Nói cách khác, phần lớn bảng S3 là **cùng một nguyên tố được đếm nhiều lần**, chứ
không phải nhiều cơ chế kháng khác nhau. Đây đúng là điều A5 đã nói về chính các
cột của dự án này, và nó áp dụng y nguyên cho bảng của bài báo.

**Loại ba, gene tần suất cao gần như không có tín hiệu biên.**

| cột | chú giải của bài báo | số bộ gen mang | precision một mình |
|---|---|---|---|
| `GXG79_15935` | Bacteriophage tail tape measure protein | 946 trong 1.167 | AMP 0,047 và AUG 0,018 |
| `GP118_004663` | DUF1367 Family Proteins | 835 trong 1.167 | CHL 0,022 |

`GXG79_15935` là đặc trưng **hạng 1** của bài báo cho cả AMP và AUG, và nó có mặt
trong 81% cohort. Dùng một mình nó gần như không dự đoán được gì. Điều này không
chứng minh bài báo sai: thuật toán của họ là cực đại hoá thông tin tương hỗ **có
điều kiện**, nên một cột có thể hữu ích khi đi cùng cột khác dù biên của nó rỗng.
Nhưng nó có nghĩa là bảng S3 **không** đọc được như một danh sách gene kháng
thuốc, và nó khớp với kết quả riêng của dự án này rằng AMP, AUG và CHL bị dòng
phát sinh loài gây nhiễu còn AXO với FOX thì không: đúng hai thuốc mà hạng 1 của
bài báo là một determinant thật (`FKE51_24750`) là AXO và FOX.

## 3. Một điều nhỏ nhưng nên ghi

`sugE`, đặc trưng hạng 2 của bài báo cho cả AXO và FOX, **không có** trong ma
trận 18.125 cột gene phụ mà chính họ công bố. Nên nó phải đến từ phần gene lõi
hoặc từ nguồn đặc trưng khác (bảng của họ trộn cả SNP, ví dụ `snp581705` ở AUG
hạng 5). Chỉ ghi lại, không suy diễn thêm.

## 4. Đính chính: bài báo không báo accuracy

Phụ lục **không dùng một lần nào** các từ accuracy, F1, AUC, precision hay recall.
Bảng S4 có tiêu đề "The T-test results of AMP and FOX antimicrobials on prediction
models with 50 features" và chỉ gồm ba cột Mean, Variance, P value, chỉ cho hai
thuốc AMP và FOX. Dòng SARPLLM là 0,911 và 0,951. **Chỉ số không được ghi tên.**

Vậy nên:

- Trình bày 0,911 và 0,951 như "accuracy của bài báo gốc" là **sai**, và đã bị
  sửa, xem `CORRECTION_20261117.md`.
- Con số "khoảng 95%" không có trong bài báo. Nó là con số của truyền thông, như
  ký ức dự án đã ghi từ trước.
- Phát biểu an toàn duy nhất: bài báo báo cáo F1 trong phần chính, và bảng S4 báo
  cáo một chỉ số không nêu tên cho hai thuốc. Không có cơ sở để so dự án này với
  bài báo "trên chính metric của họ là accuracy", vì họ không công bố accuracy.
