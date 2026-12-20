# Khôi phục protein đại diện và đối chiếu AMR, ngày 07/11/2026

## Kết quả của đợt nghiên cứu

Đã khôi phục query đại diện cho **304 gene chưa có query**, gồm 314 cặp feature và sequence khác nhau. Trong số đó, 46 gene có hit STRING đủ rõ theo bộ lọc đã chốt, tạo mapping ứng viên gồm 858 gene và 850 protein. Đây là phần phát triển đầu vào; chưa thay graph, checkpoint hoặc kết quả GCN chính.

Ba feature có protein đại diện trùng hoàn toàn với protein catalog thuộc family blaPSE, blaCMY và fosA7. Cả ba đều không đạt bộ lọc STRING hiện tại. Tuy vậy, readout tuyến tính thử thêm ba feature hiện diện này **không làm thay đổi F1 hoặc recall ở cả năm thuốc**. Vì vậy, chưa có bằng chứng đợt bổ sung nhỏ này đã cải thiện chất lượng dự đoán.

## Vì sao sáu genome cũ chưa đủ?

Trong 3.441 gene chưa có query nhưng được gọi hiện diện ở sáu genome cũ, nhiều tên là locus tag từ genome khác. Tên cluster Roary không nhất thiết trùng identifier của CDS trong một genome bất kỳ. Bộ dữ liệu Roary đang có chỉ chứa Rtab nhị phân và ma trận accessory; archive không kèm CSV có source Gene ID hoặc FASTA đại diện cho từng cluster. [Tài liệu Roary](https://sanger-pathogens.github.io/Roary/#output-files) phân biệt rõ những loại đầu ra này.

Đã thử lấy thêm alias qua gene cha trong GFF. Cách này không tạo thêm query đủ điều kiện từ sáu archive cũ. Không tự bỏ hậu tố số hoặc gán `group_` sang một protein chỉ dựa vào tên. Các quy tắc Parent và gene_synonym dựa trên [NCBI GFF3](https://www.ncbi.nlm.nih.gov/datasets/docs/v2/reference-docs/file-formats/annotation-files/about-ncbi-gff3/).

Đường truy xuất có kết quả là tìm locus tag trong nuccore, liên kết sang assembly, rồi lấy GFF và protein FASTA của đúng GenBank accession/version. Một truy vấn protein trả về 0 không chứng minh gene không tồn tại: positive control GXP82_000609 truy được qua nuccore về GCA_011357145.1, nằm trong cohort và có feature đó hiện diện theo ma trận.

Pilot gồm 12 locus tag chọn cố định theo thứ tự từ điển với tiền tố khác nhau, cộng một preflight control đã biết metadata. Cả 13 trường hợp đều đối chiếu được đúng locus và protein_id trong archive nguồn. Kết quả này chỉ cho thấy đường truy xuất khả thi trên mẫu pilot, chưa ước tính tỷ lệ thành công cho toàn bộ locus tag chưa có query. Kế hoạch và mọi response/URL/hash được lưu tại [LOCUS_LOOKUP_PLAN.md](LOCUS_LOOKUP_PLAN.md), [locus_lookup.csv](locus_lookup.csv) và [http_provenance.json](http_provenance.json).

## Query và mapping ứng viên

Dùng 13 archive mới cùng sáu archive cũ, chỉ ghép identifier literal và yêu cầu feature có mặt trong chính genome cấp sequence. Loại CDS/alias mơ hồ, pseudo, protein không có trong FASTA, protein quá ngắn hoặc có stop nội bộ. Kiểm tra va chạm khi nhiều cluster cùng được gán một CDS. Tái tạo đúng 2.869 cặp feature/sequence của 2.048 gene query cũ trước khi đánh giá phần mới.

Trong 304 gene lấy thêm được query, có **73** gene thuộc nhóm 3.441 ban đầu. Trình tự của chúng lấy từ genome sở hữu locus tag; chưa gọi allele/CDS của từng gene trên mọi isolate. Phần còn lại được lấy thêm khi đọc toàn bộ các archive nguồn mới, theo cùng điều kiện và không sử dụng nhãn.

DIAMOND dùng STRING LT2 v12.0, identity ít nhất 90%, query/subject coverage ít nhất 80%, E-value không quá 1e-10. Hit gần ngang điểm được giữ mơ hồ. Mọi sequence đại diện của một feature phải đồng thuận cùng target. Có 46 feature đạt điều kiện; 256 không có hit đủ ngưỡng, một trường hợp mơ hồ và một trường hợp không đồng thuận đầy đủ giữa các sequence. Không hạ ngưỡng để tăng số gene map.

| Mục | Bản gốc | Mapping ứng viên sau pilot |
| --- | --- | --- |
| Genome có protein/GFF dùng làm nguồn | 6 | 19 |
| Gene có trình tự query | 2048 | 2352 |
| Gene qua bộ lọc STRING | 812 | 858 |
| Protein STRING khác nhau | 810 | 850 |
| Median gene hiện diện có mapping | 33,16% | 33,75% |
| Số tập protein hiện diện khác nhau | 1045 | 1077 |

Khi mô tả membership ứng viên, mỗi genome tăng từ 7 đến 35 node, trung bình khoảng 13 node. Số membership khác nhau tăng từ 1.045 lên 1.077. Các số này cho biết biểu diễn có thay đổi, không chứng minh mô hình dự đoán tốt hơn. Bước chọn AMR/VFDB của GR1 vẫn chưa hoàn thiện.

Audit cho thấy 12.585 cột gene chia sẻ presence pattern với ít nhất một cột khác. Riêng nhóm 3.441 có 1.414 cột như vậy. Vì thế không thể gán sequence cho cluster chỉ bằng cách tìm một protein có pattern hiện diện giống nhau.

## Đối chiếu catalog NCBI

Đã tải đủ snapshot AMRFinderPlus database **2026-10-29.1**, format 4.2.0, gồm 10.160 protein reference cùng bảng metadata. Không dùng tệp `.part` cũ. Đây là DIAMOND đối chiếu catalog với identity ít nhất 95%, coverage hai phía ít nhất 90%, không phải chạy executable AMRFinderPlus. Giữ riêng các reference point mutation/disruption, organism suppression, và các trường hợp khác family gần ngang điểm. Quy tắc có trong [CATALOG_PLAN.md](CATALOG_PLAN.md).

| Feature cluster gốc | Family catalog | Loại | Số genome gọi hiện diện | STRING hiện tại |
| --- | --- | --- | --- | --- |
| B6M27_24515 | blaPSE | AMR | 11 | Không đạt bộ lọc |
| B7S82_24940 | fosA7 | AMR | 1 | Không đạt bộ lọc |
| GXP82_004878 | blaCMY | AMR | 1 | Không đạt bộ lọc |

Các số hiện diện là của **feature cluster gốc**, không phải tần suất toàn bộ family trong cohort. Ví dụ, một cluster fosA7 có một mẫu hiện diện chưa cho biết family fosA7 có mặt ở bao nhiêu mẫu qua những cluster khác. Homolog được ghi ở mức family, không tự gọi allele hoặc suy ra AST. Fosfomycin cũng không nằm trong năm thuốc đánh giá chính.

Ngoài ba ứng viên loại AMR, pefA và traT có homolog loại VIRULENCE; arsB thuộc STRESS/METAL. Không gộp chúng vào kháng kháng sinh. Tài liệu [AMRFinderPlus database](https://github.com/ncbi/amr/wiki/AMRFinderPlus-database) mô tả các loại này và giới hạn suy diễn genotype sang phenotype. Đây cũng chưa phải kết quả chạy VFDB.

Positive control tìm lại đúng reference. Cả 314 query xáo amino acid không có hit vượt bộ lọc. Đối chứng này kiểm tra sơ bộ specificity của search, không thay thế kiểm chứng chức năng hoặc phân phối kiểm định thống kê. Kết quả và version/hash ở [catalog/summary.json](catalog/summary.json), [catalog/feature_annotations.csv](catalog/feature_annotations.csv) và [catalog_download.json](catalog_download.json).

## Readout thử ba feature mới

Thử nghiệm này được chốt sau khi xem chú giải, trước khi đọc nhãn theo gene hoặc chạy các readout mới. Chỉ dùng 816 mẫu train theo từng thuốc, cùng ba fold theo signature graph của thí nghiệm trước. Baseline dùng OOF hiện diện 810 protein đã map; readout mới dùng đúng Logistic Regression L2 C=1, cân bằng lớp và ngưỡng 0,5. Validation/test gốc không tham gia. Thêm cả fosA7, không loại nó theo kết quả.

| Thuốc | AP baseline | AP thêm 3 feature | F1 baseline | F1 thêm 3 feature |
| --- | --- | --- | --- | --- |
| AMP | 0,7994 | 0,7994 | 0,7596 | 0,7596 |
| AUG | 0,8143 | 0,8157 | 0,8159 | 0,8159 |
| AXO | 0,7826 | 0,7826 | 0,7156 | 0,7156 |
| CHL | 0,7235 | 0,7247 | 0,6765 | 0,6765 |
| FOX | 0,7151 | 0,7147 | 0,6387 | 0,6387 |

F1 và recall giữ nguyên ở cả năm thuốc. AP của AUG tăng khoảng 0,0014, CHL tăng khoảng 0,0012; các thuốc khác có thay đổi rất nhỏ hoặc giảm. Chưa có cơ sở xem những dao động này là cải thiện đáng tin cậy.

Đối chứng xáo khối ba feature được thực hiện riêng trong phần fit và evaluation của từng fold, giữ số chiều và cấu trúc đồng hiện:

| Thuốc | AP thêm feature thật | AP thêm feature xáo | Recall trước và sau |
| --- | --- | --- | --- |
| AMP | 0,7994 | 0,7991 | 0,7842 |
| AUG | 0,8157 | 0,8145 | 0,8454 |
| AXO | 0,7826 | 0,7826 | 0,7800 |
| CHL | 0,7247 | 0,7224 | 0,7841 |
| FOX | 0,7147 | 0,7150 | 0,7600 |

Đây là readout tuyến tính khám phá, chưa phải GCN cải tiến. Ba cluster mới rất hiếm và chưa đại diện mọi bản sao/allele trong các family. Kết quả âm hiện tại không chứng minh các family đó không liên quan kháng thuốc, hoặc rằng bổ sung AMR feature luôn vô ích. Chi tiết ở [báo cáo readout](../recovered_amr_probe_20261107/SUMMARY_VI.md).

## Kiểm chứng và bước tiếp theo

Đã kiểm tra lại 13 genome/protein nguồn, hash của 314 query, các exact protein match và 20 tổ hợp metrics readout từ dự đoán lưu. Kiểm tra lại phép xáo không đưa feature qua ranh giới fold. Mười ba kiểm tra counterexample cho parser, chống ghép mơ hồ, loại reference POINT và xáo dữ liệu đều đạt. Dữ liệu, split, checkpoint và kết quả GCN gốc giữ nguyên. Xem [independent_verification.json](independent_verification.json).

Bước tiếp theo có căn cứ là mở rộng query có provenance và đối chiếu catalog cho toàn bộ trình tự sẵn có, rồi tổng hợp family từ các cluster đã xác nhận. Các protein có homolog AMR nhưng không map được vào STRING cần được giữ lại trong thiết kế đầu vào thay vì tự động mất khỏi pipeline. Cách đưa chúng vào GCN và cách nhận diện protein cần một ablation riêng, giữ cố định các yếu tố huấn luyện.

Việc thu thập/chú giải trong đợt này không dùng phenotype, nhưng vẫn dùng genotype của cohort cũ. Các folds mới không phải kiểm chứng ngoài và chưa chặn mọi quan hệ dòng vi khuẩn. Không dùng kết quả này để khẳng định vượt bài báo nguồn hoặc chất lượng sử dụng thực tế.

Mã nguồn và hướng dẫn: [code/gr1_query_recovery](../../../code/gr1_query_recovery/README.md). Các kế hoạch, config, provenance, sequence-hit và kết quả âm đều được giữ lại để tái lập.
