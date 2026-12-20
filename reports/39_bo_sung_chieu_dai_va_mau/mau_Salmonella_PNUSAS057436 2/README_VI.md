# Một mẫu dữ liệu Salmonella để đối chiếu báo cáo

Mẫu **PNUSAS057436**, assembly **GCA_003737005.1**, BioSample **SAMN10320078**.
Serotype theo bảng dữ liệu bài báo: **Typhimurium**, năm **2018**.
ID trong cohort: `GCA_003737005.1_PDT000397393.1`. Mẫu thuộc **train AMP**.
Mẫu được chọn theo accession, không chọn theo kháng thuốc hoặc kết quả dự đoán.

## Các tệp

- `genomic.fna`: FASTA genome NCBI, 76 contig, 4,802,236 bp.
- `protein.faa`: FASTA protein NCBI của mẫu, 4,647 bản ghi.
- `genomic.gff`: chú giải genome từ cùng archive NCBI đã dùng trong dự án.
- `assembly_data_report.jsonl`: metadata NCBI nguồn, giữ nguyên nội dung.
- `node_features.csv`: 741 node với đúng ba feature thô của graph đã lưu.
- `edges.csv`: 17,260 cạnh STRING giữa các node hiện diện, mỗi cạnh một dòng như dữ liệu nguồn. Điểm cạnh là STRING combined score.
- `graph.npz`: feature thô và adjacency đã chuẩn hóa đối xứng có self-loop, đọc bằng NumPy với `allow_pickle=False`.
- `present_accessory_genes.csv`: 2,240 cột accessory hiện diện trong ma trận gốc.
- `gene_protein_mapping.csv`: các gene hiện diện đã có ánh xạ chấp nhận vào STRING.
- `protein_length_examples.csv`: ba ví dụ yaaH, ileS, rihC.
- `metadata.json`, `manifest.json`: nguồn, cách xuất và hash kiểm chứng.

## Chiều dài protein trong mô hình lấy ở đâu?

Code đọc cột `protein_size` từ tệp `99287.protein.info.v12.0.txt.gz`, thuộc STRING v12.0 của Salmonella enterica serovar Typhimurium LT2, taxon 99287. Trường này là số axit amin, theo [tài liệu STRING](https://string-db.org/help/database/).

Gene được ánh xạ vào STRING protein ID, rồi tra chiều dài protein tham chiếu tương ứng. Vì vậy cùng một STRING ID dùng cùng chiều dài giữa các mẫu. Mô hình hiện tại **chưa dùng chiều dài allele/protein đo riêng trên từng chủng**, dù gói này có kèm FASTA protein của mẫu để thầy đối chiếu. Giá trị trong `node_features.csv` là trước chuẩn hóa. Khi huấn luyện, mô hình z-score theo mean/std của node trong train.

Ví dụ trong chính graph của mẫu: yaaH (`99287.STM0009`) dài 188 aa, ileS (`99287.STM0046`) dài 944 aa và rihC (`99287.STM0051`) dài 306 aa, đều là chiều dài tham chiếu STRING.

## Nguồn

- [NCBI assembly GCA_003737005.1](https://www.ncbi.nlm.nih.gov/datasets/genome/GCA_003737005.1/)
- [NCBI BioSample SAMN10320078](https://www.ncbi.nlm.nih.gov/biosample/SAMN10320078/)
- [Tệp protein info STRING v12.0](https://stringdb-downloads.org/download/protein.info.v12.0/99287.protein.info.v12.0.txt.gz)
- [Dữ liệu bài báo tại commit cố định](https://github.com/347251369/Antimicrobial-resistance-prediction-in-Salmonella/tree/e32c4d159772c954339731a35130d67629238d22)

Gói này minh họa một mẫu đã có trong dữ liệu. Không huấn luyện, dự đoán hoặc đánh giá mô hình mới khi xuất gói.
