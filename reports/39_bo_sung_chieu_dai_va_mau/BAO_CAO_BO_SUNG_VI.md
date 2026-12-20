# Bổ sung nguồn chiều dài protein và một mẫu Salmonella

## Đoạn trả lời thầy

Dạ thầy, chiều dài protein em lấy từ cột `protein_size` trong dữ liệu STRING v12.0 của Salmonella Typhimurium LT2, đơn vị là số axit amin. Sau khi ánh xạ gene sang STRING protein ID, em tra chiều dài của protein tham chiếu tương ứng. Hiện em chưa tính chiều dài riêng cho từng allele của từng chủng. Em gửi thầy mẫu PNUSAS057436, mã NCBI GCA_003737005.1, kèm FASTA genome, FASTA protein, chú giải GFF và bảng feature đầu vào để thầy xem ạ.

## Nguồn và cách đưa chiều dài vào node feature

- Cơ sở dữ liệu: STRING **v12.0**, taxon **99287**, Salmonella enterica subsp. enterica serovar Typhimurium str. LT2.
- Tệp nguồn: `99287.protein.info.v12.0.txt.gz`. Bản sao dùng trực tiếp cho GCN nằm tại `data/gr1_gcn/string_protein_info.txt.gz`.
- Khóa tra: `#string_protein_id`, tương ứng với `string_id` của bảng ánh xạ gene sang protein.
- Trường dữ liệu: `protein_size`. [Tài liệu STRING](https://string-db.org/help/database/) định nghĩa đây là chiều dài protein tính bằng axit amin.
- Code hiện tại: `code/gr1_gcn/prepare_graphs.py`, dòng 72–73 đọc bảng và lấy `protein_size` theo danh sách node. Dòng 95 ghép feature `[degree, average STRING score, reference protein length]`.
- Feature thô được z-score theo mean/std tính trên node của train trước khi huấn luyện. `node_features.csv` trong gói minh họa giữ giá trị thô để dễ đối chiếu.

Chiều dài dùng trong mô hình thuộc **protein tham chiếu STRING sau ánh xạ**. Cùng một STRING ID dùng cùng chiều dài giữa các mẫu. Vì vậy feature hiện tại chưa biểu diễn thay đổi chiều dài protein theo allele, cắt ngắn hoặc mất đoạn riêng từng chủng. Gói minh họa có kèm FASTA protein của chủng, nhưng mô hình hiện tại chưa thay giá trị tham chiếu bằng chiều dài lấy từ FASTA này.

Ví dụ trong graph của mẫu PNUSAS057436:

| Protein tham chiếu | STRING protein ID | Chiều dài (aa) |
|---|---|---:|
| yaaH | 99287.STM0009 | 188 |
| ileS | 99287.STM0046 | 944 |
| rihC | 99287.STM0051 | 306 |

## Một mẫu dữ liệu gửi thầy

| Trường | Giá trị |
|---|---|
| Chủng / strain | PNUSAS057436 |
| Loài | Salmonella enterica |
| Serotype theo bảng nguồn | Typhimurium |
| Năm theo bảng nguồn | 2018 |
| NCBI assembly | GCA_003737005.1 |
| NCBI BioSample | SAMN10320078 |
| ID trong cohort | GCA_003737005.1_PDT000397393.1 |
| Phân chia dùng để minh họa | Train AMP |
| Graph đã lưu | 741 node, 17.260 cạnh, 0 node cô lập |
| Genome FASTA | 76 contig, 4.802.236 bp |

Chọn mẫu theo thứ tự accession trong các archive chú giải gốc có sẵn thuộc train AMP, không dựa vào nhãn hay dự đoán. Mẫu này là một isolate thuộc cohort nghiên cứu. LT2 là chủng tham chiếu của mạng STRING, không phải tên của mọi isolate trong cohort.

Tệp để gửi thầy: `mau_Salmonella_PNUSAS057436.zip`. Bên trong có genome FASTA, protein FASTA, GFF, metadata NCBI, bảng feature node, cạnh STRING, graph NumPy và README giải thích cách đọc. Đây là dữ liệu công khai và các đầu vào đã có của dự án, không phải một mẫu thử nghiệm mới hoặc kết quả đánh giá mới.

## Lời thuyết trình cho hai slide bổ sung

**Slide 6 – Nguồn chiều dài protein**

Về câu hỏi chiều dài protein lấy ở đâu, em đã kiểm tra lại code. Hiện em lấy cột protein_size trong STRING v12.0 của chủng tham chiếu LT2. Sau khi ánh xạ gene sang STRING ID, em tra chiều dài tương ứng, đơn vị là số axit amin. Ví dụ trong graph của mẫu minh họa, yaaH có chiều dài tham chiếu 188 aa, ileS là 944 aa và rihC là 306 aa. Em cũng làm rõ trong báo cáo là cùng một protein ID sẽ dùng cùng chiều dài giữa các mẫu, nên feature này chưa phản ánh chiều dài allele riêng từng chủng.

**Slide 7 – Một mẫu Salmonella trong dữ liệu**

Em chọn một mẫu có thật trong cohort để thầy có thể xem trực tiếp. Mẫu mang tên PNUSAS057436, assembly GCA_003737005.1 và BioSample SAMN10320078. Theo bảng dữ liệu nguồn, mẫu thuộc serotype Typhimurium, năm 2018, và nằm trong train AMP. Graph hiện tại của mẫu có 741 node và 17.260 cạnh. Em gửi kèm FASTA genome, FASTA protein, GFF và bảng feature để thầy đối chiếu từ dữ liệu gốc sang đầu vào mô hình. Phần chiều dài trong bảng feature vẫn là chiều dài tham chiếu STRING như em vừa trình bày.

Hai slide được chèn sau slide feature của bản 38. Slide kiến trúc cũ chuyển thành slide 8, các slide sau tăng hai số.

## Nguồn

- [Tệp protein info STRING v12.0](https://stringdb-downloads.org/download/protein.info.v12.0/99287.protein.info.v12.0.txt.gz)
- [Định nghĩa protein_size của STRING](https://string-db.org/help/database/)
- [Taxon 99287 tại NCBI](https://www.ncbi.nlm.nih.gov/Taxonomy/Browser/wwwtax.cgi?id=99287&mode=Info)
- [NCBI assembly GCA_003737005.1](https://www.ncbi.nlm.nih.gov/datasets/genome/GCA_003737005.1/)
- [NCBI BioSample SAMN10320078](https://www.ncbi.nlm.nih.gov/biosample/SAMN10320078/)
- [Dữ liệu bài báo tại commit cố định](https://github.com/347251369/Antimicrobial-resistance-prediction-in-Salmonella/tree/e32c4d159772c954339731a35130d67629238d22)

Nguồn nội bộ để đối chiếu: `data/gr1_gcn/source_samples.csv`, `data/gr1_gcn/SAMN2GCA.txt`, `data/gr1_gcn/splits.json`, `results/gr1_gcn/graph_audit.csv`. Chi tiết xuất gói và kiểm chứng nằm trong `export_sample.py` và `mau_Salmonella_PNUSAS057436/manifest.json`.
