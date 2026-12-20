# STRING sequence pilot

Thí nghiệm lấy ý tưởng từ báo cáo GR1: protein thực của isolate → DIAMOND → STRING → đặc trưng community → mô hình AMR.

Đọc kết quả thực chạy tại [SUMMARY_VI.md](../../results/string_pilot/SUMMARY_VI.md). Tất cả script tự tìm thư mục dự án, không dùng đường dẫn scratchpad cũ.

## Cài và chạy

Python 3.10+, `tar` có hỗ trợ RAR (macOS/libarchive), DIAMOND. Với một môi trường mới:

```bash
python3 -m venv .venv-string
.venv-string/bin/python -m pip install -r code/seqgraph_pipeline/requirements-string.txt
```

DIAMOND bản chính thức: [GitHub releases v2.2.8](https://github.com/bbuchfink/diamond/releases/tag/v2.2.8). Có thể cài bằng package manager hoặc chỉ định đường dẫn binary với `--diamond`. Máy này dùng binary macOS universal v2.2.8 trong `data/string_pilot/bin/diamond`, SHA256 của archive được ghi trong manifest.

Từ thư mục dự án:

```bash
.venv-string/bin/python code/seqgraph_pipeline/string_prepare.py --genomes 6
.venv-string/bin/python code/seqgraph_pipeline/string_evaluate.py --repeats 3 --nulls 5 --draws 2000
.venv-string/bin/python code/seqgraph_pipeline/string_report.py
.venv-string/bin/python -m unittest discover -s code/seqgraph_pipeline -p test_string_pilot.py -v
```

`string_prepare.py` tự tải và cache ma trận công khai, NCBI GFF/protein, STRING v12.0. NCBI là nguồn động dù accession assembly được cố định: muốn tái lập đúng snapshot, giữ lại cache cùng SHA256 trong `manifest.json`. Không suy ra rằng thư viện trình tự có đủ toàn bộ pangenome.

`string_evaluate.py --stats-only` chỉ tính lại kiểm định từ các dự đoán OOF đã lưu. Đầu ra mặc định sẽ ghi đè chính bản thử này; lưu một bản thư mục kết quả trước khi thay tham số để không chọn cấu hình dựa trên test. `string_report.py` tổng hợp đúng cấu hình mặc định đã thực chạy; không dùng nó như template tự động cho một thiết kế khác mà chưa sửa lời mô tả.

## Đối chứng và giới hạn

- Baseline mạnh, đối chứng cùng node không cạnh, STRING thật, 5 mạng bảo toàn degree và mạng loại cạnh chỉ có text mining.
- Feature selection và scaling chỉ trên train; threshold trên inner validation. Outer test không tham gia quyết định.
- Split lineage dùng core-SNP cluster K100, tách hoàn toàn group. Một group rất lớn, nên số group danh nghĩa không phản ánh số mẫu độc lập thực tế.
- CI/permutation dùng nguyên cụm core-SNP. Các vòng CV lặp lại không phải mẫu độc lập.
- Exact gene-name join là một giới hạn; kiểm tra presence ở isolate nguồn và ambiguity của homology được ghi rõ. Đây là representative mapping, không phải per-isolate mutation calling.
- Các nguồn và kết quả âm tính được giữ lại; pilot này không đủ để tuyên bố mọi PPI hoặc GNN không hiệu quả.
