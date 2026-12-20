# Khôi phục query, chú giải catalog và readout AMR

Đợt nghiên cứu 07/11/2026 tiếp tục từ chẩn đoán gene chưa map. Kế hoạch và dữ liệu kết quả nằm trong [query_recovery_20261107](../../results/gr1_gcn/query_recovery_20261107/). Readout tuyến tính sau chú giải có [kế hoạch riêng](../../results/gr1_gcn/recovered_amr_probe_20261107/PLAN.md).

`source_lookup.py` thử 12 locus tag cố định và một preflight control qua nuccore → assembly, chỉ lấy GenBank accession/version có trong cohort và xác minh literal locus/protein FASTA. `gff.py` xử lý Parent và alias, giữ CDS-locus riêng ngay cả khi protein accession giống nhau. `recover.py` tái tạo query cũ, trích candidate query và map STRING bằng DIAMOND, giữ nguyên bản chính.

`download_catalog.py` tải snapshot NCBI 2026-10-29.1. `catalog_match.py` đối chiếu family, tách POINT/STRESS/VIRULENCE, dùng positive control và query xáo. Đây không phải executable AMRFinderPlus hoặc VFDB. `amr_probe.py` kiểm tra ba feature AMR mới bằng readout tuyến tính và đối chứng xáo, chỉ trong train gốc từng thuốc.

Raw archive, FASTA, database và hit nằm trong `data/gr1_gcn/query_recovery_20261107/`, đã được bỏ qua Git theo quy tắc vùng dữ liệu. Không chỉnh sửa dữ liệu, checkpoint hoặc kết quả GCN gốc. Script từ chối chạy đè các đợt fit/lookup đã có. Các thư mục đã chứa kết quả chỉ cần kiểm chứng lại:

```bash
env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 .venv-string/bin/python code/gr1_query_recovery/verify.py
```

Các script nguồn dữ liệu/chú giải dùng `.venv-gr1`; readout và verifier dùng `.venv-string` có scikit-learn. Không cài thêm gói. DIAMOND dùng tối đa hai luồng, readout một luồng. Test được tách theo parser, homology, catalog và phép xáo để có thể chạy đúng môi trường:

```bash
.venv-gr1/bin/python -m unittest discover -s code/gr1_query_recovery -p 'test_sources.py' -v
.venv-gr1/bin/python -m unittest discover -s code/gr1_query_recovery -p 'test_recovery.py' -v
.venv-gr1/bin/python -m unittest discover -s code/gr1_query_recovery -p 'test_catalog.py' -v
env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 .venv-string/bin/python -m unittest discover -s code/gr1_query_recovery -p 'test_amr_probe.py' -v
```

Lưu ý về receipt: `recovery_validation.json` ghi snapshot progress log trước dòng stdout cuối cùng. Verifier kiểm tra final hash của các file khoa học và ghi rõ ngoại lệ log này. `final_manifest.json` khóa các đầu ra khoa học sau khi hoàn thành báo cáo.
