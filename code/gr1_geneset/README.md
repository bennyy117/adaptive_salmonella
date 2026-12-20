# Nhánh gene-set: genome là tập hợp gene, không phải graph

Ý tưởng, cơ sở đo và quy tắc chốt nằm ở
`results/gr1_gcn/geneset_20261115/PLAN.md`, viết trước khi chạy. Kết quả và
giới hạn ở `SUMMARY_VI.md` cùng thư mục.

## Chạy lại

```bash
cd <repo>
KMP_DUPLICATE_LIB_OK=TRUE .venv-gr1/bin/python code/gr1_geneset/test_geneset.py        # 11 kiểm tra
KMP_DUPLICATE_LIB_OK=TRUE .venv-gr1/bin/python code/gr1_geneset/run_ladder.py --threads 4
KMP_DUPLICATE_LIB_OK=TRUE .venv-gr1/bin/python code/gr1_geneset/summarize_ladder.py
KMP_DUPLICATE_LIB_OK=TRUE .venv-gr1/bin/python code/gr1_geneset/verify_ladder.py       # replay NumPy
KMP_DUPLICATE_LIB_OK=TRUE .venv-gr1/bin/python code/gr1_geneset/dump_validation.py
KMP_DUPLICATE_LIB_OK=TRUE .venv-gr1/bin/python code/gr1_geneset/test_eval.py           # CHỈ CHẠY MỘT LẦN
.venv-string/bin/python code/gr1_geneset/full_matrix_baseline.py                       # mốc LR 18.125 cột
.venv-string/bin/python code/gr1_geneset/compare_to_bar.py --rung G3_wide_attn --split test
.venv-string/bin/python code/gr1_geneset/build_slides.py                               # deck 20 trang
.venv-string/bin/python code/gr1_geneset/build_one_slide.py                            # bản một trang
.venv-string/bin/python code/gr1_geneset/build_slides_easy.py                           # bản dễ hiểu 12 trang
.venv-string/bin/python code/gr1_readout/check_slides.py slides/48_kien_truc_tap_gene.pptx
.venv-string/bin/python code/gr1_readout/check_layout.py slides/48_kien_truc_tap_gene.pptx
```

`run_ladder.py --benchmark` chạy đúng một epoch, in thời gian, và **không ghi
tệp nào**; dùng nó thay cho chạy thử vài epoch, để không có checkpoint nửa vời
nào sống sót rồi lẫn vào phần đọc kết quả.

## Ba điểm dễ sai

1. **Từ vựng và embedding phải dựng chỉ trên train của đúng thuốc đó.** Split
   của 5 thuốc **khác nhau** (phân tầng riêng), nên cache được khóa bằng hash
   của chỉ số train; nạp nhầm cache sẽ ném lỗi chứ không chạy tiếp.
2. **Replay phải so logit trực tiếp**, không suy ngược từ xác suất: ở FOX xác
   suất bão hòa đúng bằng 1,0 nên `log(p/(1-p))` cho vô cực.
3. **Hàm đo phải trùng nhánh readout từng chữ số.** `test_geneset.py` khẳng
   định điều đó bằng cách nạp `code/gr1_readout/run_ladder.py` và so kết quả.

## Kết luận một dòng

Thắng lớn so với nhánh GCN (F1 test 0,6767 → 0,8543) nhưng chỉ **ngang** hồi
quy logistic trên đủ 18.125 cột, và embedding PPMI là **null**. Phần thắng đến
từ độ phủ đầu vào, không từ phần học biểu diễn.

## Deck 50: bản chi tiết về dataset và pipeline

`build_detail_deck.py` dựng `slides/50_dataset_va_pipeline_chi_tiet.pptx`, 37 trang,
tiếng Việt, đi từ mô tả từng tệp dữ liệu qua code đọc dữ liệu, code mô hình, vòng
huấn luyện, tới kết quả.

```bash
.venv-string/bin/python code/gr1_geneset/build_detail_deck.py
.venv-string/bin/python code/gr1_geneset/check_detail_deck.py
.venv-string/bin/python code/gr1_readout/check_layout.py slides/50_dataset_va_pipeline_chi_tiet.pptx
```

Ba điểm về cách nó được viết:

1. **Code trên slide trích trực tiếp từ tệp nguồn** bằng hàm `grab(path, marker, count)`,
   tìm dòng chứa `marker` rồi lấy `count` dòng. Không gõ lại, nên slide không thể lệch
   với code thật. Nếu đổi code nguồn thì dựng lại deck là xong, nhưng **phải soát lại
   các chú thích "dòng N"** ở cột phải, vì chúng đếm theo khối trích.
2. **Dòng code dài được cắt xuống dòng mà số dòng vẫn đếm theo dòng gốc** (hàm
   `soft_wrap`), nên chú thích "dòng N" luôn trỏ đúng N trong tệp nguồn.
3. **Gạch ngang**: quy tắc kiểu chữ của dự án cấm gạch ngang, nhưng code và tên allele
   thì bắt buộc có. Nên `prose()` chỉ soát văn xuôi và miễn danh sách `ALLOWED`
   (`blaCMY-2`, `aph(3'')-Ib`, ...), còn khối code giữ nguyên văn. `check_detail_deck.py`
   soát đúng theo luật đó: gạch ngang chỉ được nằm trong run chữ đơn cách.
