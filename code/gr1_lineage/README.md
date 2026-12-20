# Nhánh giai đoạn 2: đánh giá theo dòng phát sinh loài

Kế hoạch chốt trước ở `results/gr1_gcn/lineage_20261116/PLAN.md`, gồm mười bổ sung
A1 tới A7 và A9 tới A16, mỗi bổ sung viết trước lượt chạy tương ứng, cộng ghi chú
A8 và audit A13. Kết quả và giới hạn ở `SUMMARY_VI.md` cùng thư mục.

Câu hỏi: bao nhiêu phần của kết quả đã công bố còn lại khi tập kiểm thử thuộc một
dòng phát sinh loài mà mô hình chưa từng thấy.

## Chạy lại

Thứ tự quan trọng: `folds.py` phải chạy trước, mọi thứ khác đọc `folds.csv`.

```bash
cd <repo>
.venv-string/bin/python code/gr1_lineage/folds.py            # phân fold, không mô hình
.venv-string/bin/python code/gr1_lineage/diagnostics.py      # cấu trúc cohort

# lượt chính, khoảng 18 phút mỗi lược đồ cặp
KMP_DUPLICATE_LIB_OK=TRUE .venv-gr1/bin/python code/gr1_lineage/run_cv.py --schemes L150 R150 --threads 4
.venv-string/bin/python code/gr1_lineage/run_linear.py --schemes L150 R150

# lượt sửa theo bổ sung A1, đây mới là lượt dùng để kết luận về kiến trúc
KMP_DUPLICATE_LIB_OK=TRUE .venv-gr1/bin/python code/gr1_lineage/run_cv.py --schemes L150v --threads 4
.venv-string/bin/python code/gr1_lineage/run_linear.py --schemes L150v

# kiểm tra độ bền ở mức phân cụm mịn hơn
KMP_DUPLICATE_LIB_OK=TRUE .venv-gr1/bin/python code/gr1_lineage/run_cv.py --schemes L300 R300 --threads 4
.venv-string/bin/python code/gr1_lineage/run_linear.py --schemes L300 R300

.venv-string/bin/python code/gr1_lineage/summarize.py --schemes L150v R150
.venv-string/bin/python code/gr1_lineage/summarize.py --schemes L150 R150
.venv-string/bin/python code/gr1_lineage/summarize.py --schemes L300 R300

# diễn giải
.venv-string/bin/python code/gr1_lineage/interpret.py linear
.venv-string/bin/python code/gr1_lineage/interpret.py determinants
.venv-string/bin/python code/gr1_lineage/interpret.py cassette
.venv-string/bin/python code/gr1_lineage/interpret.py rule
KMP_DUPLICATE_LIB_OK=TRUE .venv-gr1/bin/python code/gr1_lineage/interpret.py attention

# kiểm giả thuyết cơ chế trên 8 serovar khác, chốt trước ở PREREGISTRATION_external.md
.venv-string/bin/python code/gr1_lineage/external_check.py

# cần bao nhiêu cột gene, bổ sung A2
.venv-string/bin/python code/gr1_lineage/parsimony.py --schemes L150v R150

# chọn k mà không được nhìn fold giữ lại, bổ sung A4. Đây mới là con số dùng được
.venv-string/bin/python code/gr1_lineage/nested_k.py --schemes L150v R150

# định danh cột vô danh bằng đồng hành với allele có tên, bổ sung A3 và A5
.venv-string/bin/python code/gr1_lineage/annotate.py

# gộp cột Roary của cùng một gene, bổ sung A6. Khoảng 40 phút, nhúng PPMI có cache
.venv-string/bin/python code/gr1_lineage/merge_columns.py --schemes L150v R150

# vì sao cách gộp không cần chú giải thất bại. Không có mô hình, chỉ đếm cụm
.venv-string/bin/python code/gr1_lineage/merge_diagnose.py

# panel 71 allele so với 18.125 cột pangenome, bổ sung A7. Khoảng 4 phút
.venv-string/bin/python code/gr1_lineage/run_panel.py --schemes L150v R150

# đối chiếu bảng S3 của bài báo gốc, ghi chú A8. Vài giây, không mô hình
.venv-string/bin/python code/gr1_lineage/annotate_paper.py

# cho pangenome cơ hội công bằng nhất, bổ sung A9. Khoảng 25 phút
.venv-string/bin/python code/gr1_lineage/run_fair.py --schemes L150v R150

# giải phẫu lỗi của panel, bổ sung A10. Phần C sàng lọc Fisher, khoảng 5 phút;
# chạy --parts A B D nếu chỉ cần phần nhanh
.venv-string/bin/python code/gr1_lineage/panel_errors.py

# chỉnh ngưỡng và hiệu chuẩn, bổ sung A11. Khoảng 3 phút
.venv-string/bin/python code/gr1_lineage/run_operating.py --schemes L150v R150

# kiến trúc so trực tiếp với panel, bổ sung A12. Vài giây, không khớp lại mô hình
.venv-string/bin/python code/gr1_lineage/arch_vs_panel.py

# audit hai hàm average precision, A13. Khoảng 2 phút
.venv-string/bin/python code/gr1_lineage/audit_ap.py

# panel với mô hình phi tuyến, bổ sung A14. Khoảng 10 phút
.venv-string/bin/python code/gr1_lineage/run_nonlinear.py --schemes L150v R150

# cấp panel LÀM ĐẦU VÀO cho kiến trúc tập gene, bổ sung A15. Cần torch.
# Khoảng 8 phút cho 5 bậc trên L150v, rồi phần so sánh chạy dưới .venv-string
KMP_DUPLICATE_LIB_OK=TRUE .venv-gr1/bin/python code/gr1_lineage/run_cv_panel.py --schemes L150v --threads 4
.venv-string/bin/python code/gr1_lineage/panelarch_compare.py

# độ bền của kết luận panel ở mức phân cụm và hạt giống khác, bổ sung A16.
# Mặc định của --inner-seed vẫn là 42, nên mọi con số của A7 tái lập y nguyên
.venv-string/bin/python code/gr1_lineage/run_panel.py --schemes L300 R300
.venv-string/bin/python code/gr1_lineage/run_panel.py --schemes L150v R150 --inner-seed 7

# 143 kiểm tra
KMP_DUPLICATE_LIB_OK=TRUE .venv-gr1/bin/python code/gr1_lineage/test_lineage.py
```

## Vì sao hai môi trường

Bản đã công bố chạy trên **torch 2.5.1**, tức `.venv-gr1`. Giai đoạn 2 giữ đúng
môi trường đó cho mọi mô hình torch, để không lẫn chênh lệch phiên bản vào chênh
lệch do thiết kế. `.venv-gr1` không có scikit-learn và scipy, nên phần hồi quy
logistic, thống kê và tổng hợp chạy trên `.venv-string`, như giai đoạn 1.

`/opt/anaconda3` có đủ cả hai nhưng là torch 2.8.0 với numpy 1.26, **không dùng**.

## Bốn điểm dễ sai

1. **`cluster_K20` không dùng được.** Kế hoạch gốc chỉ định mức đó, nhưng cụm lớn
   nhất chứa 96,9% cohort. Mức dùng được là `cluster_K150`. Sai lệch này đã ghi
   trong `PLAN.md` mục 1 trước khi chạy, đừng trình bày K150 như thể là thiết kế
   ban đầu.

2. **`L150` và `L150v` khác nhau ở validation bên trong, và khác biệt đó rất
   lớn.** Vì ca kháng tập trung vào vài dòng, giữ trọn cụm ra làm validation lấy
   mất phần lớn ca dương khỏi tập huấn luyện. Cùng một mô hình tuyến tính chênh
   0,0183 so với 0,1911. **Mọi kết luận về kiến trúc phải dựa trên `L150v`.**

3. **Gộp dự đoán rồi mới tính chỉ số**, không tính từng fold rồi lấy trung bình.
   Các fold chênh nhau hơn hai lần rưỡi về kích thước và nhiều hơn thế về số ca
   dương.

4. **Hàm đo phải trùng giai đoạn 1 từng chữ số.** `metrics.py` là bản sao nguyên
   văn của `code/gr1_geneset/geneset_model.py`, và `test_lineage.py` khẳng định
   điều đó bằng cách nạp cả hai dưới `.venv-gr1` rồi so trên 50 bộ dữ liệu ngẫu
   nhiên có ép giá trị trùng nhau. Bản sao tồn tại vì bản gốc cần torch, còn phần
   tổng hợp chạy dưới `.venv-string`.

Thêm một điểm về `compare_to_bar.py` của giai đoạn 1: hai cột đếm McNemar ở đó bị
hoán vị, đã sửa ngày 16/11, xem
`results/gr1_gcn/geneset_20261115/CORRECTION_20261116.md`. Trong `metrics.py`,
`mcnemar_exact` trả về hai số đếm **theo tên** chứ không theo vị trí, để lỗi cùng
loại không tái diễn.

## Một bẫy nữa của shell

`--schemes` nhận nhiều đối số. Trong zsh, `--schemes $s` với `s="L150v R150"`
**không** tách thành hai đối số, nên nó truyền vào một chuỗi vô nghĩa. Viết
`--schemes ${=s}` hoặc liệt kê thẳng. `summarize.py` nay báo lỗi rõ ràng thay vì
ghi ra tệp rỗng khi gặp trường hợp này.

Và lưu ý `parsimony.py` ghi đè `parsimony_curve.csv` mỗi lần chạy, nên chạy với
`--ks` rút gọn sẽ làm mất đường cong đầy đủ. Chạy lại đủ `--schemes L150v R150`
nếu lỡ.

## Điểm dễ sai thứ năm, và nó đã xảy ra

**Đường cong của `parsimony.py` không phải một kết quả, nó là một bảng chẩn
đoán.** `k = 500` đọc ra từ chính bảng đó cho +0,0263 AP, nhưng khi `nested_k.py`
buộc chọn `k` bằng một phép chia thứ hai bên trong train trong thì chênh về
**−0,0092**, và không thuốc nào có khoảng tin cậy loại trừ 0 theo chiều có lợi.
Khi trình bày, **dùng con số của `nested_k.py`**, và chỉ dùng `parsimony_curve.csv`
để nói AXO với FOX là bài toán một cơ chế.

Lý do nằm ở `nested_k_choices.csv`: tập chọn-val chỉ khoảng 128 bộ gen, nên `k`
chọn ra nhảy từ 5 tới đủ cột giữa các lượt của cùng một thuốc.

## Một chuyện nữa về `annotate.py`

Nó chạy hai bổ sung. A3 đòi khớp **hai chiều** giữa cột Roary và allele có tên,
và **đối chứng của nó thất bại**: cột `floR` nằm trọn trong allele `floR` nhưng
chỉ phủ 41% allele đó, vì Roary xé một gene thu nhận thành 106 cột. A5 sửa thành
**chiều chứa** một phía. Tệp hiện tại là bản A5; phần A3 còn trong lịch sử của
`PLAN.md` để thấy quy tắc chốt trước đã chặn đúng chỗ.

Phép đo này định vị **nguyên tố**, không định danh **gene**. Đừng viết "cột này
là blaCMY-2"; viết "cột này đánh dấu đúng những bộ gen mang blaCMY-2".

## Điểm dễ sai thứ sáu, về `merge_columns.py` và `run_panel.py`

**Mức trần của A6 không phải một phương pháp.** `F3_raw_plus_oracle` gộp cột bằng
bảng allele có tên, tức bằng một chú giải kiểu gen từ bên ngoài ma trận. Nó trả
lời câu "nếu Roary không xé gene thì được thêm bao nhiêu" (đáp: +0,0053 AP) và
**không** trả lời câu "nên dùng mô hình nào". Cách gộp dùng được thật, tức
`F2_raw_plus_merged` với phân cụm PPMI, lấy lại **0,0000**. Khi trình bày, luôn
báo hai con số cùng nhau; báo một mình +0,0053 là nói sai.

**Quy tắc 30 của A7 bắt buộc đi kèm mọi con số của panel.** `determ_allele.csv`
là bản giải mã cột `Resistance Determinants` của **chính bảng mẫu NARMS** đi kèm
bộ dữ liệu (`data/gr1_gcn/source_samples.csv`), không phải một pipeline trình tự
do dự án tự chạy; `test_lineage.py` dựng lại nó từng ô để khẳng định. Nó **không
suy ra được** từ ma trận Roary. Nên
"panel 71 cột hơn 18.125 cột 0,0500 AP" là một kết luận về **đầu vào**, không
phải "mô hình đơn giản thắng mô hình phức tạp trên cùng dữ liệu". Viết sai chỗ
này là overclaim nặng nhất có thể mắc với kết quả đó.

## Điểm dễ sai thứ bảy, về `run_fair.py`

**`S2_both_tuned` phải so với `S3_panel_tuned`, không bao giờ so với `S0_panel`.**
Hai mô hình đó khác nhau ở hai thứ cùng lúc, là có thêm cột thô hay không và `C`
được chọn hay cố định. So sai cặp thì hiệu ứng của việc đổi `C` bị đếm thành hiệu
ứng của việc thêm cột. Đây là quy tắc 35 của A9, và `test_lineage.py` khẳng định
bảng kết quả đúng là ba cặp đã chốt.

Và khi trình bày A9, **phải kèm phần `R150`**. Trên lược đồ ngẫu nhiên thì
pangenome có thêm được một chút (xếp tầng +0,0046, AMP và AXO loại trừ 0), còn
trên lược đồ theo dòng thì không. Đó không phải mâu thuẫn, đó là nội dung: phần
pangenome thêm được là **dòng**, không phải cơ chế.

## Điểm dễ sai thứ tám, về bảng per-fold của `panel_errors.py`

**Bảng per-fold là bảng chẩn đoán, không phải kết quả, và nó minh hoạ đúng cái bẫy
số 3 ở trên.** AP của một fold bị tỉ lệ dương của fold đó chi phối: fold 0 và 1 có
11 đến 20 ca dương trên 272 đến 411 bộ gen và AP 0,63 đến 0,73, còn fold 2 và 3 có
51 đến 77 ca dương trên khoảng 161 bộ gen và AP 0,94 đến 1,00. **Đừng so AP của
hai fold với nhau**, và đừng gộp bỏ một fold rồi báo con số, vì bỏ fold 3 ra thì AP
của AMP xuống 0,9193 chứ không lên.

Bảng đó tồn tại vì một lý do cụ thể: nó **bác bỏ** cách đọc hiển nhiên của
`panel_error_lineage.csv`. Ca bỏ sót AMP tập trung ở fold giữ 66 trong 73 bộ gen
mang `blaCARB-2`, nhưng fold đó vẫn có AP 0,9945, nên mô hình xếp hạng đúng và chỉ
đặt xác suất dưới 0,50. Đó là chuyện **ngưỡng**, không phải chuyện không học được
determinant. `test_lineage.py` có một kiểm tra khẳng định AP của fold đó còn trên
0,95, để nếu con số đổi thì câu văn trong `SUMMARY_VI.md` mục 7j phải viết lại.

## Điểm dễ sai thứ chín, về `run_operating.py` và quy tắc 44

**Hạ ngưỡng xuống tỉ lệ dương của train bắt thêm 42 ca kháng thật, và nó vẫn
không phải cải thiện.** Nó kéo ca báo nhầm từ 10 lên **147** và làm F1 giảm ở 3
thuốc. Quy tắc 43 của A11 chốt trước đúng để chặn cái bẫy đó. Đừng báo riêng con
số TP mà không báo kèm số báo nhầm.

**Và quy tắc 44 của A11 là một quy tắc viết dở, cố ý giữ lại trong hồ sơ.** Nó đòi
AUROC không đổi khi hiệu chuẩn, nhưng (a) mỗi fold có bộ hiệu chuẩn riêng nên AUROC
**gộp** đổi được, và (b) hồi quy đẳng hướng đơn điệu mà **không ngặt**, nó dồn
trung vị 20 giá trị điểm xuống 4 nên AUROC đổi ngay cả **trong** một fold. Bằng
chứng code đúng: AUROC trong fold của Platt trùng khít ở **25 trên 25** ô. Khi đọc
`operating_pooled.csv`, **đừng** so AUROC của `C3`/`C4` với `C0`; so AUROC trong
từng fold ở `operating_rule44_diagnosis.csv`.

## Điểm dễ sai thứ mười, và nó là điểm dễ sai quan trọng nhất của tệp này

**`metrics.py` có hai hàm tính average precision, và chúng không trùng nhau.**
`curve_metrics` sắp bằng `np.argsort(-p)`, **không ổn định**, và nó dựng mọi bảng
`*_pooled.csv`. `average_precision` sắp bằng `kind="mergesort"`, **ổn định**, và nó
dựng mọi cột `delta_ap`. Vì AP phụ thuộc thứ tự những điểm **bằng nhau**, cả hai
đều phụ thuộc **thứ tự dòng của tệp dữ liệu vào**: cùng một bộ dự đoán, 200 thứ tự
dòng khác nhau cho AP từ 0,7418 tới 0,7605 ở ô `R150/AMP/LINEAGE_ONLY`.

Phạm vi đã đo trên 442 ô: **mọi mô hình có điểm gần liên tục an toàn tới 0,005**,
nên không kết luận chính nào đổi. Chỉ ba họ bị: `LINEAGE_ONLY`, `P3_rule` của A7
(**2** giá trị điểm, lệch tới **0,1923**), và `C4_isotonic` của A11.

**Ba việc phải làm từ nay.** Một, khi báo AP của một mô hình sinh ra ít giá trị
điểm phân biệt, dùng `average_precision_tie_aware` hoặc ghi kèm khoảng lệch. Hai,
khi so AP hai mô hình, dùng **cùng một hàm cho cả hai phía**; chính lỗi này lật ra
chuyện trên. Ba, **đừng báo AP cho một mô hình nhị phân**, hãy báo precision,
recall và F1. Chi tiết: `results/gr1_gcn/AUDIT_AP_20261117.md`.

Hai hàm cũ **cố ý không sửa**, để mọi con số đã công bố còn so được với nhau.

## Điểm dễ sai thứ mười một, về `run_nonlinear.py`

**Siêu tham số ở đó là mặc định của thư viện, cố ý không dò, và đó là một giới hạn
chứ không phải điểm mạnh.** Lý do chọn vậy đã viết trong kế hoạch A14 trước khi
chạy: bốn lần trước trong dự án này (A2 với A4, A6, A9, A11) việc dò siêu tham số
trên một tập chọn khoảng 110 bộ gen đều thất bại hoặc tự bác bỏ.

Và **đừng đọc A14 như một phép đo về kiến trúc tập gene.** Quy tắc 55 cấm điều đó.
A14 chỉ nói panel không có tương tác nào mà một mô hình phi tuyến mặc định tìm
thấy; câu hỏi "cấp panel làm đầu vào cho kiến trúc thì sao" vẫn **chưa ai trả
lời**.

## Điểm dễ sai thứ mười hai, về `run_cv_panel.py`

**Cột mốc `no_determinant` là bắt buộc về kỹ thuật, không phải một lựa chọn thiết
kế.** `pool` của `GeneSetModel` là softmax hoặc trung bình trên thành viên của
tập; cả hai cho `NaN` trên tập rỗng, và 919 trong 1.167 bộ gen không mang allele
nào. Và cột mốc phải tính **theo từng fold**, nghĩa là "không mang gì trong từ vựng
của fold này": một cột mốc toàn cục vẫn để lại tập rỗng cho bộ gen mang một allele
mà fold đó loại khỏi từ vựng. Phép canh trong `prepare_fold` bắt đúng chuyện này,
**đừng gỡ nó**.

Và khi đọc A15, **đừng đọc riêng cột số ca kháng bắt được.** Kiến trúc bắt 546 ca
so với 529 của hồi quy logistic, nhưng ca báo nhầm đi từ **10 lên 31**. Đó là điểm
làm việc lỏng hơn, không phải phát hiện tốt hơn, đúng cái bẫy mà quy tắc 43 của
A11 được viết ra để chặn.

## Kết luận một dòng

Phép chia ngẫu nhiên trên cohort này rò rỉ nặng (mô hình chỉ biết dòng đạt AP
0,5690), nhưng các mô hình dựa trên gene không sống nhờ phần rò rỉ đó (mất
0,018 đến 0,042 AP khi đổi sang chia theo dòng). Kiến trúc tập gene vẫn không
vượt mốc tuyến tính; cắt bớt cột cũng không khi `k` phải chọn mà không được nhìn
fold giữ lại (−0,0092 AP); và gộp cột cũng không, mức trần chỉ +0,0053 AP còn
cách gộp không cần chú giải được 0,0000. Phần đáng giá nhất không đến từ mô hình:
đọc trọng số tuyến tính ra một nguyên tố nằm trọn trong tập bộ gen mang
`blaCMY-2`, bảng S3 của chính bài báo gốc chú giải hai cột của nguyên tố đó là
CMY-2 và transposase ISEc9 vận chuyển nó, và chính determinant đó dự đoán kháng
cefoxitin trên 8 serovar khác với precision và recall đều 0,989. Và kết luận bao
trùm tất cả: **một panel 71 allele có tên hơn cả 18.125 cột pangenome 0,0500 AP
dưới phép chia theo dòng, còn nhồi pangenome vào panel thì xấu đi 0,0400**, và kết
luận đó chịu được ba phép tấn công có chủ đích của A9 (xếp tầng −0,0155, nối cột
với `C` được chọn −0,0576, panel cộng top-`k` −0,0037). Phần duy nhất pangenome
thêm được vào panel chỉ hiện ra dưới phép chia ngẫu nhiên, tức nó là **dòng**,
không phải cơ chế. Lỗi còn lại của panel đã mổ ra (77 bỏ sót, 10 báo nhầm; 26 bộ gen sai không mang
allele nào; sàng lọc Fisher trên hơn 6.000 cột cho 0 hit) và **không chữa được
bằng ngưỡng hay hiệu chuẩn**, cả bốn dụng cụ của A11 đều trượt. Và câu khó nhất đã hỏi: kiến trúc tập gene so **trực tiếp** với panel thì kém
**0,0799 AP**, 4 trong 5 thuốc có khoảng tin cậy loại trừ 0, panel bắt thêm 75 ca
kháng thật. Và panel cũng không có tương tác nào để một mô hình phi tuyến khai thác (thêm mọi
tích đôi −0,0011, rừng ngẫu nhiên −0,0003, boosting −0,0083). Khoảng cách panel so với pangenome **bền ở cả sáu ô điều kiện** (A16), và ở mức
phân cụm mịn hơn `L300` nó còn **nở ra tới +0,0866**, vì panel gần như miễn nhiễm
với phép chia theo dòng (thiệt hại −0,0036 ở K150, +0,0006 ở K300) còn pangenome
trả giá gần gấp đôi (+0,0211 lên +0,0426). Và khi cấp đúng panel đó **làm đầu vào**
cho kiến trúc thì nó **vẫn không thắng**:
hồi quy logistic đứng đầu cả sáu dòng (AP trung bình 0,9445 so với 0,9269), khoảng
0,0069 của thiếu hụt chỉ là chuyện bộ tối ưu, và **ablation hoán vị nhúng còn nhúc
nhích lên trên bản thật**. Nên giá trị nằm ở phát hiện determinant, không nằm ở
biểu diễn pangenome cũng không nằm ở kiến trúc, và **chọn đầu vào quan trọng hơn
chọn kiến trúc** trên cohort này. Panel đó, xin nhớ, **đi kèm sẵn** bộ dữ liệu: nó là cột
`Resistance Determinants` của bảng mẫu NARMS mà bài báo gốc cũng dùng.
