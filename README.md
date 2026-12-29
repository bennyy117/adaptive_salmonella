> ## Đọc cái này trước, cập nhật 29/12/2026
>
> Dự án hiện có **ba bản thảo** (toàn bộ số liệu của Bản thảo 1–2 được giữ nguyên bất biến):
>
> | | nơi đọc |
> |---|---|
> | **Bản thảo 3 (Mới nhất — Chuẩn nộp Q1)**, `UniMIC-ESM2`: dự báo MIC không danh mục ánh xạ gene–thuốc xuyên **5 chi, 3 bộ vi khuẩn (`26.780` MIC mù)** | [README_UNIMIC.md](README_UNIMIC.md) · `results/ban_thao_3_unimic/` (`MANUSCRIPT_3_UNIMIC_Q1.docx`, `SUPPLEMENTARY_INFO_UNIMIC_Q1.docx`, 7 hình 300 DPI, 8 bảng) |
> | **Bản thảo 2**, dự đoán MIC có bảo đảm không phân phối | `results/ban_thao_2_mic/` |
> | **Bản thảo 1**, GCN GR1 và giải phẫu phần dư | `results/ban_thao_q1/` |
>
> Kiểm toán tự động toàn bộ Bản thảo 3 (**104/104 phép kiểm, 12/12 bộ kiểm chứng độc lập xanh, 10 đợt chốt trước `HAV–HBE` / 96 phép thử**): `python code/gr1_mic/soat_ban_thao_3.py`.
> Sổ cái Bản thảo 2 giữ nguyên: `results/du_doan_tat_ca.csv` (**993 phép thử thật, 311 sai**; `code/gr1_mic/soat_ban_thao_2.py` **218/218**).

# GCN GR1 trên dữ liệu Salmonella

Hướng hiện tại của dự án là **áp dụng kiến trúc GCN trong báo cáo GR1 lên dữ liệu gốc của bài báo Salmonella**: 1.167 genome, 5 file nhãn của AMP, AUG, AXO, CHL, FOX. Các hướng adaptive fusion, cross-serovar và structural trước đây đã dừng theo phạm vi được chọn lại; không dùng dữ liệu hay dự đoán của các hướng đó làm đầu vào mô hình GR1.

Đã hoàn thành **5 mô hình phân loại và 5 mô hình hồi quy MIC**, mỗi mô hình 200 epoch. Ngày 25/10/2026 đã chạy lại suy luận từ cả 10 checkpoint: đủ 234 mẫu test mỗi lượt, khớp dự đoán và metrics đã lưu.

## Đọc từ đâu

| Tệp | Nội dung |
| --- | --- |
| [Kết quả GR1](results/gr1_gcn/SUMMARY_VI.md) | Kiến trúc, bảng phân loại và hồi quy, giới hạn |
| [Kiểm chứng và baseline](results/gr1_gcn/AUDIT_VI.md) | Replay checkpoint, baseline lấy từ train, trùng graph |
| [Chẩn đoán sau huấn luyện](results/gr1_gcn/diagnostics/DIAGNOSIS_VI.md) | Loss, xác suất train/validation, độ phủ theo genome và lỗi do trùng graph |
| [Đối chứng RNG](results/gr1_gcn/seed_pilot/README.md) | AMP seed 7, giữ cấu hình gốc, chỉ đánh giá train/validation |
| [Chẩn đoán thông tin đầu vào](results/gr1_gcn/input_probe_20261107/SUMMARY_VI.md) | Ngày 07/11/2026: readout theo nhóm graph trên train, tách gene thiếu query và gene chưa map |
| [Khôi phục protein đại diện](results/gr1_gcn/query_recovery_20261107/SUMMARY_VI.md) | Truy nguồn locus tag, thêm query và mapping ứng viên, đối chiếu catalog AMR và giữ kết quả readout âm |
| [Catalog toàn bộ protein đại diện](results/gr1_gcn/full_catalog_20261107/SUMMARY_VI.md) | 3.183 query, 8 family AMR; tổng hợp cluster theo family và đối chứng readout trên cùng folds train |
| [Cập nhật catalog và AMP](results/gr1_gcn/RESEARCH_UPDATE_20261107.md) | Catalog toàn bộ query và GCN AMP với loss cân bằng lớp, 200 epoch, chỉ đánh giá train/validation |
| [Đối chứng loss GCN AMP](results/gr1_gcn/loss_pilot/AMP_posweight_seed42/SUMMARY_VI.md) | Giữ graph/kiến trúc/seed42; thay pos_weight, giữ chọn checkpoint bằng unweighted validation BCE |
| [Đối chứng loss và ngưỡng AMP/AUG](results/gr1_gcn/loss_followup_20261107/SUMMARY_VI.md) | Thêm AUG 200 epoch; so weighted với native hạ ngưỡng theo tỷ lệ lớp train; chỉ train/validation |
| [AMP hai seed, ba quy tắc quyết định](results/gr1_gcn/loss_seed_recheck_20261107/SUMMARY_VI.md) | Weighted seed7 đủ200 epoch; F1 0,6471, thấp hơn native hạ ngưỡng 0,7059; giữ cả hai seed |
| [Audit validation trùng graph train](results/gr1_gcn/validation_graph_audit_20261107/SUMMARY_VI.md) | 17 mẫu trùng membership,100 không trùng mỗi thuốc; lookup chỉ từ train và36 trường hợp metrics |
| [Pilot thêm identity protein, 08/11](results/gr1_gcn/identity_pilot_20261108/SUMMARY_VI.md) | GCN 3 feature + embedding ID16, 200 epoch; đối chiếu native và LR presence cùng split AMP |
| [LR presence trên cùng split AMP](results/gr1_gcn/identity_presence_control_20261108/SUMMARY_VI.md) | LR unweighted C=1, không chọn theo validation; replay coefficient và hai threshold cố định |
| [Nghiên cứu embedding và VME/ME, 10/11](reports/43_embedding_mic_20261110/NGHIEN_CUU_TIEP_VI.md) | Phân biệt DNA/protein/text và SMILES/2D/3D; Table 2 mở rộng, kiểm toán 486 bản ghi metric đã lưu; chưa chạy embedding mới |
| [Đối chiếu nhãn S/I/R và MIC, 10/11](reports/44_label_audit_20261110/NGHIEN_CUU_TIEP_VI.md) | 5.835 nhãn khớp 0=S, 1=I/R; AUG bỏ sót 15/15 R test; AXO có 28 dự đoán MIC không dương; bảng VME/ME theo quy ước R/S |
| [Đối chiếu S/I/R toàn bộ metric, 10/11](reports/45_all_cases_sir_20261110/NGHIEN_CUU_TIEP_VI.md) | 406 dòng nhãn thật khớp dự đoán, 80 đối chứng xáo nhãn; weighted AUG validation tăng F1 nhờ I nhưng vẫn bỏ sót 7/7 R; giới hạn embedding tham chiếu trên cùng graph |
| [S/I/R theo split và VME/ME nhánh MIC, 15/11](reports/46_sir_readout_20261114/NGHIEN_CUU_TIEP_VI.md) | Nhãn S/I/R dựng lại độc lập khớp báo cáo 44; cận lỗi trùng membership bằng 0 trên validation nên không giải thích được lỗi mô hình; bảng VME/ME đầu tiên cho hồi quy MIC qua breakpoint CDC/NARMS |
| [Sửa toán tử readout, 15/11](results/gr1_gcn/readout_20261114/SUMMARY_VI.md) | Đo hệ số co của mean pooling và trần xác suất của head, dẫn giải, rồi sửa: test F1 trung bình 0,0942→0,6767; bỏ hết cạnh gần như không đổi kết quả |
| [Kế hoạch và dẫn giải readout](results/gr1_gcn/readout_20261114/PLAN.md) | Kế hoạch chốt trước khi chạy, ba thay đổi công thức kèm chứng minh; bản LaTeX ở [derivation.tex](results/gr1_gcn/readout_20261114/derivation.tex) |
| [Lọc graph protein và độ phủ đầu vào, 15/11](results/gr1_gcn/graphfilter_20261115/SUMMARY_VI.md) | 32 toán tử lọc, CV lồng nhau cho ΔAP −0,0020 (0/5 có ý nghĩa), 50 lần hoán vị cạnh đều tốt hơn graph thật (p=1,0); dùng đủ 18.125 cột hơn 810 protein đã map 0,079–0,263 AP, Holm 5/5; tách phần thiếu do kiến trúc 0,0567 so với do độ phủ 0,1850 |
| [Kiến trúc tập gene, 15/11](results/gr1_gcn/geneset_20261115/SUMMARY_VI.md) | Biểu diễn genome bằng tập gene trên 4.000 cột accessory thay cho graph protein: F1 test 0,6767→0,8543, recall 0,6619→0,8363, VME 0,338→0,164, accuracy 0,9709 trên thang của bài báo gốc; nhưng chỉ **ngang** hồi quy logistic 18.125 cột (ΔAP +0,0045, McNemar p≥0,5) và embedding PPMI là null |
| [Code và cách chạy](code/gr1_gcn/README.md) | Chuẩn bị graph, cấu hình, huấn luyện và kiểm tra |
| [Gói trình bày](submission_gr1/README.md) | Slide, báo cáo ngắn và demo phân loại AMP 12 mẫu |
| [README hướng cũ](archive/README_adaptive_fusion_legacy.md) | Lưu nguyên mô tả adaptive fusion trước khi chuyển phạm vi |

## Dữ liệu và graph

Nguồn là repository bài báo Salmonella tại commit cố định `e32c4d159772c954339731a35130d67629238d22`; thông tin nguồn và SHA256 ở [manifest](results/gr1_gcn/manifest.json). Nhãn 0/1 giữ đúng file tác giả, không tái mã hóa S/I/R. [Đối chiếu AST nguồn](reports/44_label_audit_20261110/NGHIEN_CUU_TIEP_VI.md) xác nhận 0=S, 1=I/R; AMP và AXO không có I trong cohort này. Các trường cũ tên `n_R` nhưng tính bằng tổng nhãn 1 là n(I+R) ở AUG, CHL, FOX. Hồi quy dùng các giá trị MIC dạng số trong bảng nguồn.

Mỗi genome là một graph protein độc lập. Từ 18.125 cột accessory, hiện có **812 gene ánh xạ vào 810 protein STRING Salmonella LT2 v12.0**, tương đương khoảng 4,5% cột gốc. Sequence mapping đã có được dùng lại làm chú giải cho gene của cohort nguồn; không lấy đặc trưng hay dự đoán từ mô hình cũ. Mỗi graph là subgraph theo các protein hiện diện trong genome; giữ node cô lập. Ba đặc trưng node:

1. Degree trong graph của genome đó.
2. Điểm STRING combined score trung bình của các cạnh kề.
3. Chiều dài protein từ STRING.

4,5% dùng mẫu số là tất cả cột pangenome. Nếu chỉ tính gene hiện diện trong từng genome, tỷ lệ có mapping có median **33,2%** (26,1%–38,6%). Đây là tỷ lệ gene, không phải tỷ lệ tín hiệu dự đoán được giữ lại.

GCN dùng adjacency không trọng số, thêm self-loop và chuẩn hóa đối xứng. Combined score được dùng trong đặc trưng node. Các graph trong batch không có cạnh nối với nhau.

**Bước lọc AMR/VFDB của GR1 chưa được tái lập đầy đủ.** Đây là chuyển kiến trúc sang Salmonella với đầu vào đã điều chỉnh, chưa phải tái lập toàn bộ pipeline hoặc kết quả Klebsiella/Meropenem trong báo cáo GR1.

## Kiến trúc và cấu hình cố định

```text
GCN 3→128 → ReLU → GCN 128→128 → ReLU
→ Global Mean Pooling
→ Linear 128→64 → ReLU → Dropout 0.3 → Linear 64→1
```

Adam lr=0,001; batch 32; 200 epoch; seed 42. Chia stratified riêng từng thuốc thành train/validation/test **816/117/234** mẫu. Mean/std của node chỉ tính trên train. Checkpoint chọn theo validation loss thấp nhất.

Phân loại dùng BCEWithLogitsLoss, sigmoid khi dự đoán, ngưỡng 0,5. Hồi quy dùng mô hình riêng với cùng backbone, MSE và MIC chuẩn hóa theo train; đổi về mg/L khi đánh giá. Không thay ngưỡng hay chọn cấu hình theo điểm test.

## Kết quả hiện tại

| Thuốc | Accuracy phân loại | Accuracy baseline đa số | Recall | F1 | AUROC | RMSE MIC (mg/L) | R² MIC |
| --- | --- | --- | --- | --- | --- | --- | --- |
| AMP | 0,8547 | 0,8291 | 0,2250 | 0,3462 | 0,7891 | 9,4371 | 0,3412 |
| AUG | 0,8803 | 0,8803 | 0,0714 | 0,1250 | 0,8346 | 6,3052 | 0,3986 |
| AXO | 0,9402 | 0,9402 | 0,0000 | 0,0000 | 0,6692 | 3,9566 | 0,2307 |
| CHL | 0,8932 | 0,8932 | 0,0000 | 0,0000 | 0,8478 | 6,0922 | 0,3852 |
| FOX | 0,9402 | 0,9402 | 0,0000 | 0,0000 | 0,6494 | 5,6798 | 0,2814 |

Baseline đa số chọn nhãn từ train rồi đánh giá trên cùng test. **AXO, CHL, FOX dự đoán toàn nhãn 0**; accuracy cao của chúng bằng baseline. AMP chỉ phát hiện 9/40 mẫu nhãn 1, AUG phát hiện 2/28.

Hồi quy có RMSE thấp hơn baseline dự đoán mean MIC train ở cả 5 thuốc; nhưng chỉ AMP có MAE thấp hơn baseline median MIC train. R² dương không có nghĩa là mô hình tốt hơn mọi baseline cho mọi hàm sai số. Các bảng đối chứng đầy đủ nằm trong [AUDIT_VI.md](results/gr1_gcn/AUDIT_VI.md).

Các kết quả này chỉ mô tả một split và một seed. Có 28–37 graph test trùng signature với graph train tùy thuốc, dù accession không trùng. Chưa có bằng chứng tổng quát hóa sang dòng vi khuẩn mới hoặc kết luận hơn mô hình của bài báo. Bảng MIC dạng số cũng không đủ để khôi phục dấu censoring ban đầu.

Chẩn đoán tiếp theo cho thấy AXO, CHL, FOX dự đoán toàn nhãn 0 cả trên train tại ngưỡng 0,5. Các signature train có nhãn mâu thuẫn chỉ bắt buộc tối thiểu 1–4 lỗi mỗi thuốc, so với 50–117 lỗi GCN train đang có; chưa đủ để quy toàn bộ lỗi cho graph trùng. Xem [báo cáo chẩn đoán có biểu đồ](results/gr1_gcn/diagnostics/DIAGNOSIS_VI.md).

Ở cả 5 checkpoint gốc (seed 42), các unit đầu ra hoạt động trên train đều có trọng số cuối âm; các unit có trọng số cuối dương không kích hoạt trên train. Vì activation sau ReLU không âm, logit trên các mẫu train này không vượt bias cuối. AMP/AUG bị giới hạn xác suất quanh 0,523/0,501; hiện tượng này được đối chiếu trực tiếp từ activation và weight, chưa phải kết luận về mọi graph hay mọi seed.

Ngày 14/11/2026 đã đo định lượng nguyên nhân của hiện tượng trên, trên đúng graph và đúng 5 checkpoint, bằng [measure_collapse.py](code/gr1_readout/measure_collapse.py). Trong 810 protein, mỗi graph có median 744 node và hai genome chỉ khác nhau trung bình **27,9 node**, nên phép global mean pooling co thành phần phân biệt lại hệ số **ρ = 0,0376**; đo trực tiếp vector pooled 128 chiều cho mean ‖ε‖/‖μ‖ **0,016–0,116**. Khi độ lệch nhỏ như vậy, không pre-activation nào của head đổi dấu, nên **36–41 trong 64 unit ẩn chết với toàn bộ 1.167 graph** và unit chết nhận gradient đúng bằng 0, tức Adam không cứu được. Mở rộng phép đo sang cả 5 thuốc: xác suất lớn nhất head sinh ra trên toàn cohort là **0,073 (AXO), 0,152 (FOX), 0,434 (CHL)**, đều dưới 0,5, nên ba mô hình đó không thể gán nhãn 1 cho bất kỳ genome nào kể cả trong train. Dẫn giải đầy đủ ở [PLAN.md](results/gr1_gcn/readout_20261114/PLAN.md) mục 2 và [derivation.tex](results/gr1_gcn/readout_20261114/derivation.tex).

Ngày 15/11/2026 đã chạy xong [thang 6 cấu hình readout](results/gr1_gcn/readout_20261114/SUMMARY_VI.md), 30 lượt 200 epoch, chốt kế hoạch trước khi chạy. Cấu hình được validation chọn theo quy tắc đã chốt là **chuẩn hóa vector readout bằng BatchNorm ngay sau pooling**, một phép affine khả nghịch **không thêm thông tin** và chỉ thêm **256 tham số** trên 25.345. Trên tập test, đánh giá **đúng một lượt**, F1 trung bình 5 thuốc đi từ **0,0942 lên 0,6767**, recall từ **0,0593 lên 0,6619**, AUROC từ 0,7580 lên 0,8969, VME từ 0,941 xuống 0,338; AXO đi từ bỏ sót 14/14 ca kháng xuống 1/14. Số unit chết về 0–1 và trần xác suất lên 0,98–1,00 ở cả 5 thuốc, tức đúng hiện tượng đã dẫn giải thì mất. Đối chiếu S/I/R theo yêu cầu báo cáo 45: số ca **R nhận đúng tăng thật** (AUG 0→3, CHL 0→8 trên validation), khác đợt pos_weight 07/11 nơi phần tăng chỉ đến từ nhóm I. `verify_ladder.py` replay lại **30/30** lượt bằng đường tính NumPy riêng.

Ba giới hạn phải nói kèm, cả ba đều đã đo. **Một**, bỏ **toàn bộ** 19.461 cạnh graph chỉ làm AP trung bình giảm 0,013 và chạy nhanh gấp đôi, nên mức tăng **không đến từ graph**. **Hai**, cấu hình đã sửa vẫn **dưới** mốc hồi quy logistic trên vector hiện diện protein trên trung bình 5 thuốc (F1 0,705 so với 0,777), nên chưa có bằng chứng kiến trúc GCN mang thêm giá trị. **Ba**, [thí nghiệm lọc graph và độ phủ](results/gr1_gcn/graphfilter_20261115/SUMMARY_VI.md) cho thấy giới hạn chi phối là **độ phủ đầu vào**: dùng toàn bộ 18.125 cột gene hơn 810 protein đã map **0,079–0,263 AP**, có ý nghĩa sau Holm ở cả 5 thuốc, và phần chưa map một mình đã ngang toàn bộ. Cùng thí nghiệm đó còn đóng lại câu hỏi về graph protein bằng **ba đường độc lập**: bộ lọc tốt nhất trong 32 toán tử chỉ nâng AP trung bình 0,0196; chọn cấu hình đúng cách bằng **CV lồng nhau** thì mức tăng thành **−0,0020** và 0/5 thuốc có ý nghĩa, tức toàn bộ là winner's curse; và trong **50 lần hoán vị cạnh bảo toàn bậc, không lần nào** kém hơn graph thật (hoán vị +0,0494 so với thật +0,0196, p thực nghiệm **1,0**). Phần tăng nhỏ còn lại là làm trơn, không phải topology sinh học.

Ngày 15/11/2026 đã kiểm chứng dự đoán trên bằng một **kiến trúc khác hẳn**, kế hoạch chốt trước ở [PLAN.md](results/gr1_gcn/geneset_20261115/PLAN.md). Genome được biểu diễn bằng **tập hợp các gene đang có mặt** trên từ vựng accessory lọc theo tần suất 1% đến 99% tính trên train (3.956 đến 4.018 cột, đã loại 7.504 cột singleton), đọc ra bằng **pooling theo attention có học** cộng một đường tuyến tính rộng, với embedding gene dựng không cần nhãn bằng PPMI của ma trận đồng xuất hiện. Cơ sở đo được: hiệu đối xứng trung bình giữa hai genome trên dải accessory đó là **563,6 trên 884**, tức ρ ≈ 0,64, gấp **17 lần** ρ = 0,0376 của 810 protein STRING. Thang 5 cấu hình, 25 lượt 200 epoch; quy tắc chốt trước chọn `G3_wide_attn`. Trên test, đánh giá **một lượt**, F1 trung bình **0,8543** so với 0,6767 của GCN đã sửa, recall **0,8363** so với 0,6619, VME **0,164** so với 0,338, AUROC **0,9607**; accuracy trung bình **0,9709** với balanced accuracy 0,9114, trong khi sàn đoán tất cả là nhạy là 0,8966. Không đặt con số này cạnh bài báo gốc: họ không công bố accuracy, xem [CORRECTION_20261117.md](results/gr1_gcn/CORRECTION_20261117.md). Số ca kháng thật nhận đúng trên validation đi từ 44 lên **54 trên 61**, không thuốc nào giảm. `verify_ladder.py` replay **25/25** lượt với sai khác mọi chỉ số **bằng 0**.

Hai kết quả âm đi kèm, bắt buộc phải nói. **Một**, so với mốc trung thực nhất là hồi quy logistic trên đủ 18.125 cột thì chỉ **ngang bằng**: ΔAP trung bình **+0,0045**, ΔF1 **+0,0068**, McNemar p từ 0,5 đến 1,0 ở cả 5 thuốc, và khoảng tin cậy duy nhất không chứa 0 là CHL theo chiều **âm**. **Hai**, rung ablation xáo gán gene với vector cho BCE validation 0,0673 so với 0,0662 của bản thật, nên **embedding PPMI không đóng góp gì**; hệ số tập trung attention cũng chỉ 1,10 đến 2,13 lần so với đều. Phần thắng là **độ phủ đầu vào**, đúng như đã dự đoán, chứ không phải phần học biểu diễn.

Đã hoàn tất [đối chứng AMP seed 7, 200 epoch](results/gr1_gcn/seed_pilot/AMP_seed7/SUMMARY_VI.md), giữ kiến trúc, split và thứ tự minibatch. Checkpoint được chọn có 2 unit dương hoạt động trên train, nhưng validation BCE **0,3397** cao hơn seed 42 (**0,2834**) và validation F1 bằng **0** thay vì **0,5517**. AUROC validation vẫn đạt 0,9119. Có unit dương hoạt động trở lại chưa đủ để cải thiện phân loại tại ngưỡng 0,5 trong lượt này; chưa xác định nguyên nhân duy nhất của lỗi. Không tính test cho seed 7 và không thay kết quả chính bằng lượt mới.

Ngày 07/11/2026 đã chạy thêm [readout chẩn đoán đầu vào](results/gr1_gcn/input_probe_20261107/SUMMARY_VI.md). Trên ba fold theo signature graph trong riêng train gốc từng thuốc, hiện diện protein đã map có average precision 0,7151–0,8143; các gene chưa map đạt 0,8614–0,9430. Phân tích tiếp cho thấy nhóm 16.077 gene chưa có trình tự query vẫn có tín hiệu; 3.441 gene trong nhóm này đã được ghi nhận hiện diện trong sáu genome lấy protein nhưng chưa nối được thành query. Đây là readout Logistic Regression cân bằng lớp để nghiên cứu đầu vào, chưa phải kết quả GCN mới hoặc kiểm chứng ngoài. Validation/test gốc không tham gia các readout mới, và checkpoint/kết quả GCN cũ được giữ nguyên.

Đợt [khôi phục query tiếp theo](results/gr1_gcn/query_recovery_20261107/SUMMARY_VI.md) lấy thêm trình tự đại diện cho 304 gene từ 13 genome nguồn xác minh được theo locus tag. Có 46 gene qua bộ lọc homology STRING, tạo mapping ứng viên 858 gene/850 protein; chưa thay đầu vào GCN chính. Đối chiếu protein catalog NCBI 2026-10-29.1 bằng DIAMOND có ba ứng viên family AMR blaPSE, blaCMY, fosA7, đều không đạt bộ lọc STRING hiện tại. Ba cluster này hiện diện ở 11, 1, 1 genome; đây không phải tần suất toàn bộ family. [Readout thử bổ sung ba feature](results/gr1_gcn/recovered_amr_probe_20261107/SUMMARY_VI.md) trên cùng folds train chưa tăng F1 hoặc recall ở năm thuốc. Không gọi catalog matching là đã chạy executable AMRFinderPlus/VFDB, không suy ra phenotype từ homolog.

Đã hoàn tất [đối chiếu toàn bộ 3.183 query](results/gr1_gcn/full_catalog_20261107/SUMMARY_VI.md): 9 cluster AMR thuộc 8 family, trong đó 5 family chưa được graph gốc giữ lại chỉ được ghi nhận ở tổng cộng 15 genome. Thêm khối family vào readout trên cùng folds train vẫn chưa tăng F1/recall ở cả năm thuốc. Sequence hiện mới phủ 2.352/18.125 cột gene; chưa xem đây là annotation đầy đủ trên từng isolate.

Đối chứng [GCN AMP với pos_weight=677/139](results/gr1_gcn/loss_pilot/AMP_posweight_seed42/SUMMARY_VI.md) đã chạy đủ 200 epoch, giữ graph, ba feature, kiến trúc và seed42. Checkpoint epoch171 chọn bằng unweighted validation BCE thấp nhất có F1 validation **0,7895** so với **0,5517**, recall **0,75** so với **0,40**, BCE **0,2661** so với **0,2834**. Precision giảm **0,8889→0,8333**, AP giảm **0,7633→0,7523**. Kết quả chỉ trên 117 mẫu validation (20 nhãn1), chưa đánh giá test hoặc dữ liệu ngoài; đã replay checkpoint và giữ nguyên kết quả chính. Code và cách chạy đối chứng ở [hướng dẫn follow-up](code/gr1_full_catalog/README.md).

Follow-up tiếp theo đã hoàn tất [GCN AUG weighted, 200 epoch](results/gr1_gcn/loss_pilot/AUG_posweight_seed42/SUMMARY_VI.md), weight=719/97, cùng graph/kiến trúc/seed42 và chọn bằng unweighted validation BCE. Checkpoint epoch193 có F1 validation **0,1333→0,5833**, recall **0,0714→0,50**, BCE **0,2314→0,2119**. Tuy nhiên AP giảm **0,7679→0,7574**. [Đối chứng ngưỡng AMP/AUG](results/gr1_gcn/loss_followup_20261107/SUMMARY_VI.md) cho thấy native chỉ hạ threshold xuống prevalence train đã đạt F1 **0,7660** ở AMP và **0,5532** ở AUG, so với weighted **0,7895/0,5833**. Weighted ít báo nhầm hơn nhưng recall thấp hơn native hạ ngưỡng trong hai lượt; AP validation weighted đều giảm. Chưa đủ quy toàn bộ tăng F1 tại0,5 cho ranking hoặc biểu diễn tốt hơn. Ngưỡng cố định từ train, không dò trên validation; kết quả chỉ trên một seed/split đã dùng chọn checkpoint, không đánh giá test hoặc thay kết quả chính.

Đã kiểm tra thêm [AMP weighted seed7](results/gr1_gcn/loss_seed_recheck_20261107/SUMMARY_VI.md), cùng200 epoch và cách chọn checkpoint. F1 validation weighted là **0,6471**, so với native seed7 tại0,5 là **0**, nhưng thấp hơn native chỉ hạ ngưỡng theo train (**0,7059**). Weighted nhận đúng11/20 mẫu nhãn1, báo nhầm3; native hạ ngưỡng nhận đúng18/20, báo nhầm13. Hai seed chưa đủ chứng minh ưu thế ổn định hoặc chọn best seed thay kết quả chính.

[Audit theo membership graph](results/gr1_gcn/validation_graph_audit_20261107/SUMMARY_VI.md) tách117 mẫu validation thành17 trùng train và100 không trùng. Trên100 mẫu không trùng, F1 weighted đạt0,8108 (AMP42),0,6667 (AMP7),0,5263 (AUG42). Đây vẫn là validation trong cohort đã xem; khác membership chưa đồng nghĩa khác dòng hoặc loại mọi quan hệ di truyền. Đã tính lại36 metric cases, baseline lookup chỉ dùng train, không có prediction test mới; kết quả cũ giữ nguyên.

Ngày08/11/2026 đã hoàn tất [pilot thêm embedding protein ID16 chiều](results/gr1_gcn/identity_pilot_20261108/SUMMARY_VI.md), giữ graph và BCE unweighted, seed42,200 epoch. Vocabulary chỉ fit từ806 protein train (+UNK0); initialization backbone và luồng dropout giữ như native, logit ban đầu khớp trên32 graph train. Checkpoint epoch66 có F1 validation **0,5517→0,9231**, AP **0,7633→0,8903**, recall **0,40→0,90**, BCE **0,2834→0,1491**. Nhưng [LR presence cùng split](results/gr1_gcn/identity_presence_control_20261108/SUMMARY_VI.md) cũng đạt F1 **0,8947**, AP **0,8982**; ID-GCN chỉ nhận đúng thêm1 mẫu nhãn1 ở0,5, cùng báo nhầm1 mẫu. Chưa khẳng định lợi ích riêng của graph hoặc identity độc lập với tăng capacity (25.345→40.305 parameter). Đây là117 mẫu validation đã dùng chọn checkpoint, một thuốc/seed; chưa có prediction test mới hoặc validation protein ID mới. Code/cách chạy ở [gr1_identity](code/gr1_identity/README.md); model chính và các kết quả trước giữ nguyên.

Ngày 16 và 17/11/2026 đã hoàn tất [giai đoạn 2, đánh giá theo dòng phát sinh loài](results/gr1_gcn/lineage_20261116/SUMMARY_VI.md), kế hoạch chốt trước ở [PLAN.md](results/gr1_gcn/lineage_20261116/PLAN.md) với mười ba bổ sung A1 tới A7 và A9 tới A16, mỗi bổ sung viết trước lượt chạy tương ứng, cộng một audit, và 143 kiểm tra đơn vị. Bảy điều đáng ghi. **Một,** phép chia ngẫu nhiên trên cohort này rò rỉ nặng (mô hình chỉ biết dòng, không có cột gene nào, đạt AP **0,5690**), nhưng mô hình dựa trên gene không sống nhờ phần đó: hồi quy logistic 18.125 cột chỉ mất **0,0183 AP** khi dòng kiểm thử chưa từng xuất hiện, nên kết quả đã công bố về cơ bản vẫn đứng. **Hai,** đọc trọng số tuyến tính ra một nguyên tố di động ở 65 bộ gen; nó nằm **100%** trong tập mang `blaCMY-2`, và bảng S3 trong phụ lục của **chính bài báo gốc** chú giải `FKE51_24750` là beta lactamase lớp C CMY-2 cùng `EEK86_04735` là transposase họ ISEc9 vận chuyển nó; chốt trước rồi kiểm trên **2.662 bộ gen thuộc 8 serovar khác** thì determinant đó cho precision và recall cefoxitin đều **0,9890**. **Ba,** hai hướng tinh chỉnh biểu diễn pangenome đều **tự bác bỏ** khi chọn siêu tham số mà không được nhìn tập kiểm thử: cắt bớt cột cho **−0,0092 AP**, gộp cột theo gene có mức trần chỉ **+0,0053** còn cách gộp không cần chú giải được **0,0000**. **Bốn,** và đây là kết luận đổi hướng: một panel **71 allele** lấy từ cột `Resistance Determinants` của chính bảng mẫu NARMS hơn cả 18.125 cột pangenome **+0,0500 AP** dưới phép chia theo dòng, còn nhồi pangenome vào panel thì **xấu đi 0,0400**; khoảng cách đó bền ở cả **sáu ô điều kiện** gồm một mức phân cụm mịn hơn và một hạt giống khác, và ở `L300` nó còn nở ra tới **+0,0866** vì panel gần như miễn nhiễm với phép chia theo dòng (thiệt hại −0,0036 và +0,0006) còn pangenome trả giá gần gấp đôi (+0,0211 lên +0,0426); kết luận này chịu được ba phép tấn công có chủ đích (xếp tầng, chọn `C` tử tế, chỉ thêm top-`k`), và phần duy nhất pangenome thêm được chỉ hiện ra dưới phép chia ngẫu nhiên, tức nó là **dòng** chứ không phải cơ chế. **Năm,** lỗi còn lại của panel đã được mổ ra: trong 87 bộ gen bị dự đoán sai thì **26 bộ không mang một allele nào**; một phép kiểm dược lý chốt trước đạt (trong 118 bộ gen nhạy ceftriaxone mà mang `bla`, **không bộ nào** mang cephalosporinase); và một phép sàng lọc Fisher trên hơn 6.000 cột Roary với hiệu chỉnh FDR cùng đối chứng âm sạch cho **0 hit**, nên pangenome không chứa cột đơn lẻ nào giải thích những ca kháng không có determinant, dù cỡ nhóm chỉ 12 đến 14 ca nên lực kiểm định gần như bằng không. Bốn dụng cụ chỉnh điểm làm việc (ngưỡng theo tỉ lệ dương của train, ngưỡng dò trên tập chọn, hiệu chuẩn Platt, hiệu chuẩn đẳng hướng) đều **không** chữa được 77 ca bỏ sót dưới quy tắc chốt trước: hạ ngưỡng bắt thêm 42 ca kháng nhưng kéo ca báo nhầm từ 10 lên 147. **Sáu,** câu khó nhất đã được hỏi về chính đóng góp của dự án: kiến trúc tập gene so **trực tiếp** với panel 71 allele, ghép cặp trên đúng cùng fold, thì **kém 0,0799 AP**, bốn trong năm thuốc có khoảng tin cậy loại trừ 0, không thuốc nào nó hơn, và panel bắt thêm **75 ca kháng thật**; dự đoán này đã được viết vào kế hoạch trước khi chạy. Phải đọc là phép so về **đầu vào**, vì panel được cấp chú giải determinant mà kiến trúc không được cấp; và panel cũng không chứa tương tác nào để một mô hình phi tuyến khai thác (thêm mọi tích đôi −0,0011 AP, rừng ngẫu nhiên −0,0003, boosting −0,0083). Rồi câu hỏi cuối cùng cũng đã trả lời: **cấp đúng panel đó làm đầu vào cho kiến trúc thì nó vẫn không thắng**, hồi quy logistic đứng đầu cả sáu dòng (AP trung bình 0,9445 so với 0,9269), khoảng 0,0069 của thiếu hụt chỉ là chuyện bộ tối ưu, và ablation hoán vị nhúng còn nhúc nhích lên trên bản thật, nên đóng góp về kiến trúc của dự án là **parity hoặc kém trên cả hai đầu vào**. **Bảy,** một kiểm tra chéo bị trượt đã lật ra một lỗi đo lường có từ giai đoạn 1: hai hàm tính average precision trong `metrics.py` sắp thứ tự điểm bằng nhau khác nhau, nên AP **phụ thuộc thứ tự dòng của tệp dữ liệu**; đo trên 442 ô thì mọi mô hình có điểm gần liên tục an toàn tới **0,005** nên không kết luận chính nào đổi, xem [audit](results/gr1_gcn/AUDIT_AP_20261117.md). Một [đính chính](results/gr1_gcn/CORRECTION_20261117.md) nữa kèm theo: bài báo gốc **không công bố accuracy**, và bốn tệp trong kho từng trình bày con số của họ như accuracy đã được sửa.

## Chạy trong workspace hiện có

```bash
# Kiểm tra phép tính GCN, batch và logic audit
.venv-gr1/bin/python -m unittest discover -s code/gr1_gcn -p 'test_*.py' -v

# Replay 10 checkpoint và kiểm tra nguồn dữ liệu, split, scaler, metrics
.venv-gr1/bin/python code/gr1_gcn/audit_results.py

# Chẩn đoán checkpoint cố định và vẽ biểu đồ, cần matplotlib
.venv-gr1/bin/python -m pip install -r code/gr1_gcn/requirements-diagnostics.txt
.venv-gr1/bin/python code/gr1_gcn/diagnose.py

# Demo suy luận phân loại AMP trên 12 graph test
.venv-gr1/bin/python submission_gr1/demo.py
```

Demo chỉ minh họa chạy mô hình. Kết quả đánh giá dùng đủ 234 mẫu test mỗi thuốc. Hướng dẫn cài môi trường demo riêng có trong [submission_gr1/README.md](submission_gr1/README.md).

Nếu cần tiếp tục lượt huấn luyện còn thiếu:

```bash
.venv-gr1/bin/python code/gr1_gcn/train.py --task classification
.venv-gr1/bin/python code/gr1_gcn/train.py --task regression
```

Các lệnh này bỏ qua lượt đã có metrics; `--force` mới huấn luyện lại. Môi trường hiện dùng CPU, tối đa 2 luồng. Không cần huấn luyện lại để đọc kết quả hay chạy audit/demo.

## Cấu trúc đang dùng

```text
code/gr1_gcn/       Định nghĩa GCN, chuẩn bị graph, runner, audit và tests
data/gr1_gcn/       Nhãn/MIC gốc, graph đầy đủ, split và chú giải protein
results/gr1_gcn/    10 checkpoint, history, predictions, metrics và audit
submission_gr1/    Gói phân loại gồm slide, báo cáo, code và demo nhỏ
```

Dữ liệu đầy đủ và môi trường Python là tài sản cục bộ, được loại khỏi Git. `prepare_graphs.py` cần các tài sản mapping đã mô tả trong code; đây chưa phải pipeline tải và dựng toàn bộ đầu vào từ một checkout sạch. Gói demo không chứa toàn bộ cohort.

Các notebook, báo cáo và slide cũ vẫn được giữ làm lịch sử. Bước phát triển tiếp theo cần giải quyết độ phủ và tính tương đương của đầu vào protein so với GR1 trước khi đưa ra kết luận mới về kiến trúc.
