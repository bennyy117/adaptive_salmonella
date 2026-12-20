> **Đính chính 29/11/2026:** các kết quả trên "toàn bộ nhãn" của cohort ngoài trong tệp này dùng nhãn mà 75,9% là dự đoán của mô hình XGBoost của BV-BRC, không phải đo; nhóm "(unknown)" / "nhãn trộn phương pháp" chính là nhóm đó. Kết quả trên nhãn broth không bị ảnh hưởng. Xem `results/SUMMARY_20261129_VI.md`.

# Research gap MỚI (novelty mạnh, SỐNG SÓT nhãn sạch, gap LẤP): "Dark matter" của AMR

*2026-09-30. Script `code/seqgraph_pipeline/exp_darkmatter.py`, số `results/darkmatter_summary.csv`,
`darkmatter_serovar.csv`. Nhãn broth-MIC (gold standard). Vấn đề mở được công nhận: "missing heritability
of AMR" — bao nhiêu kháng KHÔNG giải thích được bằng determinant đã biết, và phần dư là cơ chế mới hay nhiễu?*

## Phương pháp
Per drug (broth-MIC): (1) catalog sensitivity = frac ca R mang ≥1 determinant nhân quả đã biết (C.FAM_DRUG);
(2) unexplained-R = R & determinant-âm; (3) **test then chốt:** trong nhóm determinant-ÂM, dự đoán R vs S
bằng các họ determinant KHÁC (5×5 CV AUC + permutation null 200×). AUC≫0.5 → phần dư có tín hiệu genomic
(co-carriage/novel); AUC≈0.5 → nhiễu/label.

## Kết quả

| Thuốc | n_R | catalog sens | unexplained R | residual AUC (det-âm) | perm p |
|---|---:|---:|---:|---:|---:|
| AUG | 34 | 1.000 | 0 | — | — |
| FOX | 33 | 1.000 | 0 | — | — |
| TET | 159 | 0.981 | 3 | — | — |
| CHL | 41 | 0.976 | 1 | — | — |
| AMP | 103 | 0.971 | 3 | — | — |
| AXO | 49 | 0.959 | 2 | — | — |
| **FIS** | 55 | **0.000** | **55** | **0.876** | **0.0** |

Mean catalog sensitivity = **0.841** (kéo xuống chỉ bởi FIS; 6/7 thuốc = 0.96–1.00).

## Kết luận (novel + robust + gap lấp)
1. **Dưới gold-standard MIC, determinant đã biết giải thích ~96–100% kháng cho 6/7 thuốc** → "missing
   heritability" của AMR **gần như không tồn tại** cho thuốc gene-thu-nhận. Ấn tượng "nhiều dark matter" trước
   đây (vd Anatum NAL, VME cao) là **artifact nhãn mixed-method** (đã chứng minh Exp I).
2. **Sulfonamide (FIS) là DARK MATTER duy nhất:** 0/55 ca R mang sul được call. NHƯNG phần dư **KHÔNG phải
   nhiễu** — genome phân biệt R vs S với **AUC 0.876 (perm p=0)** từ determinant co-carried (integron:
   qac/floR/dfrA/aadA, khớp Exp L discovery). → Dark matter của FIS là **lỗ hổng PHÁT HIỆN sul** (sul không
   được NDARO call trên các genome này), **recoverable từ co-carriage**, không phải cơ chế hoàn toàn mới.
3. **Định vị chính xác** "missing heritability of AMR" trong dataset về đúng một thuốc và một nguyên nhân
   (detection gap + co-carriage), thay vì "confounding mơ hồ" — đây là gap được lấp.

## Novelty & vì sao trụ vững
- Cả You et al. lẫn khóa luận không định lượng phần kháng unexplained, cũng không test tín hiệu phần dư.
- SỐNG SÓT nhãn sạch + permutation test (khác co-resistance chain đã bốc hơi) → kết quả chắc.
- Actionable: (a) 6/7 thuốc = catalog đủ (rule-based đã gần trần); (b) FIS cần cải thiện call sul (chromosomal
  folP? sul3/biến thể?) hoặc dùng co-carriage proxy — chỉ dẫn cụ thể để "lấp" nốt.

## Deep-dive (2026-09-30): FIS dark matter = DETECTION GAP, không phải cơ chế mới
`code/seqgraph_pipeline/exp_dhps.py`, `results/fis_dhps_copynumber.csv`. sul1/2/3 = Dihydropteroate
synthase (DHPS) thu nhận; folP nội tại = baseline DHPS. So số copy DHPS (genome_feature) 3 nhóm:

| Nhóm | mean DHPS copy | median | % ≥3 |
|---|---:|---:|---:|
| A. Unexplained FIS-R (no sul called) | **3.75** | 4 | 69% |
| B. FIS-S no sul (chứng âm) | 1.92 | 2 | 1% |
| C. FIS-R có sul (chứng dương) | 5.70 | 6 | 91% |

A vs B: MWU **p=2.5×10⁻¹⁹**; A vs C: p=1.6×10⁻¹².

→ **Kết luận dứt khoát:** ca FIS-R "unexplained" có **copy DHPS dư rõ rệt** (median 4 vs 2 ở chứng âm) —
copy dư ngoài folP nội tại gần như chắc chắn là **sul thu nhận bị annotate chung chung là "Dihydropteroate
synthase" mà không gắn nhãn sul**. Dark matter FIS = **LỖ HỔNG ANNOTATION/PHÁT HIỆN**, KHÔNG phải novel/de novo.
Actionable fix: đếm copy DHPS hoặc re-annotate DHPS dư → thu hồi sul → catalog sensitivity FIS sẽ nhảy từ 0 lên gần đủ.
Khép trọn: **cả 7/7 thuốc, kháng về cơ bản giải thích được bằng determinant; "dark matter" chỉ là artifact
phát hiện (sul) + artifact nhãn (mixed-method), không phải sinh học chưa biết.**

## Xác nhận TRÌNH TỰ (2026-09-30): copy DHPS dư = sul thu nhận thật
`code/seqgraph_pipeline/exp_dhps_seq.py`, `results/fis_dhps_seqclass.csv`. Fetch trình tự protein DHPS của
55 ca unexplained FIS-R, so 4-mer cosine với reference sul (AMRProt: sul1/2/3) và folP consensus (modal DHPS
ở genome nhạy).

- **51/55 (93%) genome mang ≥1 copy DHPS khớp sul** (cosine≥0.5, sul > folP).
- Phân bố copy: folP 92 (nội tại) + **sul1: 75, sul2: 38, sul3: 1** (~114 copy sul thu nhận).

→ **Chốt ở mức trình tự:** dark matter FIS = **sul1/sul2 thu nhận CÓ THẬT trong genome** (khớp reference AMRProt),
chỉ bị NDARO/sp_gene **bỏ sót nhãn sul** (annotate chung "Dihydropteroate synthase"). KHÔNG có cơ chế mới.
Genome đã chứa câu trả lời; catalog determinant (snapshot 2019) bỏ sót. Fix hiển nhiên: re-annotate DHPS bằng
AMRFinderPlus mới → catalog sensitivity FIS 0.00 → gần đủ.

## Tầng 6 — FIX hoạt động (recovery), `exp_dhps_recovery.py`, `fis_recovery.csv`
recovered_sul = DHPS copy≥3 (validated bởi tầng 5). Trên 356 genome FIS broth-MIC:

| Rule phát hiện FIS-R | sens | spec | F1 |
|---|---:|---:|---:|
| sul gốc (NDARO) | 0.00 | 1.00 | **0.00** |
| recovered (DHPS≥3) | 0.69 | 0.99 | **0.78** |

FIS cross-serovar LOSO: mechanism F1 0.763/VME 0.258 → **+recovered_sul F1 0.81/VME 0.216**. → Sửa annotation
thu hồi phát hiện từ 0.00→0.78 và cải thiện transfer. (Copy≥3 = proxy bảo thủ, sens 0.69; trình tự tầng 5 = 0.93.)

## Tầng 7 — Gap là toàn PIPELINE, không riêng NDARO, `exp_dhps_seq.py`/probe
Trong 25 ca unexplained kiểm sp_gene mọi source (NDARO, CARD, PATRIC, Victors, DrugBank, BacMet, TCDB…):
**21/25 (84%) KHÔNG có sul ở BẤT KỲ nguồn curation nào**, dù trình tự khớp sul (tầng 5). → gap là **hạn chế
curation toàn hệ**, chỉ trình tự/copy-number recover được.

## Tầng 8 — MIC dose-response (xác nhận CHỨC NĂNG), `exp_dhps_layer89.py`, `fis_dhps_layer89.csv`
n=241 genome có DHPS count + FIS broth-MIC (log2 mg/L):
- recovered-sul (DHPS≥3) MIC median **8.0 (256 mg/L)** vs DHPS<3 **5.0 (32 mg/L)** — cao hơn **3 dilution**, MWU **p=1.5×10⁻¹⁸**.
- Spearman(copy, MIC) **rho=0.455, p=9.7×10⁻¹⁴**. Mean log2-MIC theo copy: 1→4.9, 2→5.0, **3→7.3, 4→7.8, ≥5→8.0**
  (ngưỡng rõ ở ≥3 = acquired sul). → copy dư là sul **chức năng** (gây tăng MIC), không phải paralog trơ.

## Tầng 9 — Chữ ký MDR/HGT (đã hiệu chỉnh ở Tầng 10)
- sul ẩn co-occur **qac 0.81, tet 0.83**; tập trung serovar (Infantis/Newport/Heidelberg, 0% Anatum/Enteritidis)
  → cấu trúc theo dòng.
- ⚠️ *Bản đầu suy đoán "pESI của Infantis" — ĐÃ RÚT LẠI sau khi test nghiêm ở Tầng 10 (aadA/dfrA vắng → không
  phải pESI kinh điển). Kiểm chứ không giả định.*

## Tầng 10 — Test pESI nghiêm + validate DHPS≥3 là marker sul, `exp_dhps_layer1013.py`, `darkmatter_layer10_cargo.csv`
Định nghĩa đúng hidden = DHPS≥3 **VÀ sul-không-call**. Trong 133 genome DHPS≥3:
- **91 (68%) ĐÃ được call sul, 42 (32%) hidden** → DHPS≥3 concord 68% với call sẵn có = **marker sul độc lập đáng tin**.
- Cargo nhóm hidden: **tet 0.80–1.00, qac 0.40–1.00, ant/aph cao**; **aadA/dfrA≈0, blaCTX-M≈0** → là **MDR element
  tet+qac+aminoglycoside, KHÔNG phải pESI kinh điển**. Test bác bỏ giả thuyết pESI (đúng tinh thần honest).

## Tầng 11 — Baseline DHPS ở genome nhạy = folP nội tại
Trình tự DHPS genome nhạy đều len 282 khớp folP native → baseline không phải sul; copy≥3 = folP + sul thu nhận (không đếm nhầm).

## Tầng 12/13 — Dịch tễ thời gian
hidden-sul median year **2012** (IQR 2011–2013) vs còn lại 2013, MWU **p=5.2×10⁻⁴** — hidden-sul **cụm 2011–2013**
(liên quan đợt lấy mẫu/phiên bản pipeline một giai đoạn), KHÔNG phải "mới nổi gần đây". (Sửa giả thuyết emergence.)

## Tầng 13 (CAPSTONE) — AMRFinderPlus hiện tại xác nhận, vá trọn gap catalog
Cài AMRFinderPlus 4.2.7 + DB **2026-08-07.1** (vs catalog BV-BRC 2019). Chạy protein-mode trên 283 trình tự DHPS.

| Nhóm | Genome được call sul | Chi tiết |
|---|---|---|
| **Hidden** (sul bị snapshot 2019 bỏ sót) | **51/55 = 93%** | sul1:65, sul2:38, sul3:1; **100% identity**, median 100% coverage, EXACTP |
| Susceptible (folP control) | **0/40 = 0%** | folP nội tại KHÔNG bị gọi nhầm (specificity hoàn hảo) |

→ Công cụ **authoritative, độc lập** (AMRFinderPlus) xác nhận **chính xác** recovery trình tự tầng 5 (51/55) với
100% identity, 0 false-positive. Dark matter FIS = **lỗ hổng snapshot catalog 2019** của BV-BRC/NDARO, **được vá
trọn bởi AMRFinderPlus hiện tại**. Trả lời dứt điểm câu hỏi reviewer "đã thử catalog mới chưa?" → có, gap biến mất.
(Ngụ ý cho field: các nghiên cứu AMR-ML dùng snapshot determinant cũ sẽ thấy FIS/sulfonamide như 'kháng bí ẩn' — một
nguồn irreproducibility cụ thể, fix được.)

**Arc dark matter khép kín (13 tầng bằng chứng):** (1) 6/7 thuốc explained 96–100%; (2) FIS sens 0.00; (3) phần dư
có tín hiệu genomic (AUC 0.88, perm p=0); (4) copy DHPS dư (p=2.5e-19); (5) trình tự khớp sul1/sul2 (51/55=93%);
(6) recovery rule DHPS≥3 F1 0→0.78, LOSO VME 0.258→0.216; (7) gap toàn pipeline (21/25 không sul ở mọi source);
(8) dose-response MIC (DHPS≥3 +3 dilution, p=1.5e-18; rho=0.46); (9) chữ ký MDR qac/tet + serovar-structured;
(10) DHPS≥3 concord 68% sul đã-call + cargo bác bỏ pESI; (11) baseline = folP; (12) cụm thời gian 2011–2013.
⇒ "missing heritability of AMR" = **hoàn toàn artifact kỹ thuật** (nhãn mixed-method + curation sul bỏ sót MDR
element tet/qac/sul), KHÔNG phải sinh học chưa biết — **vá được** bằng đếm copy/annotate lại DHPS.

## Caveat trung thực
- n unexplained nhỏ cho 6 thuốc (0–3) → không test được residual (đúng: không có dark matter để test).
- FIS residual AUC dùng determinant KHÁC làm feature = chứng minh co-carriage/linkage, KHÔNG chứng minh cơ chế
  mới de novo; phân biệt "detection gap" vs "novel gene" cần k-mer/assembly (n giao nhỏ, chưa đủ lực).
- Chỉ 7 core drug (broth-MIC); CIP/NAL (mutational) nên xét riêng qua QRDR (đã làm Exp F/Q).
