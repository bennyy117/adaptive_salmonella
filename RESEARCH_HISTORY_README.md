# Nhật ký Nghiên cứu, Toàn bộ Thí nghiệm (Kể cả Thất bại) & Tổng hợp README — Dự án `adaptive_salmonella` / `UniMIC-ESM2`

> **Tệp hợp nhất duy nhất:** Tài liệu này gộp nội dung của toàn bộ **21 tệp `README*.md` phụ** từng tồn tại trong kho mã nguồn (ngoài `README.md` giới thiệu trang chính GitHub) và ghi chép trung thực toàn bộ các hướng nghiên cứu đã thực hiện — **bao gồm cả các thí nghiệm thất bại, nhánh bị loại bỏ và giới hạn sinh học** — trước khi dọn sạch các thư mục cũ dư thừa khỏi kho mã.

---

## 1. Tóm tắt 5 Giai đoạn Nghiên cứu (Từ khởi đầu đến `UniMIC-ESM2` Q1)

| Giai đoạn | Chủ đề chính | Bộ dữ liệu & Phạm vi | Kết quả đạt được | Thất bại / Lý do nâng cấp |
|---|---|---|---|---|
| **Giai đoạn 1** | *Adaptive Feature Fusion* (`archive/`, `report/`, `reports/`) | 1.167 chủng *S.* Typhimurium (You et al., 2025) + kiểm định ngoài BV-BRC (5 thuốc) | Xác nhận accessory genome vượt trội core SNP; `F1 = 0,886–0,971` (vượt 4/5 thuốc); kiểm định chia dòng phát sinh loài (core SNP / MLST), hiệu chuẩn xác suất & gọi đột biến QRDR. | Chỉ phân loại nhị phân S/R, phạm vi hẹp 1 serovar, notebook `salmonella_direction_X.ipynb` chưa từng chạy; không định lượng MIC có kiểm duyệt. |
| **Giai đoạn 2** | *Nhánh GCN đồ thị protein STRING & Chuỗi chẩn đoán* (`code/gr2_gcn`, `gr2_readout`, `gr2_graphfilter`, `gr2_geneset`, `gr2_identity`, `gr2_input_probe`, `gr2_loss_followup`, `gr2_query_recovery`, `gr2_lineage`, `submission_gr2`) | 1.167 chủng You et al., đồ thị STRING (~744 nút/bộ gen), 5 thuốc AMP/AUG/AXO/CHL/FOX | Chẩn đoán nhân quả chính xác nguyên nhân GCN thất bại; khôi phục gene chưa map (DIAMOND + NCBI 2026-10-29.1); xây quy trình đánh giá xuyên dòng A1–A16. | **Thất bại có thật:** (1) `Global Mean Pooling` co tín hiệu phân biệt lại `ρ = 0,0376` lần (vì 2 chủng chỉ khác `27,9/744` nút), làm chết `36–41/64` đơn vị (`gr2_readout`); (2) Sau khi sửa readout, GCN trên đồ thị STRING **vẫn thua hồi quy logistic trên tập gene hiện diện** (`gr2_graphfilter`, `gr2_geneset`) → chứng minh cấu trúc đồ thị STRING không vượt qua biểu diễn tập hợp gene; (3) `gr2_identity` (16-d) và `gr2_loss_followup` (pos-weighted AUG) không giải được trần biểu diễn. |
| **Giai đoạn 3** | *Phân tích Cấu trúc 3D & Động lực học phân tử* (`structural/`) | Docking & MD giữa Sulfamethoxazole (SMX) và DHPS (*folP* WT Val256 vs V256A) | Hoàn tất quy trình docking + chạy MD trên GPU Colab (`structural/colab/`). | **Kết quả âm trung thực:** Biến thể `V256A` cách tâm gắn ligand `~8 Å` và **trung tính về kiểu hình**; kháng sulfonamide trong dữ liệu thực chất do gene mắc phải `sul1/sul2` quyết định, không phải đột biến điểm *folP*. |
| **Giai đoạn 4** | *Dự báo MIC có kiểm duyệt — Bản thảo 2* (`results/ban_thao_2_mic`, `soat_ban_thao_2.py`, `results/du_doan_tat_ca.csv`, các đợt `HAA–HAT`) | *Salmonella* đa serovar BV-BRC, 10 kháng sinh, MIC pha loãng có kiểm duyệt (`=`, `≤`, `>`) | Chuyển sang hồi quy logit tích lũy có kiểm duyệt + Conformal 1 phía/2 phía; kiểm toán `soat_ban_thao_2.py` đạt `218/218` khớp. | **Giới hạn:** Vẫn phụ thuộc bảng ánh xạ gene–thuốc thủ công (`P1a` 30 nhóm + quy tắc alen `alB`), không thể chuyển giao sang họ gene kháng mới (0/5 LOFO) hay sang loài mới. |
| **Giai đoạn 5 (Chính thức)** | **`UniMIC-ESM2` — Bản thảo 3 Q1** (`code/gr2_mic/hav_*..hbe_*`, `results/ban_thao_3_unimic/`, `submission_final_unimic/`) | **26.780 MIC pha loãng mù** (`4.503` BioSample duy nhất, **5 chi, 3 bộ vi khuẩn**, `669` protein RefSeq, 4 châu lục, 2001–2022) | Bỏ hoàn toàn bảng ánh xạ gene–thuốc thủ công nhờ `ESM-2 150M HomGraph`, `SelfCoreDecouple` (`225/225 = 100%`), `AdaptiveTransfer`, `SelfTau`, `w_prog_ess`, và `QRDR/Porin`; kiểm toán tự động **`104/104 TAT CA KHOP`** (~20s CPU). | Công bố đầy đủ **32/96 phép thử trượt** và các giới hạn sinh học (xem Mục 2 & 3 bên dưới). |

---

## 2. Chi tiết 10 Đợt Chốt trước Giả thuyết (`HAV–HBE`: 96 Phép thử — 64 Đạt, 32 Trượt)

Toàn bộ giai đoạn `UniMIC-ESM2` áp dụng kỷ luật **khóa file `PREREGISTRATION_*.md` trước khi chạy thí nghiệm**. Tổng cộng có **96 phép thử falsifiable**: **64 đạt, 32 trượt** (so với kỳ vọng trượt `23,55` dựa trên độ tin cậy khóa trước), chứng minh không có hiện tượng chọn số đẹp (*p-hacking*):

| Đợt | Trọng tâm khoa học | Đạt / Tổng | Tệp xác thực | Thành công chính & **Thất bại / Kết quả âm đã ghi nhận** |
|---|---|---:|---|---|
| **`HAV`** | `ESM-2` HomGraph, LOFO, Cross-Attention | `8 / 12` | `verify_hav.py` | **Đạt:** `ESM-2` chuyển giao `4/5` họ gene bị xóa sạch khỏi tập học (`cmlA`, `blaFOX`, `aac(3)-II`, `tet(B)`) so với `0/5` ở 3-mer & tuyến tính. **Thất bại:** (1) Chú ý mức axit amin (`MultiDrugResCrossAttn`) trên vùng hoạt động `blaCMY-2` dao động mạnh qua 3 hạt giống (`3,17× / 0,32× / 0,93×`); (2) Họ gene quá xa `sul3` (`cos < 0,85`) thất bại zero-shot. |
| **`HAW`** | Nâng cấp `ESM-2 150M` + `w_prog_ess` | `7 / 10` | `verify_haw.py` | **Đạt:** Trên 10 serovar *Salmonella* mới (`14.683` MIC): **`2,12%` VME** (`46/2.172`), **`0,9847` AUROC**, **`-0,9606` LL**, phủ `91,51%`; `w_prog_ess` chữa sụp cỡ mẫu hiệu dụng Kish ESS. **Trượt:** Một số ngưỡng kỳ vọng chặt về bề rộng khoảng ở nhóm kiểm duyệt cao. |
| **`HAX`** | Mở rộng mù sang *E. coli* & *K. pneumoniae* | `6 / 10` | `verify_hax.py` | **Phát hiện từ thất bại:** Xung đột gene lõi `blaEC` (`95,5%` *E. coli*, giống `0,94–0,96` với plasmid `blaCMY-2`) làm sụp gọi chắc zero-shot *E. coli* FOX xuống `5,2%` và AUG xuống `0,3%`. |
| **`HAY`** | Core masking & Few-shot (`n ∈ {20..200}`) | `6 / 9` | `verify_hay.py` | **Đạt:** Khôi phục gọi chắc *E. coli* FOX `15×` (`5,2% → 77,5%`) và AUG `195×` (`0,3% → 50,8%`). **Thất bại phát hiện:** Chuyển giao cố định gây chuyển giao âm (*negative transfer*) trên *K. pneumoniae* cefoxitin (do cơ chế carbapenemase `blaKPC`/`blaNDM-1`/`blaOXA-48`). |
| **`HAZ`** | `SelfCoreDecouple` + `AdaptiveTransfer` + `Active_Hybrid` | `7 / 10` | `verify_haz.py` | **Đạt:** `SelfCoreDecouple` (0% nhãn, 0% loài nguồn) đạt `100%` độ chính xác gene lõi; `AdaptiveTransfer` (Nested 3-fold CV) tự tắt tiên nghiệm `90%` trên *K. pn.* FOX. **Thất bại:** Thuật toán chọn mẫu chủ động không nhãn `Active_Hybrid` làm giảm LL đuôi so với lấy mẫu phân tầng ngẫu nhiên. |
| **`HBA`** | `SelfTau` + 4 hướng xuyên lục địa + cắt bỏ thẻ Vitek | `6 / 10` | `verify_hba.py` | **Đạt:** `SelfTau` cứu sập ngưỡng panel hẹp `EU → NA` nalidixic acid **`+11,85 nats`** (`-13,85 → -1,995`), thắng `6/6` thuốc trong cắt bỏ nhân quả thẻ Vitek (`EA +8,6 đpt`), và vượt cả `SalTau`. **Thất bại:** `Active_Hybrid` tiếp tục không thắng lấy mẫu ngẫu nhiên; `SalTau` bộc lộ thiên lệch loài *Salmonella*. |
| **`HBB`** | Hợp nhất `SelfTau` + `w_prog_ess` | `4 / 6` | `verify_hbb.py` | **Đạt:** Độ phủ 4 châu lục hồi phục từ **`76,48% → 90,50%`** (NAL `16,3% → 99,9%`), đạt `≥ 90,5%` ở cả 6 chế độ cốt lõi. **Trượt:** Bề rộng khoảng trên 1 hướng lệch mạnh còn rộng hơn kỳ vọng hẹp. |
| **`HBC`** | Xuyên bộ *A. baumannii* + trượt thời gian + ML | `6 / 9` | `verify_hbc.py` | **Đạt:** `0,9197` zero-shot AUROC nhảy xuyên bộ sang *A. baumannii* gentamicin; đứng `#1` LL trên trượt thời gian cả 3 chi *Enterobacterales*. **Giới hạn:** Tập *A. baumannii* ban đầu chỉ có `90` mẫu đọc chính xác (`91%` kiểm duyệt); trượt thời gian dài làm độ phủ *K. pn.* 2011–2016 tụt còn `83,1%`. |
| **`HBD`** | Fair ML (`class_weight=None` + `GBDT_on_ESM2`) & Độ nhạy | `6 / 10` | `verify_hbd.py` | **Đạt:** Thắng cả 5 đối chứng ML công bằng về LL (`p = 2,94×10⁻⁸` đến `0,021`), giảm VME `20–23×` (`2,12%` vs `41,7%–49,4%`); chứng minh cao nguyên độ nhạy phẳng (`SelfCoreDecouple` `5/5` giống hệt, `SelfTau` dải `16×`, `w_prog_ess` dải `7×`). |
| **`HBE`** | `QRDR/Porin` + `Abau6` CRAB + Bộ thứ 3 *P. aeruginosa* | `8 / 10` | `verify_hbe.py` | **Đạt:** `QRDR/Porin` tăng **`+0,404 nats` LL** tương lai *E. coli* 2013–22 và hạ CIP VME xuống **`0,00%`**; `SelfCoreDecouple` đạt tổng **`225/225 = 100%`** xuyên 4 chi / 3 bộ; đứng `#1` LL trên cả `Abau6` (`-0,9061`, `0,9045` carbapenem AUROC) và `Paer6` (`-1,4327`, thắng GBDT `30/30` `p = 1,86×10⁻⁹`, phủ `91,1%`). **Trượt/Giới hạn:** (1) Trên `Abau6`, hòa thống kê với `RF_Fair` (`p = 0,792`) và `EA` thấp hơn (`59,9%` vs `73,1%`) do cân bằng trọng số S/R bảo vệ đuôi; (2) Trên `Paer6`, trần cơ chế ngoài CDS (`oprD`, `Mex` efflux) giữ AUROC ở `0,755` (`< 0,902` của CRAB, đúng như dự đoán trước trong `HBE10`). |

---

## 3. Tóm tắt các Giới hạn Trung thực & Phạm vi Triển khai
1. **Không thay thế độc lập máy AST chuẩn FDA:** Chuẩn FDA yêu cầu `VME ≤ 1,5%` và `EA ≥ 90%` trên mọi thuốc; `UniMIC-ESM2` được định vị cho **giám sát dịch tễ bộ gen & phân tầng rủi ro có định lượng độ không chắc chắn**, đi kèm quy trình tái hiệu chuẩn định kỳ mỗi 50 chủng địa phương.
2. **Cơ chế ngoài vùng mã hóa protein (non-CDS):** Đột biến promoter (`ampC`, `ISAba1`) và điều hòa bơm ngược `Mex`/kênh `oprD` ở *P. aeruginosa* nằm ngoài chuỗi protein NDARO.
3. **Các kết quả âm đã báo cáo công khai:** Bất ổn hạt giống của attention mức axit amin (`blaCMY-2`), `Active_Hybrid` làm méo đuôi LL, họ `sul3` không chuyển giao zero-shot, và hòa `RF_Fair` trên `Abau6`.

---

## 4. Các Thư mục & Tệp Dư thừa Đã Dọn sạch khỏi Kho mã

Để kho mã nguồn gọn nhẹ, sạch sẽ và chỉ giữ đúng các thành phần phục vụ `UniMIC-ESM2`, kiểm toán `104/104` và hồ sơ nộp cuối kỳ, các thành phần cũ đã bị thay thế sau đây đã được xóa bỏ (toàn bộ bài học & kết quả thất bại đã được lưu vĩnh viễn ở Mục 1–2 ở trên):
* **Các thư mục mã nguồn thử nghiệm cũ (20 thư mục trong `code/`):** `gr2_audit`, `gr2_catalog`, `gr2_era` (435 tệp nháp cũ), `gr2_esm`, `gr2_full_catalog`, `gr2_gcn`, `gr2_geneset`, `gr2_graphfilter`, `gr2_identity`, `gr2_input_probe`, `gr2_lineage`, `gr2_loss_followup`, `gr2_query_recovery`, `gr2_readout`, `gr2_reads`, `gr2_reannot`, `gr2_residual`, `gr2_scaling`, `gr2_transfer`, các tệp phụ của `seqgraph_pipeline` (chỉ giữ duy nhất `code/seqgraph_pipeline/canon.py` phục vụ `hag_dac_trung.py`), và `144` script cũ không còn được gọi trong `code/gr2_mic/` (các script sinh slide nháp `build_deck114..130`, `chay_haa..hz`, v.v.).
* **Các thư mục hồ sơ/slide/phân tích cũ đã bị thay thế:** `archive/`, `data_doc_figs/`, `figures/`, `outputs/`, `report/` (bản cũ Giai đoạn 1), `reports/` (bản cũ Giai đoạn 1), `scripts/`, `slides/` (194 bộ slide nháp cũ), `structural/` (nhánh MD kết quả âm V256A), `submission_gr2/` (bản nộp GCN cũ), `.vscode/`.
* **Các tệp rời cũ ở thư mục gốc & kết quả nháp cũ trong `results/`:** `BAO_CAO_*`, `final_slide.pptx`, `GIAI_THICH_DU_AN.html`, `KET_QUA_DEM_*`, `KICH_BAN_THUYET_TRINH_*`, `TAI_LIEU_KY_THUAT_*`, `TOM_TAT_DU_AN_*`, `Trinh_bay_GCN_Salmonella.pptx`, `1-s2.0-S209580992500030X-mmc1.docx`, `README_UNIMIC.md` (đã gộp vào tệp này), `requirements.txt` (gộp vào `requirements_unimic.txt`), cùng toàn bộ các thư mục/tệp kết quả nháp không nằm trong chuỗi kiểm toán `soat_ban_thao_2.py` & `soat_ban_thao_3.py`.
* **Tất cả 21 tệp `README*.md` rải rác** đã được hợp nhất duy nhất vào tệp này (`RESEARCH_HISTORY_README.md`), chỉ giữ riêng `README.md` ở trang chính GitHub.

---

## 5. Cấu trúc Kho mã Sạch Hiện tại & Lệnh Kiểm toán Tự động

```text
adaptive_salmonella/
├── README.md                         # Giới thiệu dự án ở trang chính GitHub
├── RESEARCH_HISTORY_README.md        # Tệp README tổng hợp duy nhất (lịch sử + kết quả + thất bại)
├── requirements_unimic.txt           # Thư viện Python cần thiết
├── data/                             # Metadata ngoài phục vụ đối chiếu
├── code/
│   ├── gr2_mic/                      # 59 script lõi UniMIC-ESM2 (đã làm sạch comment: 1 dòng viết thường/hàm)
│   └── seqgraph_pipeline/canon.py    # Hàm chuẩn hóa tên gene cho hag_dac_trung.py
├── results/
│   ├── ban_thao_3_unimic/            # Bản thảo 3 Q1 (DOCX, Phụ lục, 7 hình, bảng CSV, HTML ôn bài)
│   ├── ban_thao_2_mic/               # Bản thảo 2 (được kiểm tra bởi soat_ban_thao_2.py)
│   ├── du_doan_tat_ca.csv            # Khóa cố định [993, 311]
│   └── mic_* / gr2_* / seqgraph_data # Các tập dữ liệu & 11 bộ verify_ha*.py của HAV–HBE
└── submission_final_unimic/          # Hồ sơ nộp Project cuối kỳ HUST SoICT (Báo cáo PDF/LaTeX + 2 bộ Slide)
```

### Chạy kiểm toán tự động toàn kho (`104/104 TAT CA KHOP`, ~20 giây CPU):
```bash
python code/gr2_mic/soat_ban_thao_3.py
```
