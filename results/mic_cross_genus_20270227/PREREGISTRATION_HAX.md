# Chốt trước đợt HAX: Kiểm định ngoài mù Xuyên chi vi khuẩn & Xuyên phòng thí nghiệm (*Salmonella* → *Escherichia coli* & *Klebsiella pneumoniae*, KHÔNG huấn luyện lại)

Viết ngày 29/12/2026 (TRƯỚC mọi lần khớp hay đánh giá mô hình của đợt này). Không sửa tệp này sau khi chạy.

## Mục tiêu khoa học

Tấn công trực diện **hạn chế nghiêm trọng nhất còn lại (#1)** trong Bản thảo 2 (*"ngoại tuyến về dòng nhưng vẫn cùng một loài Salmonella và cùng chương trình giám sát/bảng đo"*), đồng thời kiểm tra giới hạn thực sự của hai đột phá lớn nhất từ `HAV`/`HAW` (**Đồ thị tương đồng tiến hoá ESM-2 không cần danh mục** và **Trọng số Conformal trên không gian tiên lượng kèm sàn ESS `w_prog_ess`**) dưới phép dịch chuyển phân bố khắc nghiệt nhất trong vi sinh lâm sàng: **chuyển sang HAI CHI VI KHUẨN HOÀN TOÀN KHÁC và PHÒNG THÍ NGHIỆM / QUỐC GIA / CHUẨN ĐO KHÁC với 0% huấn luyện lại**:

1. **Tập huấn luyện & hiệu chuẩn cố định (0% dữ liệu ngoài *Salmonella*):** Toàn bộ mô hình và điểm hiệu chuẩn chéo dòng chỉ được khớp **đúng một lần trên 8 serovar *Salmonella* (`1.677` bộ gen)**, hoàn toàn không chạm *E. coli* hay *K. pneumoniae*.
2. **Tập kiểm định ngoài mù (đã lọc sạch `Laboratory Method`, `mg/L`, loại bỏ hoàn toàn `184` bản ghi `Disk diffusion`, loại cặp mâu thuẫn và trùng BioSample):**
   - ***Escherichia coli* (taxon `562`):** `600` bộ gen, **`2.944` quan sát MIC pha loãng** (`1.668` đo chính xác trên `6` thuốc đạt `>= 20` đọc chính xác, `901` ca kháng CLSI trên 7 thuốc); **`2.006/2.944` (`68,1%`) ngoài Hoa Kỳ** (Canada, Anh, Đức, Đan Mạch, Zimbabwe), trộn chuẩn **CLSI (`1.564`) + EUCAST (`851`)**.
   - ***Klebsiella pneumoniae* (taxon `573`, đúng loài của báo cáo GR1 ban đầu!):** `600` bộ gen, **`2.400` quan sát MIC pha loãng** (`935` đo chính xác trên `4` thuốc đạt `>= 20` đọc chính xác, `1.580` ca kháng CLSI trên 5 thuốc — tỷ lệ kháng bệnh viện MDR `44%–88%`); **`2.336/2.400` (`97,3%`) ngoài Hoa Kỳ** (Việt Nam `1.092`, Anh `752`, Thái Lan `296`, Ý `104`, Hy Lạp `84`), đa phương pháp (`MIC`, `Agar dilution`, `Broth dilution`, `VITEK 2`) và chuẩn **EUCAST (`1.152`) + CLSI (`156`)**.
   - **Kho protein hoàn toàn mới:** **`183` protein RefSeq NDARO chưa từng xuất hiện ở BẤT KỲ bộ gen nào trong toàn bộ 18 serovar *Salmonella*** (`1.281` cặp `(thuốc, protein mới)`, trong đó `64` cặp nhân quả theo chú giải NCBI — bao gồm `blaEC` nhiễm sắc thể *E. coli*, `catB`, `aac(3)-II` `WP_000557452.1`, `gyrA`/`parC` *E. coli*, `aac(6')-Ib-cr`, `qnrB` mới).
3. **Các nhánh so sánh trực tiếp (đều huấn luyện thuần trên 8 serovar *Salmonella*):**
   - `HAT_A` (30 họ thủ công `P1a`, với `w_raw`, `w_unweighted`, `w_prog_ess`).
   - `Lin179_Raw` (rời rạc 179 protein *Salmonella*, hoàn toàn mù với `183` protein mới — với `w_prog_ess`).
   - `ShufESM2_150M` (đối chứng âm xáo trộn AA trên `ESM-2 150M`, `τ = 0,85` — với `w_prog_ess`).
   - `Kmer3_HomGraph` (đồ thị tương đồng 3-mer TF-IDF `τ = 0,30` phủ cả `179 + 183 = 362` protein — với `w_prog_ess`).
   - **`ESM2_35M_HomGraph` (`τ = 0,85`)** và **`ESM2_150M_HomGraph` (`τ = 0,85` và `τ_null` tự động)** phủ trọn `362` protein (100% không cần danh mục thuốc–allele hay họ `P1a`) dưới `w_unweighted`, `w_raw` (`w30`), `w_prog`, và **`w_prog_ess`** (`ρ_min = 0,15`).
   - **Khám phá zero-shot trên 183 protein xuyên chi mới:** `ESM2_Mean_ChemBERTa` (35M & 150M) vs `ESM2_ShufSeq_ChemBERTa` và `ESM2_ResCrossAttn` (35M, 100% không dùng danh mục thuốc).
   - **Ghép tầng quyết định (`+ quy tắc alB`)** và **phân tầng xuyên phòng thí nghiệm/quốc gia** (`USA` vs `Non-USA`, `CLSI` vs `EUCAST` trong *E. coli*; `Vietnam` vs `UK` vs `Thailand` trong *K. pneumoniae*).

## Cổng kiểm kỹ thuật (G0)

- **G0a (không dữ liệu rò rỉ xuyên chi):** Kiểm khẳng định 0 giao giữa tập `genome_id` huấn luyện *Salmonella* và 1.200 bộ gen kiểm định *E. coli* / *K. pneumoniae*, và 0 giao giữa `179` protein *Salmonella* và `183` protein mới.
- **G0b (tính sạch dữ liệu):** `0` bản ghi không phải `Laboratory Method`, `0` bản ghi `Disk diffusion`, `0` cặp `(genome_id, antibiotic)` trùng lặp trong bảng đánh giá `5.344` dòng.
- **G0c (sàn ESS):** Mọi lô `w_prog_ess` đều thoả `Kish/n >= 0,15 - 1e-6`.

## Mười dự đoán chốt trước (mỗi cái một độ tin %)

- **HAX1** (tin 75) **Khám phá zero-shot xuyên chi trên 183 protein hoàn toàn mới (`1.281` cặp, `64` nhân quả):** Huấn luyện thuần trên *Salmonella* không dùng danh mục thuốc, cả `ESM2_ResCrossAttn` (35M) VÀ `ESM2_Mean_ChemBERTa` (35M) đều đạt `ZS_new183_AUROC >= 0,75`, VÀ `ESM2_Mean_ChemBERTa` vượt đối chứng xáo AA `ESM2_ShufSeq_ChemBERTa` ít nhất **`+0,10` AUROC**.
- **HAX2** (tin 75) **Đồ thị tương đồng ESM-2 150M vượt trội rời rạc và đối chứng xáo trên *E. coli* (`901` R):** Trên *E. coli* (`w_prog_ess`), `ESM2_150M_HomGraph (τ=0,85)` bỏ sót ít hơn `Lin179_Raw` ít nhất **`100` ca** VÀ ít hơn `ShufESM2_150M`.
- **HAX3** (tin 70) **Chuyển giao cơ chế plasmid trên gentamicin *E. coli* (`181` R, gồm 40 chủng mang `aac(3)-II` `WP_000557452.1` chưa từng thấy ở *Salmonella*):** `ESM2_150M_HomGraph (w_prog_ess)` cắt ít nhất **`50%`** số ca bỏ sót gentamicin so với `Lin179_Raw (w_prog_ess)` VÀ đạt gentamicin `VME < 0,15`.
- **HAX4** (tin 70) **Dự báo trước giới hạn sinh học do điều hoà biểu hiện (`blaEC` nhiễm sắc thể ở *E. coli*):** Do `blaEC` nhiễm sắc thể (>400/600 chủng *E. coli*) đồng đẳng cấu trúc với `blaCMY-2` plasmid nhưng biểu hiện nền thấp ở chủng nhạy, `ESM2_150M_HomGraph (τ=0,85, w_prog_ess)` sẽ bị giảm mạnh tỉ lệ gọi chắc nhạy trên **cefoxitin *E. coli*** xuống **`< 0,35`**, thấp hơn `Lin179_Raw (w_prog_ess)` ít nhất **`0,25`**.
- **HAX5** (tin 70) **Biên vỡ thật của bảo đảm độ phủ khi nhảy sang *K. pneumoniae* bệnh viện MDR:** Trên các thuốc có `>= 20` đọc chính xác (`6` thuốc *E. coli* vs `4` thuốc *K. pneumoniae*), độ phủ hai phía trung bình của `ESM2_150M_HomGraph (w_prog_ess)` trên ***E. coli* cao hơn *K. pneumoniae***, VÀ độ phủ trên ***K. pneumoniae* tụt xuống dưới mức danh nghĩa `0,90`**.
- **HAX6** (tin 65) **Trọng số `w_prog_ess` vẫn hơn không trọng số (`w_unweighted`) dưới dịch chuyển xuyên chi:** Trên toàn bộ `10` ô phủ xuyên chi (`6` *E. coli* + `4` *K. pneumoniae*), `ESM2_150M_HomGraph` với `w_prog_ess` đạt độ phủ hai phía trung bình cao hơn `w_unweighted` VÀ giữ trung vị `Kish >= 0,15` trên cả `12` lô `(loài × thuốc)`.
- **HAX7** (tin 65) **Lợi thế đồng đẳng xa xuyên chi của ESM-2 so với 3-mer:** Trên tổng hợp toàn bộ hai chi mới (`5.344` quan sát, `2.481` R, `w_prog_ess`), `ESM2_150M_HomGraph (τ=0,85)` bỏ sót ít ca kháng hơn `Kmer3_HomGraph (τ=0,30)`.
- **HAX8** (tin 70) **Chuyển giao sang *K. pneumoniae* (`1.580` R, `97,3%` ngoài Mỹ — Việt Nam/Anh/Thái Lan):** Dù là chi vi khuẩn khác hẳn, `ESM2_150M_HomGraph (w_prog_ess)` vẫn bỏ sót ít hơn `Lin179_Raw (w_prog_ess)` trên toàn bộ *K. pneumoniae* VÀ giữ gentamicin `VME < 0,25` (cứu đồng dạng `WP_000557452.1` ở 91 chủng *K. pneumoniae*).
- **HAX9** (tin 70) **Độ bền xuyên quốc gia / xuyên chuẩn phòng thí nghiệm bên trong *E. coli*:** Với `ESM2_150M_HomGraph (w_prog_ess)`, chênh lệch VME giữa nhóm *E. coli* ngoài Hoa Kỳ (`2.006` quan sát, nhiều EUCAST) và nhóm Hoa Kỳ (`938` quan sát) không vượt quá `0,10` (`|VME_nonUS - VME_US| <= 0,10`).
- **HAX10** (tin 70) **Ghép tầng quyết định (`+ quy tắc alB`) vẫn tăng độ an toàn ngay cả xuyên chi:** Trên **cả** *E. coli* lẫn *K. pneumoniae*, `ESM2_150M_HomGraph (w_prog_ess) + quy tắc` bỏ sót ít hơn chính `ESM2_150M_HomGraph (w_prog_ess)` đứng một mình VÀ ít hơn `HAT_A (w_prog_ess)` đứng một mình.

Dự báo số lần trượt: `0,25 + 0,25 + 0,30 + 0,30 + 0,30 + 0,35 + 0,35 + 0,30 + 0,30 + 0,30 = 3,00` trên 10 phép thử thật (độ tin trung bình `70,0%`).

## Quy tắc đọc

- Đây là phép kiểm **ngoại tuyến về cả chi vi khuẩn lẫn nguồn phòng thí nghiệm/quốc gia/chuẩn đo** với `0%` tinh chỉnh lại trên dữ liệu mới.
- Ghi nhận thẳng thắn cả ba kết cục sinh học: (i) những cơ chế plasmid/đồng đẳng bảo tồn nào chuyển giao tốt từ *Salmonella* sang *E. coli* & *K. pneumoniae* nhờ ESM-2; (ii) nơi nào **sinh học điều hoà biểu hiện (`blaEC`) hoặc cơ chế đặc thù loài (`porin/carbapenemase/catB` ở *K. pneumoniae*)** làm mô hình trình tự hoặc độ phủ conformal bị phá vỡ; và (iii) liệu trọng số tiên lượng `w_prog_ess` có giữ vững độ ổn định xuyên quốc gia/xuyên chuẩn đo tốt hơn không trọng số và `w_raw` hay không.
