# Chốt trước đợt HAZ: Tách lõi–phụ kiện không cần loài nguồn (`SelfCoreDecouple`), Chuyển giao thích nghi Empirical-Bayes (`AdaptiveTransfer`), Chọn mẫu chủ động không nhãn (`Active_Hybrid + w_prog_ess`), và Kiểm định chuyển giao xuyên lục địa thực tế

Viết ngày 29/12/2026 (TRƯỚC mọi lần khớp hay đánh giá mô hình của đợt này). Không sửa tệp này sau khi chạy.

## Bối cảnh và bốn khoảng trống trực tiếp từ đợt `HAY`

Đợt `HAY` mở ra 4 câu hỏi dứt điểm để hoàn thiện toàn bộ kiến trúc chuyển giao xuyên chi:
1. **`HAY10` lộ lỗi cấu trúc của đồ thị ESM-2 huấn luyện từ đầu:** Khi không có loài nguồn để chạy `EvoCoreMask`, `Scratch_ESM2_HomGraph` gộp `blaEC` nhiễm sắc thể (`95,5%`) vào cùng cụm với `blaCMY-2` plasmid, làm EA *E. coli* `AUG`/`FOX` tụt còn `48,6%`/`60,4%` dù nó thắng `Scratch_LinRaw` trên `8/8` thuốc không xung đột. Cần cơ chế **tách lõi–phụ kiện hoàn toàn không cần loài nguồn (`SelfCoreDecouple`)**.
2. **`HAY7`–`HAY8` lộ chuyển giao âm nhẹ trên *K. pneumoniae* `AUG/FOX/CIP`:** Phạt neo cố định `λ_0 = 2,0` níu trọng số *Salmonella* ở những thuốc mà *K. pneumoniae* dùng carbapenemase mới (`blaKPC/NDM/OXA-48`), dù lại thắng lớn trên *E. coli* và *K. pneumoniae* `GEN`. Cần cơ chế **tự học cường độ chuyển giao theo từng thuốc (`AdaptiveTransfer`)**.
3. **Chọn mẫu bệnh phẩm thông minh trước khi nuôi cấy MIC:** Trong thực tế bệnh viện đã giải trình tự `~300` bộ gen nhưng chỉ đủ ngân sách đo MIC `20–50` chủng. Liệu **chọn mẫu chủ động không nhãn (`Active_Hybrid`)** kết hợp tái trọng số dịch phân bố **`w_prog_ess`** (đợt `HAW`) có vượt chọn ngẫu nhiên mà vẫn giữ bảo đảm phủ conformal?
4. **Chuyển giao xuyên lục địa & xuyên hệ thống phòng lab thực tế:** Đợt `HAY` dùng chia ngẫu nhiên trong loài; chưa kiểm chứng thích nghi `n_lab <= 100` chủng ở **châu lục A** rồi triển khai mù sang **châu lục B** (*E. coli* `Bắc Mỹ ↔ Châu Âu/Phi/Á`; *K. pneumoniae* `Châu Âu/Mỹ ↔ Đông Nam Á [Việt Nam + Thái Lan]`).

---

## Phương pháp chốt trước

### Phần 1 — Tách lõi–phụ kiện tự giám sát không cần loài nguồn (`SelfCoreDecouple`)
- Chỉ dùng ma trận nhúng `ESM-2 150M` và ma trận hiện diện protein **không gắn nhãn** `X_unlab` của loài đích (0% nhãn MIC, 0% loài nguồn, 0% tên gene):
  1. Chuẩn hóa tâm cosine trên các protein có mặt trong `X_unlab`.
  2. Định nghĩa tập **lõi chặt (`is_core`)**: mọi protein $u$ có **cụm alen chặt** ($\cos \ge \tau_{\text{tight}} = 0,97$) đạt tần suất hiện diện **`>= p_core = 0,80`** trong `X_unlab`.
  3. Trên đồ thị tương đồng rộng ($\tau_{\text{hom}} = 0,85$), **cắt toàn bộ cạnh nối giữa lõi và phụ kiện**: đặt $A_{\text{hom}}[u, v] = 0$ mỗi khi `is_core[u] != is_core[v]` (giữ nguyên cạnh tự thân và mọi cạnh phụ kiện–phụ kiện / lõi–lõi), rồi tính lại chuẩn hóa bậc $1/\sqrt{\deg}$.
- Kiểm chứng: (a) **Zero-shot (`n_lab = 0`, `w_prog_ess`)** trên *Salmonella* 10 serovar mới (`14.683` obs), *E. coli* (`2.944` obs), *K. pneumoniae* (`2.400` obs); (b) **Huấn luyện từ đầu (`Scratch_ESM2_Decoupled`)** so với `Scratch_ESM2_Raw` và `Scratch_LinRaw` tại `n_lab ∈ {20, 50, 100, 200}` (5 split phân tầng giống hệt `HAY`).

### Phần 2 — Chuyển giao thích nghi Empirical-Bayes (`AdaptiveTransfer`, 0% rò rỉ G0c)
- Dùng `SelfCoreDecouple` cho cả khối tương đồng *Salmonella* và khối protein mới xuất hiện trong `n_lab`.
- Xét 4 ứng viên sức neo tiên nghiệm $(\alpha_0, \lambda_0) \in \{(0,0;\, 1,0),\; (1,0;\, 0,5),\; (1,0;\, 2,0),\; (1,0;\, 8,0)\}$ với phạt $\frac{\lambda_0}{2}\|\beta_{\text{Sal}} - \alpha_0 \beta_{\text{Sal}}^{\text{prior}}\|_2^2 + \frac{1,0}{2}\|\beta_{\text{new}}\|_2^2$.
- **Lồng CV hai tầng không rò rỉ:** Bên trong mỗi tập huấn luyện gấp ngoài (5-fold OOF conformal trên `n_lab`), chọn $(\alpha_0^*, \lambda_0^*)$ tối đa hóa log-likelihood kiểm duyệt **3-fold inner CV** — tuyệt đối không chạm tập validation ngoài hay tập test. Sau đó chọn $(\alpha_0^*, \lambda_0^*)$ qua 3-fold CV trên toàn bộ `n_lab` để khớp mô hình cuối cùng dự báo tập test, và ghi lại phân bố $(\alpha_0^*, \lambda_0^*)$ được chọn cho từng loài & thuốc.

### Phần 3 — Chọn mẫu chủ động không nhãn (`Active_Hybrid`) + Khử lệch dịch phân bố (`w_prog_ess`) tại `n_lab ∈ {20, 50}`
- Hoàn toàn **KHÔNG dùng nhãn MIC** của nửa `pool_idx` để chọn `n_lab` chủng đem nuôi cấy:
  1. **50% ngân sách (phân tầng tiên lượng không nhãn):** Chia `pool_idx` theo phân vị của điểm rủi ro zero-shot $\eta_{\text{zs}}$ thành `n_lab / 2` khoảng; trong mỗi khoảng chọn chủng giàu protein phụ kiện (`~is_core`) nhất.
  2. **50% ngân sách (phủ tối đa cụm phụ kiện mới):** Chọn tham lam từng chủng tối đa hóa tổng trọng số protein phụ kiện chưa phủ $\sum_{p \in \text{acc}} w_p \mathbf{1}[X_{i,p}=1]$, cập nhật suy giảm $w_p \leftarrow 0,5\, w_p$ mỗi khi protein $p$ được phủ thêm (khởi tạo $w_p = 1 / \sqrt{\text{count}(p)}$).
- Huấn luyện `AdaptiveTransfer` trên `n_lab` chủng chọn chủ động và đánh giá hai bộ hiệu chuẩn conformal trên tập test cố định 50%:
  - **`Active_Unweighted`:** điểm lệch OOF 5-fold không trọng số.
  - **`Active_ProgESS`:** dùng chính **`w_prog_ess`** (`rho_min = 0,15`) tái trọng số điểm lệch OOF của `n_lab` chủng chọn chủ động về phân bố tiên lượng của tập test/pool chưa gắn nhãn.

### Phần 4 — Kiểm định chuyển giao xuyên lục địa thực tế (4 hướng thực địa)
- Giữ nguyên ranh giới địa lý thực tế (0% trộn lẫn chủng hai châu lục):
  1. *E. coli* **`NorthAmerica (USA+Canada) → Europe_Other (UK, DE, DK, ZW, FR...)`** (6 thuốc: `AUG, FOX, CHL, CIP, GEN, NAL`)
  2. *E. coli* **`Europe_Other → NorthAmerica`** (6 thuốc; `n_lab = min(100, n_src)`, tức `100` cho 5 thuốc và `96` cho `NAL`)
  3. *K. pneumoniae* **`Europe_Americas (UK, IT, GR, US, BR) → SE_Asia (Vietnam+Thailand)`** (4 thuốc: `AUG, FOX, CIP, GEN`)
  4. *K. pneumoniae* **`SE_Asia (Vietnam+Thailand) → Europe_Americas`** (4 thuốc: `AUG, FOX, CIP, GEN`)
- Với mỗi hướng, lấy ngẫu nhiên phân tầng `n_lab = min(100, n_src)` (TB 5 hạt giống) từ châu lục nguồn để thích nghi và đánh giá **MÙ 100%** trên toàn bộ châu lục đích, so sánh 4 nhánh: `ZeroShot_SelfDecouple`, `Scratch_LinRaw`, `AdaptiveTransfer_Unw`, và `AdaptiveTransfer_ProgESS` (dùng `w_prog_ess` tái trọng số OOF từ châu lục nguồn sang phân bố tiên lượng không nhãn của châu lục đích).

---

## Cổng kiểm kỹ thuật (G0)

- **G0a (tái lập `HAY`/`HAW`/`HAX`):** Khớp chính xác `0` sai khác `ESM2_150M_Raw` (*Salmonella* `46`, *E. coli* `23`, *K. pneumoniae* `634`) và trùng khớp `Scratch_LinRaw` / `Transfer_FineTune` trên đúng 5 split phân tầng giống `HAY`.
- **G0b (đạo hàm giải tích `< 1e-6`):** Kiểm khớp đạo hàm cho hàm mục tiêu `AdaptiveTransfer` (cả `α_0 = 0` lẫn `α_0 > 0`).
- **G0c (0% rò rỉ):** `SelfCoreDecouple` Phần 2/3 chỉ dùng `pool_idx` không nhãn (Phần 4 dùng bộ gen không nhãn châu lục đích cho nhánh triển khai `SelfCoreDecouple` + `w_prog_ess`, tuyệt đối 0% nhãn MIC đích); inner-CV và conformal OOF lồng chặt trong `ad_idx`.

---

## Mười dự đoán chốt trước (mỗi cái một độ tin %)

- **HAZ1** (tin 90) **`SelfCoreDecouple` (không cần loài nguồn) an toàn tuyệt đối trên *Salmonella* và tái tạo giải cứu zero-shot *E. coli*:** Trên *Salmonella* 10 serovar mới, `SelfCoreDecouple` cắt `0` cạnh và giữ nguyên `sot = 46`, `chac = 0,7214`, `cov62 = 0,9218`; trên *E. coli* (`n_lab = 0`, `w_prog_ess`), nâng `FOX chac >= 0,70`, `AUG chac >= 0,45`, `LL > -1,70`, phủ 6 thuốc `>= 0,77`, với `VME <= 0,08`.
- **HAZ2** (tin 85) **`SelfCoreDecouple` chữa dứt điểm sụp đổ `AUG/FOX` của `Scratch_ESM2` trên *E. coli*:** Tại `n_lab = 100` (5 split) trên *E. coli*, `Scratch_ESM2_Decoupled` nâng `EA` **amox-clav** thêm **`>= +0,20`** so với `Scratch_ESM2_Raw` (`0,486 → >= 0,686`) VÀ nâng `EA` **cefoxitin** thêm **`>= +0,15`** (`0,604 → >= 0,754`).
- **HAZ3** (tin 75) **Sau khi tách lõi, `Scratch_ESM2_Decoupled` vượt `Scratch_LinRaw` trên CẢ hai chi tại `n_lab = 50`:** Tại `n_lab = 50` (5 split), `Scratch_ESM2_Decoupled` đạt `LL` cao hơn `Scratch_LinRaw` trên **CẢ** *E. coli* (6 thuốc) lẫn *K. pneumoniae* (4 thuốc).
- **HAZ4** (tin 80) **`AdaptiveTransfer` tự phát hiện khoảng cách cơ chế sinh học qua $(\alpha_0^*, \lambda_0^*)$:** Trung bình `n_lab ∈ {50, 100}` (5 split), cường độ chuyển giao hiệu dụng $\mathbb{E}[\alpha_0^* \lambda_0^*]$ chọn bởi inner-CV trên ***E. coli*** lớn hơn trên ***K. pneumoniae* `AUG/FOX/CIP`**, VÀ trong *K. pneumoniae*, cường độ trên **`gentamicin`** lớn hơn trên **`AUG/FOX/CIP`**.
- **HAZ5** (tin 75) **`AdaptiveTransfer` triệt tiêu chuyển giao âm trên *K. pneumoniae*:** Trên *K. pneumoniae* trung bình `n_lab ∈ {50, 100, 200}`, `AdaptiveTransfer` đạt `LL` cao hơn `Transfer_FineTune` cố định (`λ_0 = 2,0`), VÀ tại `n_lab = 100` & `200` cách `Scratch_ESM2_Decoupled` không quá `0,015` nats (hoặc vượt), với `VME <= 0,03` và `cov >= 0,90`.
- **HAZ6** (tin 80) **`AdaptiveTransfer` giữ trọn ưu thế chuyển giao dương trên *E. coli*:** Trên *E. coli*, `AdaptiveTransfer` vượt CẢ `Scratch_ESM2_Decoupled` lẫn `Scratch_LinRaw` về `LL` và `EA` tại cả `n_lab = 20` lẫn `n_lab = 100`, đồng thời đạt `EA >= 0,88` và `VME <= 0,05` tại `n_lab = 100`.
- **HAZ7** (tin 65) **Chọn mẫu chủ động không nhãn (`Active_Hybrid`) cải thiện `LL` so với chọn ngẫu nhiên ở cực ít nhãn (`n_lab = 20`):** Với `AdaptiveTransfer` tại `n_lab = 20` (5 split), `Active_Hybrid` đạt `LL` giữ lại cao hơn chọn ngẫu nhiên trên **CẢ** *E. coli* lẫn *K. pneumoniae*.
- **HAZ8** (tin 65) **Ở `n_lab = 50`, `Active_Hybrid + w_prog_ess` giữ phủ danh nghĩa khi có dịch phân bố chọn mẫu:** Tại `n_lab = 50` (5 split), `Active_Hybrid` đạt `LL` cao hơn chọn ngẫu nhiên trên ít nhất 1 loài và không giảm quá `0,05` nats ở loài còn lại, ĐỒNG THỜI `Active_ProgESS` giữ độ phủ hai phía **`>= 0,88`** trên CẢ *E. coli* lẫn *K. pneumoniae*.
- **HAZ9** (tin 75) **Thích nghi `n_lab <= 100` chủng ở châu lục A chuyển giao tốt sang châu lục B:** Trung bình trên cả **4 hướng xuyên lục địa thực tế**, `AdaptiveTransfer_ProgESS` vượt `ZeroShot_SelfDecouple` ít nhất **`+0,50` nats** về `LL`, vượt `Scratch_LinRaw` về cả `LL` lẫn `EA`, và giữ trung bình `VME <= 0,08`.
- **HAZ10** (tin 65) **`w_prog_ess` bảo vệ độ phủ dưới dịch phân bố xuyên lục địa thực tế:** Trên 4 hướng xuyên lục địa, `AdaptiveTransfer_ProgESS` đạt độ phủ tối thiểu (hướng khó nhất trong 4 hướng) **`>=`** `AdaptiveTransfer_Unw`, độ phủ trung bình 4 hướng **`>= 0,88`**, và trung bình `VME <= 0,08`.

Dự báo số lần trượt: `0,10 + 0,15 + 0,25 + 0,20 + 0,25 + 0,20 + 0,35 + 0,35 + 0,25 + 0,35 = 2,45` trên 10 phép thử thật (độ tin trung bình `75,5%`).
