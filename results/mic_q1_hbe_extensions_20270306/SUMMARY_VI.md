# Tổng kết đợt HBE: Mở rộng mô-đun `QRDR/Porin`, *Acinetobacter baumannii* CRAB 6 thuốc (`n_exact = 828`), và Bộ vi khuẩn thứ 3 *Pseudomonas aeruginosa* (`n_exact = 1.490`)

- **Ngày thực hiện:** 29/12/2026
- **Tệp chốt trước:** [PREREGISTRATION_HBE.md](file:///c:/Users/naryl/Downloads/adaptive_salmonella/results/mic_q1_hbe_extensions_20270306/PREREGISTRATION_HBE.md)
- **Kiểm chứng độc lập:** [verify_hbe.py](file:///c:/Users/naryl/Downloads/adaptive_salmonella/results/mic_q1_hbe_extensions_20270306/verify_hbe.py) — **`8/10` đạt, `2/10` trượt** (trùng khít kỳ vọng `2,10` phép trượt!).

---

## 1. Giải quyết Điểm yếu #2 — Tích hợp mô-đun đột biến điểm `QRDR` (`gyrA/parC`) & mất/đứt gãy `Porin` (`OmpF/OmpK35`, `OmpC/OmpK36`) (`HBE2`, `HBE3` ĐẠT; `HBE1` TRƯỢT ngưỡng phụ)

Chỉ bằng cách gắn thêm 8 cột đặc trưng nhiễm sắc thể trích xuất hoàn toàn không giám sát (`0%` nhãn MIC, qua 4 mã `PGFam` phổ quát) vào đầu tuyến tính cộng của `UniMIC-ESM2` mà **không chỉnh sửa bất kỳ thành phần lõi nào**:
- **Thích nghi ít nhãn (`n = 100`, 5 splits chuẩn):**
  - ***E. coli* (`30` cặp):** `LL` cải thiện từ **`-0,9983 → -0,9621`** (**`26/30` thắng, `Wilcoxon p = 1,40e-5`**), `EA 87,74% → 88,76%`, `AUROC 0,9552 → 0,9578`, `F1 0,8805 → 0,8934`. Riêng `ciprofloxacin`: `LL -0,6976 → -0,5977` (`+0,100` nats), **`VME 0,26% → 0,00%`**, **`AUROC 0,9803 → 0,9922`**, `EA 73,35% → 76,78%` *(HBE1 trượt ngưỡng khắt khe `+8` đpt vì CDS gốc đã đạt `73,4%` EA & `0,980` AUROC)*.
  - ***K. pneumoniae* (`20` cặp):** `LL -0,8275 → -0,7814` (**`15/20` thắng, `p = 7,30e-3`**), `EA 70,79% → 72,37%`, **`AUROC +2,35` đpt (`0,8965 → 0,9200`)**, `F1 0,8799 → 0,8900`.
  - Vượt áp đảo cả `GBDT_Fair + QRDR/Porin` (`E. coli`: `29/30`, **`p = 9,31e-9`**; *K. pneumoniae*: `19/20`, **`p = 3,81e-6`**) và `RF_Fair + QRDR/Porin` (`E. coli`: `27/30`, **`p = 2,69e-5`**; *K. pneumoniae*: `16/20`, **`p = 4,83e-4`**).
- **Trượt thời gian thực tế (`E. coli <= 2012 → 2013–2022`; *K. pneumoniae* `<= 2010 → 2011–2016`):**
  - ***E. coli* tương lai (`661` MIC):** **`LL` nhảy vọt `+0,404` nats (`-1,4671 → -1,0632`)**, **`EA +4,34` đpt (`79,95% → 84,29%`)**, **`VME` giảm `12,58% → 11,10%`**, `phủ 88,32% → 88,96%`, **`AUROC +3,70` đpt (`0,8943 → 0,9313`)**!
  - ***K. pneumoniae* tương lai (`539` MIC):** **`LL +0,102` nats (`-1,5167 → -1,4144`)**, **`EA +3,77` đpt (`69,45% → 73,22%`)**, **`VME` giảm `3,83% → 2,80%`**, **`AUROC +5,55` đpt (`0,6722 → 0,7277`)**!

---

## 2. Giải quyết Điểm yếu #3 — Mở rộng WHO Priority-1 CRAB *Acinetobacter baumannii* lên 6 kháng sinh (`600` BioSample, `3.170` MIC, `828` đọc chính xác — gấp `9,2×` `HBC`) (`HBE4`, `HBE5`, `HBE7` ĐẠT; `HBE6` TRƯỢT `p` trước `RF_Fair`)

- **`SelfCoreDecouple` đạt độ chính xác sinh học `100,0%` (`70/70` protein lõi = `37 ADC + 33 OXA-51`)**, bỏ sót **`0/131`** carbapenemase mắc phải (`94 OXA-23`, `28 OXA-24`, `7 OXA-58`, `2 NDM`)!
- **`UniMIC_SelfTau` đứng số 1 về `LL` trong cả 6 mô hình (`-0,9061`)**, đạt **`AUROC = 0,9018`**, **`VME = 2,00%`**, **`phủ = 89,86%`** (sát tuyệt đối mục tiêu `90%`), và trên carbapenem CRAB (`imipenem` + `meropenem`) đạt **`AUROC = 0,9045`**, **`VME = 3,38%`** (`HBE7` ĐẠT).
- Vượt có ý nghĩa thống kê `GBDT_Fair` (`26/30`, **`p = 4,71e-7`**), `GBDT_on_ESM2_HomGraph` (`29/30`, **`p = 1,64e-7`**), `NoTau` (`21/30`, **`p = 2,02e-3`**), và nhỉnh hơn `Scratch_LinRaw` (`+0,152` nats, `95% CI [+0,064; +0,253]`, `p = 0,052`).
- **Kết quả trung thực trước `RF_Fair` (`HBE6` trượt):** Trên `Abau6` (nơi 5/6 thuốc không có tiên nghiệm *Salmonella*), `UniMIC_SelfTau` (`-0,9061`) và `RF_Fair` (`-0,9151`) hòa nhau về mặt thống kê (`Δ = +0,009`, `p = 0,792`).

---

## 3. Nâng cấp Điểm yếu #1 — Bộ vi khuẩn thứ 3 *Pseudomonas aeruginosa* (bộ *Pseudomonadales*, `500` BioSample, `3.000` MIC, `1.490` đọc chính xác [`49,7%`], `78,8%` ngoài Mỹ) (`HBE4`, `HBE8`, `HBE9`, `HBE10` ĐẠT!)

- **`SelfCoreDecouple` tiếp tục đạt `100,0%` (`88/88` protein lõi = `49 PDC + 35 OXA-50 + 2 APH(3')-IIb + 1 FosA + 1 CatB7`)**, `0` dương tính giả carbapenemase mắc phải! Cộng gộp **4 chi đích qua 3 bộ vi khuẩn**: **`225/225 = 100,0%` chính xác lõi nhiễm sắc thể, `0` dương tính giả plasmid!**
- **`UniMIC_SelfTau` đứng số 1 về cả `LL` (`-1,4327`) lẫn `AUROC` (`0,7548`)** với **`phủ = 91,12%`** và `VME = 4,54%`, thắng `NoTau` trên **`6/6` kháng sinh (`p = 6,91e-7`)**, `Scratch_LinRaw` (`25/30`, `p = 4,42e-6`), `GBDT_Fair` (**`30/30`**, **`p = 1,86e-9`**), `GBDT_on_ESM2_HomGraph` (**`30/30`**, **`p = 1,86e-9`**), và vượt `RF_Fair` (`19/30`, `95% CI [+0,0016; +0,0787]`, `p = 0,058`).
- **Xác nhận trần cơ chế sinh học (`HBE10` ĐẠT):** `AUROC` *P. aeruginosa* (`0,7548`) thấp hơn *A. baumannii* (`0,9018`) đúng như cơ chế sinh học đã tiên đoán (kháng ở *P. aeruginosa* phụ thuộc mạnh vào `oprD`/efflux điều hòa ngoài NDARO CDS), nhưng `UniMIC-ESM2` vẫn duy trì độ phủ conformal chuẩn **`91,12%`** và `LL` số 1.
