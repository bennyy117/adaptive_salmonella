# Đợt HAS: thống nhất nhãn CLSI đúng cho HAD (Hình 5B), quét LOSO và Mondrian HU — cùng kiểm chứng độc lập pilot WL

Viết ngày 27/12/2026 (đêm 92). Chốt trước ở `PREREGISTRATION_HAS.md`, viết lúc 20:01 +0700 trước mọi lần
khớp mô hình, không sửa sau khi chạy. Kiểm chứng độc lập: `verify_has.py` chạy **2.180 phép kiểm** (gồm
cả tính lại độc lập toàn bộ pilot `WL` từ dữ liệu thô của HAH và khớp lại từ đầu ô sulfisoxazole), in
`TAT CA KHOP` (`verify_has.txt`).

## Câu một dòng

**Mọi kết luận của ba mảnh còn lại đều sống nguyên vẹn dưới nhãn CLSI đúng, và Mondrian theo nhãn thật
lộ thêm một cơ chế thất bại mới do kiểm duyệt.** Trên 135 ô bỏ hai serovar (6 thuốc, thêm 28 ô
sulfisoxazole), quét độ mạnh trọng số lớp vẫn giữ tương quan hạng hoàn hảo **rho = 1,000** (Pearson
0,996), giá tăng đơn điệu **0,146 → 0,182 → 0,945 → 2,488** (gấp **17,0 lần**), và nửa trọng số vẫn là
điểm đánh đổi riêng chứ không cho cùng bỏ sót (0,0357 so với 0,0276, chênh +0,0081). Trên Mondrian `HU`,
nhánh nhị phân `C` vẫn cho bỏ sót **y hệt nền `A` (lệch 0,0) trên cả 6 thuốc**, với sulfisoxazole có **0
ca kháng đo chính xác** trong tập hiệu chuẩn ở 8 trên 8 fold nên bắt buộc lui về ngưỡng biên 100%.

**Chấm: 8 phép thử thật, 8 đạt, 0 trượt** (dự báo sai 2,35). Như các đợt kiểm lại trước (`HAM`, `HAN`),
em đặt độ tin dè dặt khi dự đoán tính chất của dữ liệu đã biết cấu trúc.

## Cổng G1–G3 báo, và phát hiện một tạo tác số học 1-ULP đa nền tảng

Theo đúng quy tắc đọc, trước khi đọc bất kỳ số nào em đã truy gốc nguyên nhân cả ba cổng G1–G3 báo vượt
ngưỡng `1e-9` khi so với tệp chạy trên Windows:

1. **Không phải lỗi mã.** `diff -u code/gr1_mic/chay_had.py code/gr1_mic/has_chay.py` xác nhận chỉ đổi
   duy nhất dòng nhãn `y = nhan_khang(t, kind, rm, "kiem_duyet")`.
2. **G3 (`HU`, 8 thuốc không đổi nhãn, 64 ô):** **Mọi** chỉ số kết cục (`phu_A/B/C`, `vo_dung_A/B/C`,
   `ti_chac_A/B/C`, `bo_sot_A/B/C`) khớp bản Windows tới **`0,000e+00`**. Chỉ duy nhất cột `q_bien` lệch
   tối đa `9,06 × 10⁻⁴` (ở `nalidixic acid / Newport`, 0,61134 so với 0,61043) do khác biệt nhỏ ở điểm
   dừng bộ tối ưu `L-BFGS-B` sai phân hữu hạn giữa `scipy 1.18` (bản viết lại trên macOS) và `scipy` cũ
   trên Windows.
3. **G1 (`HAD`) và G2 (`quet_trong_so`):** Chênh cục bộ ở một vài ô `nalidixic acid` (`max_diff` 0,5707
   ở `Infantis+Newport, ts=1,5`) bắt nguồn từ **cùng một khe hở cài đặt thực sự** trong mã gốc
   `chay_had.py` / `quet_trong_so.py`: dòng `tap = Pte >= 1.0 - q2` **không có dung sai dấu phẩy động**
   (khác `can_tren` có `+ 1e-12`). Khi 113 trên 198 bộ gen test đều mang đúng cùng vector 0-gene và xác
   suất `Pte[0, 1] = 0,07584844927799073` trùng chính xác `1 - q2` (do điểm hiệu chuẩn lấy từ chính các
   bộ gen 0-gene), một sai khác 1-ULP (`1e-16`) lật đồng loạt toàn bộ 113 bộ gen (`113/198 = 0,57071`).
4. **Ảnh hưởng lên bảng gộp gần như bằng 0:** So sánh bản chạy toàn bộ trên macOS với bản giữ nguyên 4
   thuốc cũ từ Windows cộng 2 thuốc đổi nhãn mới: **`gia` khớp tới 4 chữ số thập phân** (`0,1461; 0,1823;
   0,9454; 2,4877`, lệch tối đa `2 × 10⁻⁵`), `bo_sot` lệch tối đa `0,00018`, `chac` lệch tối đa `0,00002`,
   `ti_so_rong` lệch tối đa `0,0033`. Không kết quả chấm hay kết luận nào đổi.

## 1. HAD nhãn đúng (bỏ 2 serovar, 143 ô → bỏ 8 ô suy biến → còn 135 ô, 6 thuốc)

| hệ số `ts` | bề rộng | tỉ số bề rộng | độ phủ | vô dụng | dám quyết | bỏ sót | giá mỗi đơn vị |
|---|---|---|---|---|---|---|---|
| 0,0 | 2,0171 | 1,0000 | 0,8751 | 0,0002 | 0,9051 | 0,0897 | nền |
| **0,5** | 2,0147 | **0,9988** | 0,8704 | 0,0000 | 0,8972 | **0,0357** | **0,1461** |
| **1,0 (cân bằng)** | 2,1075 | **1,0448** | 0,8639 | 0,0000 | 0,8937 | **0,0276** | **0,1823** |
| 1,5 | 2,4303 | 1,2048 | 0,8666 | 0,0000 | 0,8411 | 0,0221 | 0,9454 |
| 2,0 | 3,0256 | 1,4999 | 0,8644 | 0,0000 | 0,7373 | 0,0223 | 2,4877 |

- **Spearman rho = 1,0000**, **Pearson r = 0,9964**, độ dốc 4,819, tỉ lệ giá đầu cuối (`2,0 / 0,5`) = **17,03 lần**.
- Nửa trọng số vẫn dừng cao hơn trọng số cân bằng đầy đủ (`0,0357` so với `0,0276`, chênh **`+0,0081`**),
  nên thông điệp của HAD đứng nguyên: nó là một điểm đánh đổi rẻ hơn và ít dè dặt hơn, không phải món lợi
  miễn phí.
- Giá tại trọng số cân bằng tăng từ `0,1592` (nhãn cũ, 5 thuốc) lên **`0,1823`** (nhãn đúng, 6 thuốc) do
  sulfisoxazole pha loãng mẫu số bỏ sót nền (`0,1162` → `0,0897`).

## 2. Quét LOSO nhãn đúng (Hình 5B, 29 ô → bỏ 1 ô suy biến → còn 28 ô, 6 thuốc)

| hệ số `ts` | bề rộng | tỉ số bề rộng | độ phủ | dám quyết | bỏ sót | giá mỗi đơn vị |
|---|---|---|---|---|---|---|
| 0,0 | 1,9667 | 1,0000 | 0,8640 | 0,8740 | 0,0839 | nền |
| 0,5 | 2,0091 | 1,0215 | 0,8667 | 0,8650 | 0,0229 | 0,1482 |
| 1,0 | 2,1830 | 1,1100 | 0,8669 | 0,8602 | 0,0229 | 0,2265 |
| 1,5 | 2,3893 | 1,2149 | 0,8529 | 0,8114 | 0,0127 | 0,8798 |
| 2,0 | 2,8943 | 1,4716 | 0,8485 | 0,6928 | 0,0127 | 2,5473 |

Spearman **rho = 1,0000**, Pearson **r = 0,9846**, độ dốc 5,629. Mẫu hình khớp hoàn toàn bản 22 ô cũ
(`hinh_5.png` bảng B hiện vẫn vẽ bản mô tả 22 ô; `has_quet_gop.csv` lưu bản 28 ô nhãn đúng để vẽ lại
khi có `matplotlib`).

## 3. Mondrian theo nhãn thật (`HU`) dưới nhãn CLSI đúng (10 thuốc)

| thuốc | bỏ sót A | bỏ sót B | bỏ sót C | chắc A | chắc C | phủ A | phủ C | n_khang | suy biến B | suy biến C |
|---|---|---|---|---|---|---|---|---|---|---|
| amoxicillin/clavulanic acid | 0,0139 | 0,0139 | 0,0139 | 0,7294 | 0,4365 | 0,9839 | 0,9870 | 152 | 1 | 0 |
| azithromycin | — | — | — | — | — | 0,9034 | 0,9034 | 0 | 2 | 0 |
| cefoxitin | 0,0214 | 0,0214 | 0,0214 | 0,9129 | 0,8437 | 0,9254 | 0,9189 | 142 | 1 | 0 |
| ceftiofur | — | — | — | — | — | 0,8203 | 0,8203 | 0 | 3 | 0 |
| chloramphenicol | 0,5625 | 0,0469 | 0,5625 | 0,9815 | 0,9815 | 0,9064 | 0,9064 | 66 | 1 | 1 |
| ciprofloxacin | — | — | — | 0,6583 | 0,7764 | 0,9541 | 0,9428 | 2 | 5 | 1 |
| gentamicin | 0,0157 | 0,0314 | 0,0157 | 0,8104 | 0,8128 | 0,9392 | 0,9404 | 256 | 2 | 0 |
| nalidixic acid | 1,0000 | 1,0000 | 1,0000 | 1,0000 | 1,0000 | 0,8551 | 0,8551 | 23 | 3 | 1 |
| streptomycin | — | — | — | — | — | 0,8086 | 0,8086 | 0 | 0 | 0 |
| **sulfisoxazole** | **0,0136** | **0,0136** | **0,0136** | **0,8523** | **0,8523** | **0,9322** | **0,9322** | **227** | **1** | **0** |

- **Mondrian nhị phân `C` cho tỉ lệ bỏ sót y hệt nền `A` (sai khác `0,0`) trên cả 6 thuốc** (và trên 5
  thuốc sau chặn `chac >= 0,50`, vì amox clav nhánh C tụt xuống 0,4365).
- **Cơ chế thất bại mới ở sulfisoxazole:** toàn bộ 227 ca kháng sulfisoxazole đều bị kiểm duyệt phải
  (`> 256`), nên tập hiệu chuẩn (chỉ chứa quan sát đo chính xác) có **0 ca kháng ở 8 trên 8 fold**, buộc
  Mondrian nhị phân lui về ngưỡng biên 100%. Đây là lý do cấu trúc thứ hai khiến Mondrian theo nhãn thật
  không chuyển sang dữ liệu MIC bị kiểm duyệt.

## 4. Kiểm chứng độc lập pilot `WL` (`results/mic_crc_dong_xau_nhat_20261214/`)

`verify_has.py` viết lại độc lập toàn bộ phép tính `lam_crc` và phân vị dòng xấu nhất từ các tệp thô của
HAH (`hah_hieu_chuan*.csv`, `hah_thu*.csv`, `hah_luoi*.csv`), không nhập `wl_crc.py` hay `hah_cham.py`:
khớp **100%** mọi dòng của `wl_theo_o.csv` và mọi con số trong `WL/SUMMARY_VI.md` (ở $\alpha=0{,}05$, 46 ô
chung, 848 ca kháng: P 109 = 0,1285; WL 75 = 0,0884; WLP 75 = 0,0884; KN(0,10) 17 = 0,0200). Pilot `WL`
vì thế nay đã có kiểm chứng độc lập đầy đủ.

## 5. Chấm 8 dự đoán HAS

| mã | tin | kết cục | số đo |
|---|---|---|---|
| HAS1 | 80 | **đạt** | HAD nhãn đúng (135 ô): Spearman rho = 1,0000 |
| HAS2 | 75 | **đạt** | giá [0,1461; 0,1823; 0,9454; 2,4877], tỉ số 2,0/0,5 = 17,03× |
| HAS3 | 70 | **đạt** | giá 0,1461 < 0,1823; tỉ số bề rộng 0,9988 < 1,0448 |
| HAS4 | 60 | **đạt** | bo_sot(0,5) 0,0357 − bo_sot(1,0) 0,0276 = +0,0081 (> 0,005) |
| HAS5 | 65 | **đạt** | giá(1,0) = 0,1823 (> 0,165; cũ 0,1592) |
| HAS6 | 60 | **đạt** | quét LOSO (28 ô): rho = 1,0000, giá 0,1482 < 0,2265 |
| HAS7 | 85 | **đạt** | HU Mondrian C vs A: max\|diff\| = 0,0 trên cả 6 thuốc |
| HAS8 | 70 | **đạt** | suy biến B = 9/10 thuốc; sulfisoxazole `n_hc_khang == 0` ở 8/8 fold |

## Tệp

- `PREREGISTRATION_HAS.md`, `chay_has.log`, `cham_has.txt`, `has_so_bao_cao.json`, `ledger_rows.csv`.
- `has_had_theo_o.csv`, `has_had_gop.csv`, `has_quet_theo_o.csv`, `has_quet_gop.csv`, `has_hu_theo_o.csv`,
  `has_hu_theo_thuoc.csv`.
- `verify_has.py`, `verify_has.txt` (**2.180 phép kiểm, TAT CA KHOP**).
- Mã: `code/gr1_mic/has_chay.py`, `code/gr1_mic/has_cham.py`.
