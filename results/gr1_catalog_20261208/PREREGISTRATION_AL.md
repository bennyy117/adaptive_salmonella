> **Đính chính đêm thứ năm (08/12/2026):** câu ở dòng 28 rằng nhóm `kieu_hinh` có 75,9 phần trăm là
> dự đoán của mô hình **sai** (xem đính chính đầu `PREREGISTRATION_AK.md`); nhánh "chỉ ô MIC" vẫn là
> một phép phân nhóm hợp lệ, chỉ có lý do là sai. Và kiểm toán độc lập tìm ra rằng kết quả của AL1,
> AL2, AL4, AL5 đã nằm sẵn trong `part_k_console.txt` và `k1_loso_cells.csv` (đợt K, 01:43) trước
> khi tệp này được viết (16:06). Bốn dự đoán ấy không phải phép thử mới; chỉ AL3 là đo mới.

# Chốt trước, đợt AL: danh mục sửa có khớp quá vào cohort đã dò ra nó không (08/12/2026)

## Chuyện gì đang treo

Sản phẩm của cả dự án là **danh mục sửa**: `K.revise(K.audit(Xe, Ye, FAM_DRUG), FAM_DRUG)`. Mọi
con số của luật trong mọi deck đều dùng nó. Bốn dòng nó đổi so với danh mục gốc: bỏ `blaHERA` khỏi
`AXO`, bỏ `gyrA` khỏi `CIP`, bỏ `aph` khỏi `GEN`, thêm `ant` vào `GEN`.

Bốn dòng ấy được dò ra **trên cohort ngoài**, rồi được chấm **trên cohort ngoài**. Không ai trong
dự án hỏi xem thủ tục dò ấy có khái quát hóa không. Đây là chỗ hở lớn nhất còn lại, vì nếu bốn
dòng kia chỉ là nhiễu của vài serovar thì mọi con số của luật ở cohort ngoài đều lạc quan.

Cohort nội bộ **không** nằm trong phép dò, nên các con số nội bộ (gồm cả 0,0046 của đợt AH) đã là
ngoài mẫu đối với phép sửa. Đợt này đo chỗ còn lại: cohort ngoài.

## Định nghĩa, chốt trước khi chạy

- **Danh mục gốc** = `cat.CN.FAM_DRUG`, không đụng vào.
- **Danh mục sửa trong mẫu** = dò trên toàn bộ cohort ngoài rồi sửa. Đây là cái đang dùng.
- **Danh mục sửa bỏ một serovar** = với mỗi serovar S trong tám serovar, dò trên cohort ngoài
  **trừ S** rồi sửa, rồi chấm **trên S**. Không bộ gen nào của S tham gia vào phép dò ra danh mục
  dùng để chấm nó.
- **Ngưỡng dò** giữ nguyên: `N_MIN` 10, `P_SAI` 0,25, `P_THIEU` 0,75, `P_NEN` 0,25.
- **Chấm** = đếm ô bỏ sót và ô báo nhầm trên mười thuốc, gộp, đúng như `cat.score`.
- **Phép dò độc lập trên cohort nội bộ** = chạy `audit` trên 1.167 bộ gen Typhimurium với nhãn nội
  bộ, xem nó đề nghị những dòng nào. Cohort này rời hẳn cohort ngoài.
- **Nhánh phụ**: chấm lại chỉ trên các ô có nguồn nhãn `MIC` (xem đợt AK), vì nhóm `kieu_hinh` có
  75,9 phần trăm là dự đoán của mô hình.

## Dự đoán, viết trước khi chạy

**AL1.** Mỗi dòng trong bốn dòng được đề nghị ở ít nhất 6 trên 8 lần bỏ serovar. Tin chừng 65 phần
trăm. *Đây là dự đoán chính: bốn dòng ấy có ổn định không.*

**AL2.** Danh mục sửa bỏ một serovar lấy lại được từ 70 phần trăm phần cải thiện mà danh mục sửa
trong mẫu có, tính trên tổng ô sai (bỏ sót cộng báo nhầm) gộp tám serovar. Tin chừng 70 phần trăm.

**AL3.** Phép dò độc lập trên cohort nội bộ đề nghị ít nhất 2 trong 4 dòng ấy. Tin chừng 55 phần
trăm. *Nội bộ chỉ có một serovar, và nhãn `CIP` với `GEN` ở đó lấy từ cột Resistance Pattern chứ
không từ MIC, nên sức dò khác hẳn.*

**AL4.** Không lần bỏ serovar nào đề nghị một dòng mà phép dò trên toàn bộ không đề nghị. Tin chừng
50 phần trăm. *Nếu trượt thì thủ tục dò không ổn định, và đó là tin xấu quan trọng hơn cả AL1.*

**AL5.** Với cả tám serovar, chấm bằng danh mục bỏ serovar không tệ hơn chấm bằng danh mục gốc.
Tin chừng 60 phần trăm.

## Không được nói

- Bỏ một serovar **không** phải là một cohort mới. Tám serovar này vẫn cùng một nguồn dữ liệu, cùng
  một đường chú giải, cùng một bảng nhãn. Phép này đo tính ổn định qua serovar, không đo tính khái
  quát sang nơi khác.
- Nếu AL3 trượt thì **không** kết luận được là bốn dòng kia sai: cohort nội bộ một serovar, và hai
  trong bốn dòng nói về `CIP` và `GEN` là hai thuốc mà nhãn nội bộ yếu nhất.
