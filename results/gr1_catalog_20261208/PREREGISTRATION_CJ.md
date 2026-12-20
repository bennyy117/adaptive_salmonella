# Chốt trước, đợt CJ: lời gọi gene chỉ có một phần có gây báo nhầm không (08/12/2026, đêm thứ hai mươi)

## Chuyện gì đang treo

AMRFinderPlus gắn hậu tố cho lời gọi không trọn: `PARTIAL` (gene bị cụt giữa contig), `PARTIAL_END_OF_CONTIG` (gene vắt qua đầu
contig), `MISTRANSLATION` (có mã dừng giữa gene), `HMM` (chỉ khớp mô hình họ). Một gene cụt có thể không còn hoạt động, nên luật gọi
kháng dựa trên nó có thể là báo nhầm. Đợt BJ chỉ hỏi ở mức bộ gen (số lời gọi `PARTIAL` của cả bộ gen có đoán được số ô báo nhầm
không, p 0,056); nhánh phụ "bỏ lời gọi có hậu tố" của đợt AV thì hỏng vì bỏ luôn mọi đột biến điểm `POINT`, nên chưa ai đọc. Chưa
có phép thử ở mức từng ô.

## Những gì em đã biết trước khi chạy

Một phép đếm khả thi, **không nhìn giá trị nhãn**, chỉ đếm các ô có nhãn mà luật mức allele gọi kháng, chín thuốc (AMP, AUG, AXO,
CHL, FIS, FOX, TET, NAL, GEN), cả hai cohort:

- 3.446 ô luật gọi kháng (ngoài 2.492, nội bộ 954).
- 3.410 ô có ít nhất một lời gọi trọn (không hậu tố, hoặc `POINT`) của một allele tính cho thuốc ấy.
- 36 ô chỉ dựa trên lời gọi có hậu tố: 32 ô chỉ `PARTIAL_END_OF_CONTIG` (24 ngoài, 8 nội bộ), 4 ô chỉ `PARTIAL` (đều ngoài).
- **0 ô** chỉ dựa trên `MISTRANSLATION` hay `HMM`. Nên quy tắc A5 (ma trận họ bỏ hai loại ấy, luật mức allele giữ) không đổi một lời gọi
  kháng nào của luật; đây là sự thật đếm được, không phải dự đoán.

## Định nghĩa, chốt trước khi chạy

- **Luật:** danh mục máy mức allele (`av_bang_allele.csv`), mọi lời gọi tính là có, như đợt CG.
- **Nhãn:** nhãn dự án (bỏ trung gian). Ngoài cohort: `external_labels_lab_plus_mic_clsi.csv`. Nội bộ: bảy thuốc MIC của NARMS, NAL và GEN
  từ chuỗi kiểu kháng.
- **Loại ô:** "trọn" nếu có ít nhất một lời gọi không hậu tố hoặc `POINT` của allele tính cho thuốc; nếu không, "chỉ một phần" (gồm cả
  `PARTIAL` và `PARTIAL_END_OF_CONTIG`).
- **Báo nhầm:** luật gọi kháng mà nhãn là 0.

## Dự đoán, viết trước khi chạy

**CJ1.** Trong 36 ô chỉ một phần, số báo nhầm **nhiều nhất 3**. Tin chừng 70 phần trăm. Lý do: `PARTIAL_END_OF_CONTIG` chiếm 32 trên
36, và đó thường là gene còn nguyên bị bản lắp ráp cắt đôi, không phải gene hỏng; tỉ lệ báo nhầm chung chỉ chừng 3 tới 5 phần trăm.

## Luật đọc kết quả, chốt trước

- CJ1 đạt: lời gọi một phần không phải nguồn báo nhầm đáng kể; giữ quy tắc "mọi lời gọi tính là có".
- CJ1 trượt: báo cáo các ô ấy theo gene, và đề xuất một nhánh luật bỏ lời gọi chỉ một phần (giữ `POINT`) để chốt trước ở đợt sau.

## Không được nói

- 36 ô là ít; một kết quả đạt chỉ nói tỉ lệ báo nhầm ở nhóm ấy không cao hơn rõ rệt, không nói hai nhóm như nhau.
- Hậu tố đo cách bản lắp ráp cắt gene, không đo trực tiếp gene có hoạt động hay không.
