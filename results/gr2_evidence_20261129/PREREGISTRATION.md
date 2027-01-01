# Chốt trước: nhãn cohort ngoài có lẫn dự đoán của máy không

Viết ngày 29/11/2026, sau khi thấy (chỉ ở streptomycin, thuốc dự án chưa từng dùng) rằng
`genome_amr` của BV-BRC có bản ghi `evidence = Computational Method`: MIC và kiểu hình do mô
hình của BV-BRC DỰ ĐOÁN, không phải đo. `code/seqgraph_pipeline/external_fetch.py` lấy
`resistant_phenotype` mà không lọc `evidence`. CHƯA xem trường này ở 10 thuốc dự án đã dùng.

## Phép đo
Tải lại `genome_amr` cho đúng 2.675 bộ gen, giữ `evidence`. Với mỗi ô (bộ gen, thuốc) có nhãn
trong `results/seqgraph_data/external_labels.csv`, xếp vào: `lab` (có ít nhất một bản ghi
Laboratory Method mang kiểu hình R/S), `chỉ máy` (chỉ có bản ghi Computational Method).

## Quy tắc
- E1: nếu ≥ 10% số ô có nhãn là `chỉ máy` thì kết luận "nhãn cohort ngoài lẫn dự đoán của
  máy" được xác nhận; dưới 1% thì bác. Dự đoán của em: xác nhận, và nhóm "(unknown)" trong
  `results/label_provenance_audit.csv` chính là nhóm `chỉ máy`.
- E2: trong các ô có cả hai loại bản ghi, báo tỉ lệ nhãn máy trùng nhãn lab theo từng thuốc.
  Dự đoán: CHL, NAL, GEN dưới 0,90 (ba thuốc từng bị gọi là "nhãn bẩn").
- E3: nhãn đang dùng trong `external_labels.csv` trùng nhãn `lab` ở bao nhiêu phần trăm ô có
  nhãn lab. Dưới 0,98 nghĩa là cả ô có nhãn lab cũng bị bản ghi máy ghi đè.
- E4: tính lại con số đầu bảng của nhánh chuyển serovar (huấn luyện Typhimurium, kiểm thử
  cohort ngoài, hồi quy logistic trên họ gene, 7 thuốc chung) trên ba tập nhãn: đang dùng,
  chỉ `lab`, chỉ `chỉ máy`. Báo accuracy, AUC, VME. Không đặt ngưỡng; đây là phép đo.

## Hệ quả đã cam kết
Nếu E1 xác nhận: mọi kết quả dùng "toàn bộ nhãn" cohort ngoài phải ghi lại là đo trên nhãn
lẫn dự đoán của máy; cách gọi "nhãn trộn phương pháp" trong các bản tóm tắt cũ phải đính chính.
Kết quả trên nhãn broth dilution không bị ảnh hưởng (đó là bản ghi lab).
