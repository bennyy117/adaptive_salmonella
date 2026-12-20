# Chốt trước, đợt FK (22/12/2026): bộ gen bị bỏ sót có ngắn hơn sinh đôi ở cohort ngoài không

## Câu hỏi

Đợt EA của đêm 26 thấy ở cohort nội bộ (một serovar) rằng bộ gen bị luật bỏ sót ngắn hơn trung vị nhóm sinh đôi của chính nó 10.230 bp, Wilcoxon một
phía p 0,0148. Điều treo số 29 ghi rằng cohort ngoài không có thông số lắp ráp nên chưa lặp lại được. API công khai của BV-BRC có số contig, độ dài bộ
gen và N50 cho từng bộ gen. Đợt này lặp lại phép đo trên tám serovar.

## Đơn vị, kèm dòng chứng minh dữ liệu có đủ

- **54 ô bỏ sót trên 33 bộ gen** ngoài, dùng danh mục soát trên cohort nội bộ như đêm 30, trên mọi bộ gen ngoài có nhãn (không giới hạn năm).
- **26** trong 33 bộ gen có nhóm sinh đôi (cùng serovar, cùng đúng tập allele) từ hai bộ gen khác trở lên, thuộc bảy serovar. Đêm 26 có 20 đơn vị.

## Định nghĩa, chốt trước khi chạy

- **Thông số lắp ráp**: trường `genome_length`, `contigs`, `contig_n50` của bản ghi genome trên BV-BRC, lấy theo `genome_id`.
- **Hiệu với sinh đôi**: giá trị của bộ gen bị bỏ sót trừ trung vị của các sinh đôi có thông số, chỉ khi có ít nhất hai sinh đôi có thông số.
- **Kiểm định**: Wilcoxon dấu hạng một phía, giả thuyết đối là hiệu âm.

## Luật rỗng

Phép thử cần **từ 10** bộ gen bị bỏ sót có hiệu với sinh đôi. Dưới ngưỡng thì cả bốn dự đoán ghi là không phải phép thử.

## Dự đoán

1. **FK1 (tin 60)**: Trung vị hiệu độ dài **âm**, tức bộ gen bị bỏ sót ngắn hơn sinh đôi.
2. **FK2 (tin 50)**: Wilcoxon một phía cho **p dưới 0,05**.
3. **FK3 (tin 55)**: Trung vị hiệu số contig **âm**.
4. **FK4 (tin 45)**: Trung vị hiệu độ dài **từ âm 5.115 bp trở xuống**, tức ít nhất một nửa hiệu ứng của cohort nội bộ.

## Không được nói gì

- Bản lắp ráp của BV-BRC do BV-BRC tự dựng từ đọc thô, khác quy trình của NCBI dùng ở cohort nội bộ; chỉ so trong nhóm sinh đôi, không so độ dài giữa
  hai cohort.
- Không được nói kết quả này chứng minh cơ chế; nó chỉ hỏi dấu vết của đêm 26 có lặp lại ở quần thể nhiều serovar không.
