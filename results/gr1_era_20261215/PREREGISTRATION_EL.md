# Chốt trước, đợt EL (15/12/2026): lặp lại ở cohort ngoài, nơi có tám serovar

## Câu hỏi

Mọi kết quả về sinh đôi lệch nhãn và về thang MIC cho tới giờ đều đo trên cohort nội bộ, vốn chỉ có một serovar. Điều treo số 30 hỏi chuyện ấy có đúng ở
cohort nhiều serovar không. Cohort ngoài có 2.518 bộ gen, tám serovar, và có bản ghi MIC đo thật của phòng thí nghiệm. Đợt này lặp lại đợt EI ở đó, và hỏi
thêm một câu mà đêm thứ hai mươi tư chốt mà chưa thử: **điều kiện cùng serovar trong định nghĩa sinh đôi có đáng giữ không**.

## Định nghĩa, chốt trước khi chạy

- **Bản ghi MIC ngoài**: dòng của `results/gr1_evidence_20261129/external_amr_raw.csv` có `evidence` là `Laboratory Method`, thuốc nằm trong mười thuốc đã
  ánh xạ, `measurement_unit` là `mg/L`, và `measurement_value` đọc được thành số. Dấu `measurement_sign` trống nghĩa là giá trị chính xác.
- **MIC của một bộ gen cho một thuốc**: nếu có nhiều bản ghi thì lấy **trung vị** của chúng; nếu số bản ghi chẵn thì lấy giá trị nhỏ hơn trong hai giá trị
  giữa, để kết quả luôn nằm trên lưới.
- **Nhóm sinh đôi ngoài**: cùng serovar và cùng đúng tập allele, như đêm thứ hai mươi tư.
- **Nhóm sinh đôi bỏ serovar**: cùng đúng tập allele, không xét serovar.
- **Cặp lệch nhãn**, **lưới MIC quan sát được**, **khoảng cách bậc lưới**: như đợt EI, tính riêng trên cohort ngoài.

## Luật đọc, chốt trước khi chạy

- Chỉ xét cặp mà **cả hai** bộ gen có MIC cho thuốc đang xét.
- Dùng nhãn của cohort ngoài như các đêm trước đã dùng, không suy nhãn lại từ MIC trong đợt này.
- "Điều kiện serovar đáng giữ" nghĩa là **tỉ lệ cặp lệch nhãn của cặp khác serovar cao hơn** của cặp cùng serovar.

## Luật rỗng

Phát biểu gộp cần **từ 100 cặp lệch nhãn có MIC hai bên trở lên**. Phát biểu về cặp khác serovar cần **từ 50 cặp khác serovar trở lên**. Dưới ngưỡng thì
ghi "không phải phép thử" và không chấm.

## Dự đoán

1. **EL1 (tin 70)**: Ở cohort ngoài, trung vị khoảng cách bậc lưới trong cặp lệch nhãn **từ 2 trở lên**, tức cùng kết luận với đợt EI.
2. **EL2 (tin 55)**: Tỉ lệ cặp lệch nhãn kề nhau trên lưới ở cohort ngoài **cao hơn** ở cohort nội bộ.
3. **EL3 (tin 60)**: Có **từ 500 cặp lệch nhãn trở lên** có MIC cả hai bên, tức phép thử không rỗng.
4. **EL4 (tin 60)**: Bỏ điều kiện serovar làm **tăng** tỉ lệ cặp lệch nhãn, tức điều kiện ấy đáng giữ trong quy trình giao.

## Không được nói gì

- Không được trộn lưới MIC của hai cohort. Nhà cung cấp và dải đo khác nhau.
- Không được nói cohort ngoài xác nhận quy trình giao; đợt này chỉ lặp lại phép mô tả của đợt EI.
- Không được nói kết quả EL4 đổi định nghĩa sinh đôi của các đêm trước. Các con số đã công bố vẫn dùng định nghĩa có serovar.
