# Đường cong 18/11 chạy lại trên nhãn đo thật (29/11/2026)

Chốt trước ở `PREREGISTRATION.md` cùng thư mục. Mã gốc `code/gr1_scaling/` không sửa; nhãn thay
bằng `../gr1_evidence_20261129/external_labels_lab.csv` qua `code/gr1_reads/rerun_scaling_lab.py`.
Còn 24 ô đủ lực (18/11 là 39), tối đa khoảng 557 bộ gen huấn luyện mỗi ô, 6 serovar cho.

| kết luận 18/11 (nhãn 76% là dự đoán máy) | trên nhãn đo thật | phán xử |
|---|---|---|
| 700 lên 2.334 bộ gen chỉ +0,0078 AP: "thu thêm bộ gen" bị bác | không đo được: không ô nào có quá ~557 bộ gen có nhãn đo thật | **không còn chỗ dựa** |
| 175 bộ gen đạt 96,9% AP của toàn bộ | 175 lên ~557: **+0,0251 AP** [0,0064; 0,0547], VME 0,2996 xuống 0,1655 | P1' (< 0,02) **trượt**; dự đoán của em sai |
| đa dạng thay số lượng: K 1 lên 7, +0,0628 AP | ngân sách khớp 60 bộ gen: K 1 lên 6, **+0,0280** [0,0027; 0,0614] | cùng chiều, nhỏ hơn một nửa, dưới ngưỡng 0,05 |
| mô hình học hơn luật 0,1600 AP | **0,0906** [0,0103; 0,1893], gần như toàn bộ từ FIS (+0,676) | 6 thuốc còn lại từ −0,006 tới +0,027, không thuốc nào phân định |
| trần trong serovar − ngoài serovar = 0,0010 | −0,0169 [−0,0324; −0,0049] | tái lập: ra ngoài serovar không mất AP |
| VME không bão hoà dù AP bão hoà | VME 0,30 → 0,22 → 0,18 → 0,17 theo số bộ gen | tái lập |

Ghi chú bắt buộc:
- Bản chạy nguyên văn cho P2 = +0,0523, nhưng ở nhãn đo thật nhánh A không giữ được ngân sách
  cố định (K = 1 chỉ có 70 bộ gen, K = 7 có 165), nên con số đó lẫn số lượng với đa dạng. Con số
  dùng được là bản ngân sách khớp 60 (`matched_budget60/`, thăm dò, thêm sau khi thấy lỗi này);
  ở đó K = 1 vẫn chỉ trung bình 46 bộ gen và 12 lượt bị bỏ vì tập huấn luyện một lớp.
- "Mô hình học trừ luật" dùng AP của luật chưa phá hoà, giữ như 18/11 để so cùng thước. Với
  luật phá hoà ngẫu nhiên: 0,0825 tính cả FIS, 0,0022 bỏ FIS (`../gr1_evidence_20261129/`).
- FIS ở đây vẫn dùng chú giải `sul` cũ; luật thua FIS là lỗ hổng chú giải đã chữa ngày 20/11.

Câu được nói sau lượt này: trên nhãn đo thật, thêm bộ gen từ 175 lên 557 vẫn có lợi (nhất là về
bỏ sót), đa dạng serovar có lợi nhỏ, và ngoài FIS mô hình học không hơn luật tra catalog.
Câu KHÔNG được nói nữa: "thu thêm bộ gen là vô ích" và "175 bộ gen là đủ".
