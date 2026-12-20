# Đính chính 18/11/2026: mục 11 điểm 8 của SUMMARY_VI.md

Tệp này **không sửa** `SUMMARY_VI.md`. Báo cáo 17/11 giữ nguyên nội dung và mốc
thời gian của nó; đây là một tệp mới đặt cạnh, để người đọc mục 11 điểm 8 biết
rằng phát biểu ở đó đã được đem ra đo và **đúng một nửa**.

## Câu cũ

> **Việc đáng làm nhất còn lại, sau đêm 17/11: mở rộng panel determinant, không mở
> rộng pangenome.** [...] Hướng có giá trị vì vậy là chạy catalog determinant trên
> nhiều bộ gen hơn và nhiều serovar hơn, không phải tinh chỉnh biểu diễn
> pangenome.

Câu đó không hề được kiểm. Nó là một phát biểu về lợi tức của việc thu thêm dữ
liệu, nên đo được bằng một đường cong học, trước khi bỏ công thu dữ liệu thật.

## Đã đo, ngày 18/11

Chốt trước ở `../../gr1_scaling_20261118/PREREGISTRATION.md`, kết quả ở
`../../gr1_scaling_20261118/SUMMARY_VI.md`. Giao thức: giữ lại một serovar, 8
serovar ngoài Typhimurium, 2.675 bộ gen, 39 ô thuốc nhân serovar, hai nhánh tách
"nhiều serovar hơn" khỏi "nhiều bộ gen hơn".

| nửa của câu cũ | phán xử |
|---|---|
| thu thêm **bộ gen** | **bị bác bỏ** cho AP: từ 700 lên 2.334 bộ gen chỉ được +0,0078 AP, khoảng tin cậy 0,0018 tới 0,0174 |
| thu thêm **serovar** | **đứng vững**, nhưng chỉ tới khoảng 4 serovar: từ 1 lên 4 serovar được +0,0622 AP ở cùng ngân sách 200 bộ gen, từ 4 lên 7 chỉ thêm 0,0006 |

Và một bổ sung quan trọng mà câu cũ không nói tới: bão hoà **chỉ đúng cho xếp
hạng**. Với VME, đi từ 175 bộ gen lên toàn bộ vẫn giảm lỗi bỏ sót 0,1655, từ
0,3027 xuống 0,1372. Nên "thu thêm bộ gen là vô ích" là **đọc sai** kết quả này.

## Câu đúng để thay thế

Nút cổ chai đo được **không phải cỡ cohort mà là chú giải**: họ `sul` được gọi tên
ở 4,7 phần trăm bộ gen cohort ngoài so với 17,3 phần trăm ở cohort nội bộ, nên mô
hình học từ cohort ngoài gán cho `sul` trọng số 0,493 thay vì 5,063, và khi chuyển
sang Typhimurium thì **bỏ sót 82,1 phần trăm ca kháng FIS** dù AP vẫn 0,9399. Việc
đáng làm nhất là **chạy lại chú giải determinant**, theo cách
`../../NEWGAP_DARKMATTER.md` đã chỉ, chứ không phải thu thêm bộ gen.

## Hai thứ khác lượt 18/11 phát hiện, liên quan trực tiếp tới báo cáo này

1. **Mục 7b không bị ảnh hưởng bởi một lỗi dữ liệu, nhưng lỗi đó có thật.** Ba
   bảng cohort ngoài khi đọc bằng `index_col=0` bị sập khoá `genome_id` thành
   float, làm 13 cặp bộ gen khác nhau dùng chung một khoá. Tính lại cả 15 ô
   determinant nhân thuốc của mục 7b bằng khoá chuỗi cho **đúng từng chữ số thập
   phân**, nên con số đã công bố không đổi. Chỗ duy nhất lỗi đã cắn là số đếm:
   `external_check.py` in 2.662 bộ gen trong khi cohort có 2.675. Chi tiết và
   bảng đối chiếu ở `../../gr1_scaling_20261118/audit_dup_ids.csv`.
2. **Một cách giải thích khác cho mục 7g, cần ghi kèm.** Panel 71 allele hơn
   18.125 cột pangenome 0,0500 AP. Lượt 18/11 cho thấy luật tra catalog trên chính
   cohort nội bộ đạt AP 0,9559, gần bằng mô hình học. Determinant nội bộ lấy từ cột
   `Resistance Determinants` của **đúng bảng mẫu NARMS đã cho ra nhãn**, nên con số
   gần hoàn hảo đó có thể phản ánh chất lượng chú giải của bảng, tức là panel có
   thể là một **đáp án đã được chú giải sẵn**, chứ không chỉ là một biểu diễn tốt
   hơn. Điều này **không** đảo ngược mục 7g, nhưng phải nói kèm khi trình bày.
