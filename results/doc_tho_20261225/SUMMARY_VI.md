# Đêm thứ ba mươi bảy (25/12/2026): gene dưới mức một bản sao là dấu riêng của báo nhầm, và không có dấu nhiễm loài khác

Chốt trước: `PREREGISTRATION_FQ_FR.md`, viết xong trước khi tải đọc thô của 64 bộ gen. **7 dự đoán, 7 phép thử thật, 1 sai**; độ tin trung bình 66,4
phần trăm dự báo 2,35 lần trượt.

## Kết quả chính, một đoạn

Đêm 36 để lại hai câu hỏi mà phép soát độc lập nêu. Một: gene dưới mức một bản sao có đặc thù cho báo nhầm không. **Có**: trong 190 ô gọi kháng đúng
bốc ngẫu nhiên, chỉ 10 ô nằm dưới mức đủ, đều ở mức một phần (0,35 tới 0,48), **không ô nào ở mức vết**; ở cohort nội bộ, báo nhầm 7 trên 11 so với gọi
đúng 9 trên 151 (p 6,0 × 10⁻⁶). Hai: phần quần thể mang gene có phải do DNA bị nhiễm một loài khác không. **Không thấy dấu nào**: ba bộ gen đích nội bộ
có 2,4 tới 4,1 phần trăm đọc lạ, trong khi trung vị của 40 đối chứng là 7,6 phần trăm; hai trong ba bộ thấp hơn **mọi** đối chứng. Bộ gen Kentucky mang
blaVIM có 15,0 phần trăm đọc lạ, nằm trong khoảng của hai đối chứng Kentucky. Vậy cách đọc đứng đầu cho ba bộ gen nội bộ là một phần quần thể
Salmonella (plasmid chỉ còn ở một phần tế bào, hoặc lẫn một chủng Salmonella khác, phép này không tách được), và cho bộ gen Kentucky là một plasmid
nhiều bản sao mà bản lắp ráp không giữ.

## Đợt FQ: tỉ lệ nền ở ô gọi kháng đúng

| | đủ | một phần | vết hoặc vắng |
|---|---|---|---|
| gọi đúng, nội bộ (151 ô, 40 bộ gen) | 142 | 9 | 0 |
| gọi đúng, ngoài (39 ô, 20 bộ gen) | 38 | 1 | 0 |
| báo nhầm, nội bộ (đêm 36) | 4 | 3 | 4 |
| báo nhầm, ngoài (đêm 36) | 62 | 3 | 1 |

- **FQ1 đạt** (tin 75): 10 trên 190 ô gọi đúng dưới mức đủ (5,3 phần trăm).
- **FQ2 đạt** (tin 75): ở nội bộ, 7 trên 11 so với 9 trên 151, p một phía 6,0 × 10⁻⁶.
- **FQ3 đạt** (tin 65): không ô gọi đúng nào ở mức vết hay vắng. Mức vết chỉ xuất hiện ở báo nhầm.
- **FQ4 đạt** (tin 55): ở cohort ngoài, báo nhầm 4 trên 66 so với gọi đúng 1 trên 39 (p 0,65), tức không khác.

Một điều phải nói rõ: mức **một phần** cũng có ở bộ gen gọi đúng, ví dụ một bộ gen nội bộ mang blaCMY, floR và tet(A) cùng ở khoảng 0,4, mà kháng sinh đồ
vẫn ra kháng. Nên chỉ có mức **vết** (hai bộ gen báo nhầm 2016AM-3081 và 2016AM-3206, 0,12 tới 0,19) là riêng của báo nhầm; bộ gen 2017AM-0246 (0,27 tới
0,44) nằm trong khoảng mà gọi đúng cũng có.

## Đợt FR: đọc lạ

Tỉ lệ đọc lạ là phần đọc có dưới 10 phần trăm k-mer trùng bộ gen tham chiếu LT2 (nhiễm sắc thể cộng pSLT, tải từ NCBI).

- **FR1 đạt** (tin 60): ba bộ gen đích 0,027, 0,024, 0,041, không vượt đối chứng lớn nhất (0,427). Hậu nghiệm: hai bộ thấp hơn mọi đối chứng, bộ thứ ba ở
  phân vị 12,5.
- **FR2 đạt** (tin 55): Kentucky 0,150, đối chứng ngoài lớn nhất 0,324; hai đối chứng Kentucky có trung vị 0,168.
- **FR3 trượt** (tin 80): trung vị đối chứng nội bộ là 0,076, không dưới 0,05. Em đã suy từ một bộ gen thử (0,018) mà không nghĩ tới lượng DNA phụ không
  có trong LT2 (plasmid lớn, phage, đảo gene) ở cohort nội bộ.

Phần hậu nghiệm (`part_fr_hau_nghiem_console.txt`): phân vị 10 tới 90 của đối chứng nội bộ là 0,038 tới 0,193. Đối chứng cao nhất (0,427) mang sul1 ở 5,7
và tet(A) ở 3,7 lần một bản sao, tức một bộ gen gọi đúng mà có thể chính nó có DNA lạ; nó không thuộc câu hỏi nào của đêm nay.

## Điều em phải khai

- Em tải bộ gen tham chiếu LT2 từ NCBI E-utilities (NC_003197.2 và NC_003277.2, tệp FASTA 5,09 MB, chỉ là dữ liệu trình tự).
- Em thử bộ đếm trên 20.000 đọc của 2015AM-0169 (SRR5924436), một bộ gen ngoài danh sách, và khai con số ấy trong bản chốt.
- FR không phát hiện được chuyện lẫn một chủng Salmonella khác; bài phải nói như vậy.

## Em đoán sai ở đâu

- **FR3:** suy một con số nền từ đúng một bộ gen.

## Tính lại độc lập

`code/gr1_catalog/verify.py` nay chạy **1.016 phép kiểm** và in `TAT CA KHOP` (`verify_console.txt` trong thư mục này).

## Đính chính sau phép soát bản thảo lần ba (đêm thứ bốn mươi)

Tiêu đề và câu "Không thấy dấu nào" nói quá. FR chỉ cho thấy ba bộ gen đích **không có đọc lạ quá mức đối chứng**; phép kiểm công cụ FR3 trượt (trung vị
đối chứng 7,6 phần trăm, không dưới 5 như đã chốt), và đối chứng có bộ gen tới 42,7 phần trăm, nên nhiễm loài khác chưa loại trừ được. Câu "gene dưới mức
một bản sao là dấu riêng của báo nhầm" cũng chỉ đúng ở **mức vết**: ô gọi đúng có ở 0,35 tới 0,48. Phép so 7 trên 11 với 9 trên 151 là một phía ở mức ô,
và ô dồn theo bộ gen; ở mức bộ gen là **3 trên 7 so với 3 trên 40, p một phía 0,035** (`part_fq_muc_bo_gen_console.txt`, hậu nghiệm). Chữ cũ ở trên giữ
nguyên như đã gửi.
