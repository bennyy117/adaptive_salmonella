# Đính chính 17/11/2026: bài báo gốc không công bố accuracy

## Việc đã làm

Đọc trực tiếp tệp phụ lục của bài báo gốc có trong repo,
`1-s2.0-S209580992500030X-mmc1.docx`, bằng
`code/gr1_lineage/annotate_paper.py` và một lượt rà toàn văn.

Kết quả rà: **phụ lục không chứa một lần nào** các từ `accuracy`, `F1`, `AUC`,
`precision`, `recall`. Bảng S4 có tiêu đề "The T-test results of AMP and FOX
antimicrobials on prediction models with 50 features", gồm đúng ba cột Mean,
Variance, P value, và chỉ cho hai thuốc AMP với FOX. Dòng SARPLLM là 0,911 và
0,951. **Không có chỗ nào ghi tên chỉ số.**

Điều này xác nhận lại, từ nguồn sơ cấp, phần đính chính đã có trong
`TOM_TAT_DU_AN_de_hoi_dap.md` mục 3: phần Results của bài báo nói rõ họ dùng
F1 vì nhãn mất cân bằng, và con số "95% accuracy" là của các trang tin viết lại,
không có trong bài báo.

## Bốn chỗ còn sai, đã sửa

| tệp | câu cũ | vì sao sai |
|---|---|---|
| `README.md` | "bài báo gốc công bố khoảng 0,95" trong một câu về accuracy | bài báo không công bố accuracy |
| `results/gr1_gcn/geneset_20261115/SUMMARY_VI.md` mục 6 | bảng "Đối chiếu với bài báo gốc, trên chính thang của họ", cột "accuracy trung bình 5 thuốc", hai dòng "Bài báo gốc, headline khoảng 0,95" và "bảng S4, AMP và FOX 0,911 và 0,951" | thang đó không phải thang của họ; 0,911 và 0,951 là chỉ số không tên, chỉ hai thuốc |
| `results/NEW_EXPERIMENTS_SUMMARY.md` | "Mean accuracy 98.6% > 95% của bài báo ... claim 'vượt bài báo' trung thực, dùng được ngay, trên chính metric của họ" | không có mốc 95% nào của bài báo để vượt |
| `BAO_CAO_DATASET_va_BAI_BAO_GOC.md` | "Headline: độ chính xác (accuracy) ~95%" và "vượt bài gốc trên chính metric của họ" | cùng lý do |

Bản gốc của từng câu được giữ nguyên trong bảng trên, nên không có gì bị xoá mà
không để lại dấu.

## Hai chỗ KHÔNG phải sửa, đã kiểm

- **Luận văn LaTeX không mắc lỗi này.** `report/Chapter/5_Numerical_results.tex`
  dòng 8 viết rõ rằng nghiên cứu *không* dùng accuracy thô, và mục so sánh ở
  dòng 192 chỉ nói về việc mở rộng phạm vi kiểm định, không nói vượt trên
  accuracy. Phần abstract và mở đầu còn phê phán thẳng việc báo accuracy trên dữ
  liệu mất cân bằng. Ghi chú nội bộ trước đây nói luận văn có claim này là **sai**.
- **`TOM_TAT_DU_AN_de_hoi_dap.md` đã đúng từ trước.** Mục "Đính chính: bài báo
  KHÔNG công bố accuracy" ở đó trích đúng câu của bài báo và đã gọi 95% là con số
  báo chí. Phép đọc phụ lục hôm nay chỉ củng cố nó, với một chi tiết mới: phụ lục
  cũng không ghi tên chỉ số của bảng S4, nên câu "gần như chắc chắn là F1" ở đó
  vẫn là một suy luận, và nên tiếp tục ghi là suy luận.

## Câu được phép nói từ nay

Bài báo gốc báo cáo **F1** trong phần chính, và bảng S4 báo cáo một **chỉ số
không nêu tên** cho hai thuốc. Không có cơ sở để so dự án này với bài báo "trên
chính metric của họ là accuracy". Mọi con số accuracy của dự án chỉ được đọc kèm
**mức sàn đoán tất cả là nhạy**, tức 0,8966 trung bình năm thuốc.
