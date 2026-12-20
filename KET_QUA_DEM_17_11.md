# Đêm 17/11/2026: làm gì, và anh cần quyết gì

Một trang bàn giao. Mọi chi tiết nằm trong các tệp thường trực, tệp này chỉ dẫn
đường và nêu những chỗ cần anh quyết.

## Đọc theo thứ tự này

1. `results/gr1_gcn/lineage_20261116/SUMMARY_VI.md` mục 1, **mười sáu kết luận**.
   Nếu chỉ đọc một thứ thì đọc cái này.
2. `TOM_TAT_DU_AN_de_hoi_dap.md` mục **10c**, viết theo kiểu hỏi đáp để trả lời
   thầy, kèm mục 12 là danh sách **những phát biểu không được nói**.
3. `results/gr1_gcn/CORRECTION_20261117.md` và
   `results/gr1_gcn/AUDIT_AP_20261117.md`, hai đính chính.
4. `results/gr1_gcn/lineage_20261116/PLAN.md` nếu muốn xem từng bổ sung được chốt
   trước như thế nào, mục A6 trở đi.

## Kết quả đổi khung kết luận của cả dự án

Một **panel 71 allele**, lấy từ cột `Resistance Determinants` của **chính bảng mẫu
NARMS mà bài báo gốc dùng**, hơn cả 18.125 cột pangenome **+0,0500 AP** dưới phép
chia theo dòng; nhồi pangenome vào panel thì **xấu đi 0,0400**. Kết quả này bền ở
cả **sáu ô điều kiện** (hai mức phân cụm, hai hạt giống), chịu được **ba phép tấn
công** em tự nhắm vào nó, và không phụ thuộc cách tính AP.

Và câu khó nhất đã hỏi: **kiến trúc tập gene kém panel 0,0799 AP**, và **vẫn kém
0,0176 khi được cấp chính panel đó làm đầu vào**. Nên đóng góp về kiến trúc của dự
án là **parity hoặc kém, trên cả hai đầu vào**.

**Cảnh báo bắt buộc đi kèm mọi lần nhắc con số này:** đây là phép so về **đầu
vào**, không phải về mô hình. Panel được cấp chú giải determinant mà kiến trúc
không được cấp. Câu đúng là "chọn đầu vào quan trọng hơn chọn kiến trúc trên cohort
này", **không** phải "kiến trúc được thiết kế tồi".

## Sáu hướng em đã tự bác bỏ, để anh không mất thời gian làm lại

| hướng | kết quả |
|---|---|
| Cắt bớt cột gene (A2, A4) | −0,0092 AP khi chọn `k` tử tế |
| Gộp cột Roary của cùng một gene (A6) | mức trần chỉ +0,0053, cách dùng được 0,0000 |
| Cứu pangenome bằng xếp tầng hoặc chọn `C` (A9) | cả ba cách trượt |
| Chỉnh ngưỡng và hiệu chuẩn cho 77 ca bỏ sót (A11) | cả bốn dụng cụ trượt |
| Tìm tương tác trên panel (A14) | cả ba cách trượt |
| Cấp panel cho kiến trúc (A15) | vẫn kém, và ablation phá nhúng còn nhúc nhích lên trên |

## Ba chỗ cần anh quyết

1. **Luận văn LaTeX chưa có một dòng nào về giai đoạn 2.** `report/Chapter/` vẫn là
   nhánh adaptive fusion và nhánh đồ thị. Em **không** tự sửa, vì cách đóng khung
   đóng góp là quyết định của anh. Nhưng nếu hội đồng hỏi "đã so với một panel
   determinant đơn giản chưa" thì bản hiện tại không có câu trả lời.
2. **Deck 49 và kịch bản thuyết trình** vẫn đóng khung kiến trúc là đóng góp
   chính. Tài liệu hỏi đáp đã cập nhật, nhưng slide thì chưa, và em không tự đổi.
3. **Việc đáng làm nhất còn lại** theo em: **mở rộng panel determinant trên nhiều
   bộ gen và nhiều serovar hơn**, không phải tinh chỉnh biểu diễn pangenome và
   không phải kiến trúc. Lý do ở `SUMMARY_VI.md` mục 11.

## Kỷ luật quy trình, để anh kiểm được

- **11 bổ sung chốt trước** (A6, A7, A9 tới A12, A14 tới A16), mỗi bổ sung viết
  **trước** khi có một dòng code, kèm quy tắc kết luận có thể bị bác và dự đoán
  viết trước khi chạy. Hai dự đoán của em **sai**, và em ghi ra chỗ nào sai.
- **143 kiểm tra đơn vị đạt**, trong đó một kiểm tra chép lại **42 con số** từ
  `SUMMARY_VI.md` rồi tính lại từ các tệp CSV, nên nếu văn bản lệch khỏi dữ liệu
  thì nó trượt.
- **Không tệp kết quả cũ nào bị ghi đè.** Mọi tệp của ngày 16/11 vẫn mang mốc thời
  gian 16/11; kiểm bằng `stat`.
- **Hai lỗi của chính em bị phép canh viết sẵn bắt được**, và em chẩn đoán thay vì
  nới biên cho nó qua. Một trong hai lật ra một lỗi đo lường có từ giai đoạn 1.
- Chưa commit gì. Nhánh vẫn là `structural-dhps`.
