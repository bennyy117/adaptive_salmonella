# Chốt trước, đợt ET (17/12/2026): danh mục có cần soát lại hằng năm ở cohort ngoài không

## Câu hỏi

Đợt EH của đêm thứ hai mươi bảy trả lời "không" cho cohort nội bộ, nhưng kho nội bộ chỉ có **một** serovar, và chính bản tóm tắt đêm ấy đã ghi rằng đó là
một phần lý do phép soát trên nó yếu. Cohort ngoài có tám serovar và kho lớn hơn nhiều. Đây là chỗ phép soát hằng năm có cơ hội thật sự để thắng.

## Định nghĩa, chốt trước khi chạy

- **Danh mục cố định**: danh mục chính của đợt EQ, soát trên cohort nội bộ.
- **Danh mục cập nhật**: với mỗi năm được chấm, soát lại trên **kho** (mọi bộ gen ngoài có năm nhỏ hơn năm ấy) theo đúng thủ tục `K.revise(K.audit(...))`,
  rồi áp lên các ô của năm ấy.
- **Ô sai**: ô mà luật gọi khác nhãn, không kể cờ hậu kiểm.
- **Cặp khác nhau**: cặp (thuốc, họ gene) có ở danh mục này mà không có ở danh mục kia, gom qua mọi năm.
- **Cặp hiếm**: cặp mà số bộ gen trong kho mang họ gene ấy **dưới 20**.

## Luật đọc, chốt trước khi chạy

- Năm nào kho quá nhỏ để soát (dưới 50 bộ gen) thì năm ấy dùng danh mục cố định và được ghi rõ.
- Phép so chính là **tổng ô sai** của hai danh mục trên cùng tập ô.

## Luật rỗng

Phép so cần **từ 20 ô sai trở lên** dưới danh mục cố định. Phát biểu về cặp khác nhau cần **từ 5 cặp trở lên**.

## Dự đoán

1. **ET1 (tin 55)**: Danh mục cập nhật hằng năm cho **ít ô sai hơn** danh mục cố định. Ở cohort nội bộ kết quả ngược lại, nhưng kho ngoài lớn hơn và có
   tám serovar, nên lần này em đổi chiều dự đoán.
2. **ET2 (tin 55)**: Tổng số cặp khác nhau giữa hai danh mục **dưới 15**.
3. **ET3 (tin 60)**: **Đa số** cặp khác nhau là cặp hiếm.
4. **ET4 (tin 50)**: Có **ít nhất một năm** mà danh mục cập nhật cho ít ô sai hơn hẳn danh mục cố định.

## Không được nói gì

- Không được nói kết quả này lật kết luận của đợt EH; hai cohort khác nhau và phải nói rõ cả hai.
- Không được quên rằng danh mục cố định ở đây soát trên cohort nội bộ, nên nó vốn đã là phép chuyển giữa hai cohort.
- Không được dùng danh mục soát trên chính cohort ngoài làm nền so sánh chính.
