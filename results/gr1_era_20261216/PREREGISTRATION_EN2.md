# Chốt trước, đợt EN2 (16/12/2026): hai cohort dùng hai chính sách trung gian ngược nhau, giá bao nhiêu

## Câu hỏi

Danh mục gene được soát trên **cohort ngoài**, nơi ô trung gian được gộp vào kháng, rồi đem áp lên **cohort nội bộ**, nơi ô trung gian bị vứt. Đó là một
chỗ vênh đã nằm trong ghi chú bẫy dữ liệu của dự án mà chưa đêm nào đo. Đợt này hỏi: nếu cohort nội bộ cũng gộp trung gian vào kháng, luật sai thêm bao
nhiêu ô.

Đợt này mang số **EN2** vì mã `EN` đã dùng cho một đợt của đêm thứ hai mươi ba.

## Định nghĩa, chốt trước khi chạy

- **Chính sách vứt** (chính sách hiện hành của dự án nội bộ): ô trung gian không có nhãn, không được chấm.
- **Chính sách gộp** (chính sách của cohort ngoài và của bài báo cho AUG, CHL, FOX): ô trung gian mang nhãn **kháng**.
- **Ô sai**: ô mà luật tra gene gọi khác nhãn.
- **Nền so sánh**: dưới chính sách vứt, luật sai 49 ô trên 8.078 ô, tức 0,0061.

## Luật đọc, chốt trước khi chạy

- Chỉ 91 ô trung gian đổi trạng thái; mọi ô khác giữ nguyên nhãn và nguyên kết quả của luật.
- Không soát lại danh mục trong đợt này. Danh mục giữ nguyên để tách riêng phần giá của chính sách.
- "Thêm ô bỏ sót" nghĩa là ô trung gian được gọi kháng theo chính sách gộp mà luật gọi không kháng.

## Luật rỗng

Phát biểu riêng cho một thuốc cần từ 10 ô trung gian trở lên: chỉ AUG và CHL đủ. Phát biểu gộp cần từ 30 ô trở lên.

## Dự đoán

1. **EN2.1 (tin 80)**: Chính sách gộp thêm **nhiều ô bỏ sót hơn ô báo nhầm** (ô báo nhầm không tăng được vì không ô trung gian nào đang được gọi là
   không kháng, nên vế này chỉ sai nếu luật gọi kháng hết).
2. **EN2.2 (tin 70)**: Tổng số ô sai tăng **thêm hơn 40 ô**, tức hơn một nửa trong 91 ô trung gian trở thành ô sai.
3. **EN2.3 (tin 62)**: Tỉ lệ sai trong riêng 91 ô ấy **cao gấp hơn mười lần** tỉ lệ sai 0,0061 của các ô đã có nhãn.
4. **EN2.4 (tin 55)**: Riêng AUG, số ô bỏ sót tăng **ít nhất 40**.

## Không được nói gì

- Không được nói chính sách nào đúng về mặt lâm sàng. Đây là phép đo giá của chỗ vênh, không phải khuyến nghị lâm sàng.
- Không được gộp con số này vào các con số đã công bố của những đêm trước; chúng đều dùng chính sách vứt.
- Không được nói luật "tệ hơn ta tưởng": 91 ô này chưa từng nằm trong mẫu số của bất kỳ con số nào đã công bố.
