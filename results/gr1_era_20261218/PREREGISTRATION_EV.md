# Chốt trước, đợt EV (18/12/2026): vì sao phép hậu kiểm sinh đôi không bắt được ô báo nhầm

## Câu hỏi

Phép hậu kiểm đánh dấu một ô khi bộ gen của nó có sinh đôi mang nhãn khác. Nó bắt 17 trên 29 ô bỏ sót nhưng chỉ 4 trên 71 ô báo nhầm. Đợt này hỏi **cơ
chế**: có phải vì bộ gen báo nhầm nằm trong nhóm sinh đôi mà **mọi** thành viên đều được gọi không kháng, tức cả nhóm nhất quán và phép kiểm không có gì
để bám vào.

## Định nghĩa, chốt trước khi chạy

- **Nhóm sinh đôi của một ô**: các bộ gen ngoài cùng serovar, cùng đúng tập allele, có nhãn cho thuốc ấy, **năm thu thập nhỏ hơn** năm của ô đang xét.
- **Nhóm nhất quán**: mọi thành viên trong kho đều cùng nhãn với ô đang xét.
- **Nhóm rỗng**: không có thành viên nào trong kho.
- **Ô bỏ sót**, **ô báo nhầm**: như đợt EU.

## Luật đọc, chốt trước khi chạy

- Ba trạng thái loại trừ nhau: nhóm rỗng, nhóm nhất quán, nhóm có ít nhất một nhãn khác (tức bị đánh dấu).
- So trực tiếp phân bố ba trạng thái ấy giữa ô bỏ sót và ô báo nhầm.

## Luật rỗng

29 ô bỏ sót và 71 ô báo nhầm; cả hai đều trên ngưỡng 20 nên phát biểu gộp được chấm. Phát biểu riêng cho một serovar cần từ 5 ô trở lên.

## Dự đoán

1. **EV1 (tin 75)**: Trong ô báo nhầm, tỉ lệ **nhóm nhất quán** cao hơn hẳn so với trong ô bỏ sót.
2. **EV2 (tin 60)**: **Trên một nửa** ô báo nhầm có nhóm nhất quán, tức kho đồng ý với nhãn chứ không mâu thuẫn.
3. **EV3 (tin 55)**: Tỉ lệ **nhóm rỗng** trong ô báo nhầm **thấp hơn** trong ô bỏ sót, vì bộ gen mang gene thường thuộc dòng phổ biến.
4. **EV4 (tin 50)**: Trong số ô báo nhầm có nhóm nhất quán, **trên 80 phần trăm** có nhóm từ ba thành viên trở lên, tức sự nhất quán ấy không phải do
   nhóm quá nhỏ.

## Không được nói gì

- Không được nói phép hậu kiểm "hỏng". Nó làm đúng việc nó được thiết kế: tìm mâu thuẫn trong nhãn.
- Không được suy rằng ô báo nhầm là nhãn đúng; chúng có thể là nhãn sai mà cả nhóm cùng sai.
