# Chốt trước, đợt EQ (17/12/2026): cờ hậu kiểm chạy theo thời gian ở cohort ngoài

## Câu hỏi

Đêm thứ hai mươi bảy chạy quy trình giao theo đúng thứ tự thời gian, nhưng chỉ trên cohort nội bộ, vốn **một serovar** và 1.379 ô. Đêm thứ hai mươi tám
lặp lại được phần **mô tả** ở cohort ngoài nhưng không chạy quy trình. Cohort ngoài có 2.463 bộ gen có năm thu thập và 11.788 ô có nhãn trên bảy thuốc,
tám serovar, trải từ 2002 tới 2024. Đây là phép thử thật sự của thứ dự án sắp giao.

## Định nghĩa, chốt trước khi chạy

- **Năm của một bộ gen ngoài**: cột `year` của `results/seqgraph_data/external_meta.csv`, đọc thành số. Bộ gen không có năm bị loại khỏi đợt này.
- **Danh mục chính**: soát trên **cohort nội bộ** rồi sửa theo đúng thủ tục `K.revise(K.audit(...))`, tức `K.revise(K.audit(Xi, Yi, FAM))`. Dùng danh mục
  nội bộ vì cohort ngoài là nơi đang được chấm; dùng danh mục soát trên chính cohort ngoài sẽ là rò rỉ.
- **Danh mục đối chiếu**: danh mục soát trên cohort ngoài như các đêm trước. Mọi con số của nó phải ghi rõ là **trong mẫu**, chỉ để so, không để kết luận.
- **Cờ hậu kiểm (bản hạn chế)**: ô được đánh dấu khi bộ gen của nó mang ít nhất một allele và có một bộ gen **năm trước** cùng serovar, cùng đúng tập
  allele, mang nhãn khác cho chính thuốc ấy.
- **Kho**: mọi bộ gen có năm nhỏ hơn năm đang chấm.
- **Năm được chấm**: mọi năm có ít nhất một ô, trừ năm nhỏ nhất (kho rỗng).
- **Giá**: số ô bị đánh dấu chia cho số ô sai bắt được.

## Luật đọc, chốt trước khi chạy

- Nền so sánh nội bộ, bản hạn chế, bảy năm: bắt 14 trên 16 ca bỏ sót, bật 1,67 phần trăm số ô, giá 3,8.
- Mọi con số gộp tính trên tập ô.
- Kết luận chỉ đọc từ danh mục chính; danh mục đối chiếu chỉ in kèm.

## Luật rỗng

Phát biểu riêng cho một serovar cần **từ 5 ô sai trở lên** ở serovar đó. Phát biểu gộp cần **từ 20 ô sai trở lên**. Dưới ngưỡng thì ghi "không phải phép
thử" và không chấm.

## Dự đoán

1. **EQ1 (tin 70)**: Cờ bắt được **ít nhất một nửa** số ô luật bỏ sót, tính gộp mọi năm được chấm.
2. **EQ2 (tin 65)**: Tỉ lệ ô bị đánh dấu **dưới 0,40**, tức thấp hơn 0,566 của cohort nội bộ.
3. **EQ3 (tin 60)**: Giá **cao hơn 3,8** của cohort nội bộ.
4. **EQ4 (tin 55)**: Trong tám serovar, **ít nhất sáu** serovar có cờ bắt được ít nhất một ô sai.

## Không được nói gì

- Không được dùng con số của danh mục đối chiếu để kết luận; nó soát trên chính dữ liệu đang chấm.
- Không được nói cohort ngoài "khó hơn" hay "dễ hơn" mà không nói rõ danh mục nào.
- Không được gộp con số ngoài với con số nội bộ vào một dòng.
