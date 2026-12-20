# Chốt trước, đợt FE (20/12/2026): mẫu của một phòng thí nghiệm thật trông khác mẫu ngẫu nhiên

## Câu hỏi

Đợt FC bốc ngẫu nhiên từ cả tám serovar. Một phòng thí nghiệm thật không có mẫu như thế: họ có **một vài serovar** mà vùng của họ hay gặp, và họ tích
dần **theo thời gian**. Đợt này hỏi hai loại mẫu thật ấy cần bao nhiêu bộ gen so với mẫu ngẫu nhiên.

## Định nghĩa, chốt trước khi chạy

- **Mẫu ngẫu nhiên cỡ N**: như đợt FC.
- **Mẫu một serovar cỡ N**: lấy N bộ gen ngẫu nhiên trong **một** serovar; chỉ xét serovar có từ N bộ gen trở lên. 50 lần bốc mỗi serovar.
- **Mẫu theo thời gian cỡ N**: lấy các bộ gen **cũ nhất** theo năm thu thập cho tới khi đủ N; trong cùng một năm thì lấy ngẫu nhiên. 50 lần bốc.
- **Thấy cặp (AXO, blaHERA)**: như đợt FC.
- **Cỡ chính để so**: N bằng 800.

## Luật đọc, chốt trước khi chạy

- Mọi phép so chạy ở cùng cỡ N, nên khác biệt là khác biệt của **thành phần mẫu**, không phải của cỡ.
- Serovar có dưới 800 bộ gen không vào phép so chính và phải được ghi tên.

## Luật rỗng

Mỗi phép so cần đủ 50 lần bốc. Phát biểu riêng cho một serovar cần serovar ấy có từ 800 bộ gen trở lên.

## Dự đoán

1. **FE1 (tin 68)**: Ở N bằng 800, mẫu một serovar thấy cặp ấy **ít hơn** mẫu ngẫu nhiên, tính trung bình qua các serovar đủ cỡ.
2. **FE2 (tin 55)**: Mẫu theo thời gian thấy cặp ấy **ít hơn** mẫu ngẫu nhiên ở cùng cỡ 800.
3. **FE3 (tin 60)**: Có **ít nhất một** serovar đủ cỡ mà mẫu một serovar **không bao giờ** thấy trong 50 lần bốc.
4. **FE4 (tin 45)**: Mẫu một serovar sinh ra **ít nhất một** phép bỏ cặp mà mẫu ngẫu nhiên cỡ 800 **không bao giờ** sinh ra.

## Không được nói gì

- Không được nói một serovar "kém" hơn serovar khác; đây là chuyện cặp gene nào có mặt ở đâu.
- Không được suy rằng phòng thí nghiệm nên đi gom serovar khác; đó là khuyến nghị vận hành mà dữ liệu này chưa đủ để đưa ra.
