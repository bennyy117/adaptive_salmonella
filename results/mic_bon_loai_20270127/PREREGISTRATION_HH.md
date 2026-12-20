> # ĐỢT NÀY ĐÃ DỪNG, KHÔNG CÓ KẾT QUẢ NÀO
>
> Dừng lúc **04:18 ngày 14/12/2026**, khi mẻ lấy gene đang chạy giữa chừng và **chưa mô hình nào
> được khớp**. Lý do: thầy nhắc rằng **bài nghiên cứu trên Salmonella**, còn Klebsiella, E. coli và
> Pseudomonas chỉ để **tham khảo**. Vai trò tham khảo ấy đợt HE đã làm xong rồi, trên 89 cặp loài thuốc.
>
> Vậy nên **sáu dự đoán HH1 tới HH6 dưới đây chưa bao giờ được chấm**, và không được trích như kết quả,
> cũng không vào sổ `du_doan_tat_ca.csv`. Dữ liệu gene Klebsiella đã lấy xong thì giữ lại, phòng khi cần
> một phép kiểm tham khảo ngắn sau này.
>
> Phần duy nhất của đợt này còn giá trị là **một cái bẫy dữ liệu** đã ghi vào sổ: 25,0% bộ gen Klebsiella
> không có dòng chú giải NDARO nào, mà đó là **chưa được chú giải** chứ không phải sạch gene, vì trong số
> có chú giải thì 97,4% mang SHV và 98,0% mang SHV hoặc FosA, đều là gene nội sinh của loài.

# Tiền đăng ký đợt HH: chạy đủ phép so mô hình trên bốn loài

Viết **04:16 ngày 14/12/2026** (đã chạy `date`, không ước lượng). Viết **trước khi chạy bất kỳ mô hình
nào**. Lúc viết, mẻ lấy gene của Klebsiella đã xong, E. coli đang chạy, Pseudomonas chưa bắt đầu; em đã
xem **số đếm dữ liệu** nhưng chưa xem kết quả mô hình nào.

## Tại sao đợt này

Đợt HE lặp lại được kết luận "essential agreement phụ thuộc quy ước" trên ba loài khác, nhưng **chỉ với
mô hình một tham số**, vì chưa có đặc trưng bộ gen cho chúng. Phần đắt nhất của bài, tức chuyện EA **xếp
sai thứ hạng mô hình**, mới chỉ chứng minh trên Salmonella. Nếu nó lặp lại trên bốn loài thì bài đổi hạng
từ một ca bệnh thành một phép đối chuẩn.

## Dữ liệu và chỗ đã phải quyết trước

Gene mắc phải lấy từ `sp_gene` của BV-BRC, chỉ dòng `source = NDARO`. Họ gene đọc ra từ `product` chứ
không từ cột `gene`, vì cột ấy phần lớn rỗng.

**Quyết định đã chốt trước khi chạy:** bộ gen **không có dòng NDARO nào thì bị loại**, không được coi
vector toàn không là "không mang gene". Lý do đã kiểm: trong 5.055 bộ gen Klebsiella có chú giải, **97,4%
mang SHV** và **98,0% mang SHV hoặc FosA**, đều là gene nội sinh của loài, trung vị 14 họ mỗi bộ gen. Nên
một bộ gen Klebsiella sạch gene là chuyện gần như không thể về mặt sinh học; 1.682 bộ gen rỗng (25,0%) là
**chưa được chú giải**. Hỏi lại riêng 20 bộ trong số đó vẫn không ra dòng nào, nên mẻ lấy đúng, chỉ là dữ
liệu không có. Số bị loại phải báo theo từng loài.

**Chia fold theo dòng:** mỗi kiểu trình tự (ST) nằm trọn trong một fold, tám fold, cân theo số bộ gen.
Bộ gen không có ST thành một nhóm riêng một phần tử, nên không bao giờ rò rỉ qua fold. Đây là vai trò
serovar đã đóng ở Salmonella.

## Sáu dự đoán

| mã | dự đoán | tin |
|---|---|---:|
| **HH1** | Ở Klebsiella và E. coli, mỗi loài riêng, B1 hơn B0 trên log hợp lý ở **từ 80%** thuốc đạt | 75 |
| **HH2** | Ở Pseudomonas, B1 hơn B0 ở **dưới 60%** thuốc đạt, vì kháng thuốc ở loài này do thay đổi nhiễm sắc thể chi phối chứ không do gene mắc phải | 60 |
| **HH3** | Ở **cả ba** loài, M1 hơn B2 trên log hợp lý có kiểm duyệt ở **từ 70%** thuốc đạt | 70 |
| **HH4** | Ở **cả ba** loài, B2 hơn M1 trên EA chặt ở **đa số** thuốc đạt, tức hai thước đo xếp **ngược** nhau | 65 |
| **HH5** | Ở **cả ba** loài, M2 đọc ở mức nặng nhất hơn B2 trên EA chặt ở **đa số** thuốc đạt | 55 |
| **HH6** | Trong mỗi loài, tương quan giữa tỉ lệ kiểm duyệt và hiệu EA khoan trừ EA chặt của M1, tính qua các thuốc, **từ 0,5** | 70 |

**HH4 là câu quan trọng nhất.** Nó đúng là lời khẳng định trung tâm của bản thảo.

## Quy tắc rỗng, chốt trước

- Một cặp loài thuốc chỉ **đạt** nếu có từ **200** bộ gen vừa có MIC vừa có gene, từ **2** mức khác nhau,
  và từ **5** fold dùng được.
- Một loài chỉ vào một dự đoán nếu có từ **5** thuốc đạt. Không đủ thì loài ấy **không phải phép thử** cho
  dự đoán đó, và phải nói rõ là đã bỏ.
- Nếu cả ba loài đều không đủ, dự đoán ấy **không phải phép thử**, không được chấm là đạt hay trượt.

## Quy tắc đọc, chốt trước

- Nếu **HH1 trượt** ở Klebsiella hoặc E. coli thì đặc trưng gene có vấn đề, và **không được đọc** HH3,
  HH4, HH5 như kết quả mô hình. Phải đi tìm lỗi đặc trưng trước.
- Nếu **HH4 trượt ở hai hoặc ba loài** thì phải viết rằng chuyện EA xếp sai thứ hạng **có thể riêng của
  Salmonella**, và phải thu hẹp lời khẳng định trung tâm của bản thảo. Không được giấu.
- Nếu HH3 đạt mà HH4 trượt thì phải viết: ở các loài khác hai thước đo **đồng ý** với nhau, Salmonella là
  ngoại lệ, và phải đi tìm xem Salmonella khác ở chỗ nào.
- Nếu **HH2 trượt**, tức gene mắc phải vẫn giúp ở Pseudomonas, thì **không được viết** rằng gene mắc phải
  không đủ cho loài ấy.
- Nếu **HH5 trượt** thì không được tiếp tục đề xuất M2 đọc ở mức nặng nhất như cách chữa chung; chỉ được
  nói nó chữa được ở Salmonella.
- Mọi cách đọc nghĩ ra **sau khi thấy số** phải ghi rõ là **hậu nghiệm**.
