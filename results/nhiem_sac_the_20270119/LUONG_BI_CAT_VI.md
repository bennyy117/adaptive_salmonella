# Luồng đọc bị cắt âm thầm, và vì sao em chạy lại 16 lượt trước khi chấm (13/12/2026, giờ thật)

Tệp này ghi lại một lỗi hạ tầng phát hiện **trong lúc** đợt GW đang chạy, và việc em làm với nó. Ghi ở đây vì nó là một lần em **chạy lại
dữ liệu sau khi đã thấy một phần kết quả**, nên phải nói rõ đã thấy gì và vì sao chạy lại.

## Thấy gì

Chạy thử bộ chấm trên 27 lượt đầu: **9 trên 27 bộ gen có 0 gene soi được** (độ sâu trung vị bằng 0), và GW1 khi ấy ở mức 14 trên 27, tức sẽ
trượt. Em chưa chấm, chỉ chạy thử để biết bộ chấm có chạy không.

Đếm số đọc thực tế trong log thì ra ngay: **16 trên 27 lượt lấy được dưới 400.000 đọc** trong khi mã yêu cầu 600.000, có lượt chỉ **13.267
đọc**. Cửa sổ locus chỉ chiếm chừng 0,2 phần trăm bộ gen, nên ít đọc là độ sâu sụp, nên gene không soi được.

## Lỗi nằm ở đâu

Trong `doc_tho_kmer._luong_noi_tiep`, vòng đọc có dòng:

```
chunk = resp.read1(1 << 20)
if not chunk:
    return
```

**Một khối rỗng không chứng minh là hết tệp.** ENA hay đóng kết nối giữa chừng, và khi ấy `read1()` trả về `b""` **y hệt** như lúc hết tệp
thật. Coi đó là hết tệp thì đọc bị cắt mà **không ai báo lỗi gì cả**: hàm trả về bình thường, bộ đếm ghi "xong", và con số duy nhất lộ ra là
`so_doc` nhỏ.

Chính sách mở lại rất tích cực em thêm vào đêm trước (90 giây mà chưa được 2 MB thì mở lại) làm lỗi này lộ ra nhiều hơn hẳn, vì **mỗi lần mở
lại là một cơ hội nữa để bị cắt**. Đợt GU chạy trước đó hầu như lượt nào cũng đủ 599.xxx đọc, nên lỗi tuy đã có sẵn nhưng hiếm khi trúng.

## Sửa

Lấy kích thước thật của tệp **một lần** từ `Content-Length`, hoặc từ phần `/TỔNG` của `Content-Range` khi máy chủ trả 206. Khi nhận khối
rỗng thì chỉ `return` nếu `pos >= tổng`; chưa đủ thì ném lỗi để chính bộ xử lý sẵn có mở lại từ byte `pos` bằng Range.

Đã thử lại trên một tệp ENA: đọc 12.022.291 byte giải nén trong 480 khối, luồng chạy bình thường.

## Vì sao chạy lại 16 lượt ấy là sửa dụng cụ, không phải chọn kết quả

Em xoá kết quả của **đúng 16 bộ gen có dưới 400.000 đọc** rồi cho chạy lại; 11 bộ đủ đọc giữ nguyên. Ngưỡng 400.000 em đặt theo số đọc, **không
theo kết quả**: em không nhìn bộ gen ấy gọi ra biến thể gì rồi mới quyết.

Phần bị sửa là **bộ tải**, không phải phép phân tích. Mọi ngưỡng của tiền đăng ký (độ sâu 10, phủ 0,90, 5 đọc và 20 phần trăm cho sự kiện,
các mốc của GW1 tới GW4) **không đổi một chữ**. Dữ liệu đọc được trước đó không sai — nó chỉ **thiếu**.

Dù vậy đây vẫn là một lần chạy lại sau khi đã thấy một phần, nên nó phải nằm trong hồ sơ, và nó nằm ở đây.
