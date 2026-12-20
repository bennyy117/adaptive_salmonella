# Ghi chú về lần chạy, viết 11:58 ngày 14/12/2026

Đợt HZ đã bị **dừng và chạy lại** trước khi ghi bất kỳ tệp kết quả nào, vì một lỗi về dân số test.

## Lỗi

Bản mã đầu tính **cả hai** kết cục trên tập test chỉ gồm quan sát **đo chính xác**. Nhưng hai kết cục
của dự án này dùng hai dân số khác nhau, và đó là quy ước có lý do:

- **độ đồng thuận thiết yếu** và **độ phủ hai phía** tính trên quan sát **đo chính xác**, vì với
  quan sát bị kiểm duyệt thì độ phủ hai phía gần như thoả tầm thường (phát hiện của đợt HN, 96,8%).
- **tỉ lệ bỏ sót** tính trên **toàn bộ** tập test, vì quan sát bị kiểm duyệt chính là nơi ca kháng
  nằm, và bỏ chúng đi xoá 79,5% số ca kháng (phát hiện M5 của đợt HM).

## Cách phát hiện

Không phải từ HZ. Đợt **HY** chạy trước có cùng lỗi, và **quy tắc nhất quán trong đã chốt trước của
HY bắt được**: tỉ lệ bỏ sót của một nhánh lệch 0,0133 so với đợt HS mà nó đang dựng lại, và cột
`n_khang` tụt từ 132 xuống 49 ở cefoxitin. Sau khi sửa HY, em soát lại HZ và thấy cùng lỗi, nên dừng
HZ lúc nó mới chạy được 4 trên 10 thuốc.

## Đã sửa gì

Cả `chay_hy.py` lẫn `chay_hz.py` giờ mang **hai** chỉ số test: `ite` cho quan sát đo chính xác và
`ite_all` cho toàn bộ. Bộ chấm đổi trọng số của tỉ lệ dám quyết sang `n_te_all`.

Tệp của lần chạy hỏng của HY giữ lại với tên `hy_theo_o_LOI_TAP_TEST.csv`. HZ chưa kịp ghi tệp nào.
