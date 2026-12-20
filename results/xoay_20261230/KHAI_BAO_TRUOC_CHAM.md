# Khai báo trước khi chấm đợt GA (11/12/2026, khoảng 21 giờ 50)

Khi đo tốc độ của ENA (máy chủ trả lời chậm, chừng một phút mỗi truy vấn), em đã in một dòng của báo cáo lượt chạy SRR3136893, tức **lượt chạy ngay
trước lượt của 590.12643**: serovar ghi `18:z4,z23:-`, chủng CVM-N23842. Giá trị ấy liên quan trực tiếp tới GA3.

Theo quy tắc chuẩn hóa đã chốt, một serovar chỉ được tính là IIIa khi chữ có "IIIa" hoặc "arizonae". Chuỗi `18:z4,z23:-` không có hai chữ ấy, nên mã
chấm (`code/gr1_era/part_ga_gb.py`, viết trước khi em thấy giá trị này) sẽ **không** tính nó là IIIa, và em giữ nguyên quy tắc ấy khi chấm. Về sinh học,
`18:z4,z23:-` chính là serovar của phân loài IIIa (arizonae) 18:z4,z23:-, nên em sẽ báo riêng một cách đọc hậu nghiệm có tính chuỗi ấy là IIIa. Không quy
tắc nào được sửa sau khi thấy giá trị này. Em cũng dừng lần lấy dữ liệu đầu (tuần tự, quá chậm) và chạy lại bản song song bốn luồng, cùng truy vấn.
