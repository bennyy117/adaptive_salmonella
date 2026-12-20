# Chốt trước đợt V, viết sau mục 5 của SUMMARY_VI, trước khi đo V

Bản gốc nằm trong docstring của `code/gr1_catalog/part_v.py`, viết trước khi chạy tệp đó. Chép ra
đây cho đúng lệ của dự án: mọi chốt trước là một tệp riêng.

## Câu hỏi

Mục 5 kết rằng phần hơn +0,019 AP của mô hình học ở sulfisoxazole là "có thật nhưng không giải
thích được", và **đoán** nó là cái lợi của một điểm liên tục so với một điểm nhị phân. Đoán thì
phải đo.

## Phép đo

Cho luật một thang liên tục bằng cách tầm thường nhất nghĩ ra được: bậc một là "có họ gene của
thuốc", bậc hai là **số họ gene khác** mà bộ gen mang theo, chuẩn về nửa đơn vị. Không có tri thức
nào trong đó; nó chỉ phá thế hoà của luật nhị phân bằng một đại lượng sẵn có.

## Dự đoán

- **V1.** Thang đếm đó đóng được **ít nhất một nửa** phần hơn +0,0191 AP của hồi quy logistic ở FIS.
- **V2.** Cùng thang đếm đó, ở sáu thuốc chính còn lại, không làm mô hình học bị thua thêm: hiệu AP
  của LR trừ luật có đếm không âm quá 0,02 ở thuốc nào.

Nếu V1 đạt thì phần hơn ở FIS không phải tri thức, chỉ là do thang đo.

## Không được nói

- Thang đếm này **không** phải một cải tiến cho luật. Nếu V2 trượt thì nó làm hại ở đâu đó, và phải
  nói rõ là nó chỉ dùng để chẩn đoán.
