# Chốt trước, đợt EZ (19/12/2026): thu hẹp tham lam, trong mẫu, đi được tới đâu

## Câu hỏi

Đợt EY bỏ từng cặp một. Đợt này bỏ nhiều cặp liên tiếp theo lối tham lam, để biết **trần** của cách tiếp cận thu hẹp danh mục khi được phép nhìn chính
dữ liệu đang chấm. Con số ấy là chặn trên, không phải khuyến nghị.

## Định nghĩa, chốt trước khi chạy

- **Thu hẹp tham lam**: bắt đầu từ danh mục nền; ở mỗi bước, thử bỏ từng cặp còn lại một lần, chọn cặp có lãi ròng lớn nhất; nếu lãi ròng lớn nhất **lớn
  hơn không** thì bỏ cặp ấy và lặp lại, ngược lại thì dừng. Khi hòa thì chọn cặp có tên thuốc rồi tên họ gene đứng trước theo thứ tự chữ cái, để kết quả
  lặp lại được.
- **Tập ô**, **lãi ròng**: như đợt EY.
- **Danh mục tham lam**: danh mục khi thuật toán dừng.

## Luật đọc, chốt trước khi chạy

- Báo cáo đường đi đầy đủ: mỗi bước bỏ cặp nào, tổng ô sai còn bao nhiêu, bỏ sót và báo nhầm từng con số.
- Đây là **chặn trên trong mẫu**. Mọi câu về giá trị thực dụng phải đợi đợt FA.

## Luật rỗng

Phép quét cần từ 20 ô sai trở lên dưới danh mục nền (hiện có 100).

## Dự đoán

1. **EZ1 (tin 70)**: Thu hẹp tham lam làm tổng ô sai giảm **ít nhất 20 phần trăm** so với 100.
2. **EZ2 (tin 60)**: Thuật toán bỏ **nhiều nhất 5** cặp rồi dừng.
3. **EZ3 (tin 65)**: Thuật toán **không bỏ** cặp duy nhất của FIS hay của TET, tức nó không tắt hẳn một thuốc.
4. **EZ4 (tin 50)**: Sau khi dừng, số ô báo nhầm **dưới một nửa** con số 71 ban đầu.

## Không được nói gì

- Không được trích con số của đợt này như hiệu quả thật; nó được chọn trên chính dữ liệu đang chấm.
- Không được nói thuật toán tham lam tìm ra danh mục tối ưu; nó chỉ là một đường đi.
