# Chốt trước, đợt EO (16/12/2026): dải trung gian có phải chỗ phép đo không đứng yên không

## Câu hỏi

Nếu dải trung gian là chỗ kháng sinh đồ ít lặp lại nhất, thì cặp sinh đôi có một bên trung gian phải lệch nhau nhiều hơn hẳn. Nếu không, thì dải trung
gian chỉ là một khúc của thang chứ không phải vùng nhiễu, và việc dự án vứt nó đi không làm sạch dữ liệu như người ta tưởng.

## Định nghĩa, chốt trước khi chạy

- **Kết luận ba lớp** của một ô: chữ `S`, `I` hoặc `R` trong cột `<thuốc> Concl` của NARMS.
- **Cặp sinh đôi**: hai bộ gen cùng đúng tập allele (cohort nội bộ một serovar nên điều kiện serovar tự thỏa), xét cho từng thuốc, cả hai đều có kết luận
  ba lớp.
- **Cặp lệch ba lớp**: hai kết luận ba lớp khác nhau.
- **Cặp có trung gian**: ít nhất một trong hai ô có kết luận `I`.
- **Bốn thuốc có ô trung gian**: AUG, CHL, FOX, TET. Ba thuốc còn lại không có ô nào, nên không vào phép so này.

## Luật đọc, chốt trước khi chạy

- "Vượt mức" nghĩa là tỉ lệ cặp có trung gian **trong nhóm cặp lệch ba lớp** cao hơn tỉ lệ cặp có trung gian **trong toàn bộ cặp**.
- Mọi tỉ lệ tính trên tập cặp, không lấy trung bình của trung bình.
- Phép so chính chạy trên bốn thuốc có ô trung gian; con số bảy thuốc chỉ báo cáo kèm.

## Luật rỗng

Phát biểu riêng cho một thuốc cần **từ 50 cặp lệch ba lớp trở lên**. Phát biểu gộp cần từ 200 cặp lệch ba lớp trở lên. Dưới ngưỡng thì ghi "không phải
phép thử" và không chấm.

## Dự đoán

1. **EO1 (tin 75)**: Cặp có trung gian **vượt mức** trong nhóm cặp lệch ba lớp, tính gộp bốn thuốc.
2. **EO2 (tin 65)**: Riêng AUG, **trên 30 phần trăm** cặp lệch ba lớp có ít nhất một bên trung gian.
3. **EO3 (tin 60)**: Tỉ lệ lệch của cặp **có** trung gian cao hơn tỉ lệ lệch của cặp mà **cả hai** bên đều có nhãn `S` hoặc `R`.
4. **EO4 (tin 50)**: Bỏ hẳn ô trung gian khỏi cohort làm tỉ lệ lệch chung giảm **dưới 10 phần trăm tương đối**, tức dải trung gian không gánh phần lớn
   sự bất ổn.

## Không được nói gì

- Không được nói kháng sinh đồ "sai" ở dải trung gian. Trung gian là một kết luận hợp lệ của phép đo, không phải lỗi.
- Không được suy ra cho cohort ngoài.
- Không được dùng kết quả này để đổi định nghĩa sinh đôi của các đêm trước.
