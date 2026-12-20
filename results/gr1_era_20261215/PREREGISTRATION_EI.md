# Chốt trước, đợt EI (15/12/2026): sinh đôi lệch nhãn cách nhau bao xa trên thang MIC

## Câu hỏi

Đêm thứ hai mươi tư tìm ra rằng hai bộ gen cùng serovar và cùng đúng tập allele vẫn lệch nhãn ở chừng một phần trăm số cặp, và đêm thứ hai mươi sáu
tìm ra rằng bộ gen bị luật bỏ sót thiếu DNA so với chính sinh đôi của nó. Chưa đêm nào mở chính **giá trị MIC** ra xem. Nếu hai sinh đôi lệch nhãn chỉ vì
MIC của chúng nằm hai bên vạch, cách nhau **một** bậc pha loãng, thì cái em gọi là "nhãn không lặp lại" thật ra là nhiễu đo ở sát vạch, và có thể thay
phép hậu kiểm sinh đôi bằng một luật rẻ hơn nhiều: đánh dấu mọi ô có MIC sát vạch. Nếu chúng cách nhau nhiều bậc thì không phải nhiễu đo, và câu chuyện
"chủng đem đo khác bộ gen trong hồ sơ" đứng vững thêm một tầng.

## Định nghĩa, chốt trước khi chạy

- **Cohort**: 1.167 bộ gen nội bộ (NARMS Typhimurium). Mọi bộ gen đều có MIC cho bảy thuốc `K.PRIMARY` (AMP, AUG, AXO, CHL, FIS, FOX, TET), đọc từ cột
  `<thuốc> Rslt` của `data/gr1_gcn/source_samples.csv` qua `common.load()`.
- **Nhóm sinh đôi**: các bộ gen có cùng đúng chuỗi allele `AMR_genotypes` của `unified_raw_calls.csv` sau khi bỏ `mdsA`, `mdsB` và phần sau dấu `=`.
  Cohort nội bộ chỉ có một serovar nên điều kiện serovar tự thỏa.
- **Cặp lệch nhãn cho thuốc d**: hai bộ gen trong cùng nhóm, cả hai đều có nhãn dự án cho d, và hai nhãn khác nhau (kháng so với không kháng).
- **Cặp trùng nhãn cho thuốc d**: hai bộ gen trong cùng nhóm, cùng nhãn cho d.
- **Lưới MIC quan sát được của thuốc d**: danh sách các giá trị MIC phân biệt của d trong cohort, xếp tăng dần. Ví dụ AMP là `1, 2, 4, 32`.
- **Khoảng cách bậc lưới** giữa hai MIC: hiệu tuyệt đối của chỉ số của chúng trên lưới quan sát được. Đây là **cách đọc chính**, vì NARMS kiểm duyệt hai
  đầu thang nên thang pha loãng thật đã bị ép lại.
- **Khoảng cách pha loãng**: trị tuyệt đối của hiệu log cơ số 2 của hai MIC. Báo cáo kèm, không dùng để đọc kết luận.
- **Vạch kháng của thuốc d**: giá trị MIC nhỏ nhất mà tại đó có ít nhất một bộ gen mang nhãn dự án "kháng". Rút từ chính dữ liệu, không mượn CLSI.

## Luật đọc, chốt trước khi chạy

- "Nhiễu đo ở sát vạch" nghĩa là **phần lớn cặp lệch nhãn kề nhau trên lưới**, tức khoảng cách bậc lưới bằng 1.
- "Khác biệt thật" nghĩa là **trung vị khoảng cách bậc lưới của cặp lệch nhãn từ 2 trở lên**.
- Mọi con số gộp bảy thuốc tính trên tập hợp mọi cặp lệch nhãn, không lấy trung bình của trung bình.

## Luật rỗng

Phát biểu riêng cho một thuốc chỉ tính là phép thử khi thuốc đó có **từ 10 cặp lệch nhãn trở lên**. Phát biểu gộp cần **từ 100 cặp trở lên**. Dưới ngưỡng
thì ghi "không phải phép thử" và không chấm.

## Dự đoán

1. **EI1 (tin 85)**: Gộp bảy thuốc, trung vị khoảng cách bậc lưới trong cặp lệch nhãn **từ 2 trở lên**.
2. **EI2 (tin 70)**: Dưới **25 phần trăm** cặp lệch nhãn kề nhau trên lưới (khoảng cách bằng 1).
3. **EI3 (tin 60)**: Cả **bảy** thuốc, xét riêng từng thuốc, đều có trung vị khoảng cách bậc lưới của cặp lệch nhãn từ 2 trở lên.
4. **EI4 (tin 60)**: Trong cặp lệch nhãn, bên không kháng nằm ở **giá trị MIC thấp nhất** của lưới thuốc đó ở **trên 60 phần trăm** số cặp.

## Không được nói gì

- Không được nói MIC gây ra hay giải thích sự khác nhau của bộ gen. Đây là phép mô tả.
- Cohort nội bộ chỉ có một serovar; không được suy ra cho cohort nhiều serovar. Đợt EL mới hỏi điều đó.
- MIC của NARMS bị kiểm duyệt ở hai đầu (giá trị cao nhất gộp mọi giá trị trên nó), nên mọi khoảng cách ở đây là **chặn dưới**.
- Không được nói kết quả này đổi quy trình giao của đêm thứ hai mươi bảy. Đợt EJ và EL mới hỏi điều đó.
