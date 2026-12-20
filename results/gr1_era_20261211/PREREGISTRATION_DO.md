# Chốt trước, đợt DO: hai bộ gen giống hệt nhau mà nhãn khác nhau thì bao nhiêu (11/12/2026, đêm thứ hai mươi tư)

## Chuyện gì đang treo

Đêm qua đợt DM cho thấy bảng tra là **trần** của cách tiếp cận 30 họ gene. Câu tiếp theo là: phần sai còn lại của luật (chừng 0,5 phần trăm nội bộ, 1 tới 2
phần trăm ngoài cohort) có phải **nhãn sai** không. Đợt AZ đêm thứ tám đã đo một sàn: 131 cặp BioSample có hai khóa lệch nhãn **0,0033**. Nhưng sàn ấy chỉ
thấy được chuyện lệch **sau** khi đã lấy mẫu; nếu một chủng bị gắn kết quả kháng sinh đồ của chủng khác **trước** khi giải trình tự thì cả hai khóa cùng sai
và phép đo ấy mù. `gr1_residual_20261206` đã nghi đúng chuyện ấy. Đêm nay em đo bằng một đường khác.

## Những gì em đã biết trước khi chạy

- Sàn lệch nhãn của đợt AZ: **0,0033** (131 cặp BioSample, cùng `asm_acc`, nên kiểu gen giống hệt).
- Đếm trước khi viết tệp này: nhóm cùng serovar **và** cùng đúng tập allele có từ hai bộ gen trở lên: cohort ngoài 144 nhóm phủ 2.352 bộ gen, cohort nội bộ
  30 nhóm phủ 1.114 bộ gen. Phần lớn là nhóm **không mang allele nào**, nên nhóm ấy sẽ chi phối con số gộp.
- Em **chưa** xem nhãn của nhóm nào.

## Định nghĩa, chốt trước khi chạy

- "Cặp sinh đôi" là hai bộ gen cùng **serovar** và cùng **đúng tập allele** (từ `unified_raw_calls.csv`, bỏ `mdsA` và `mdsB` vì chúng có ở mọi bộ gen).
- Với từng thuốc trong bảy thuốc chính và từng nhóm sinh đôi: lấy mọi cặp trong nhóm có nhãn ở cả hai bên, đếm cặp lệch nhãn. Tỉ lệ lệch là số cặp lệch
  chia tổng số cặp, tính **theo cặp**, báo riêng cho hai cohort.
- Báo thêm cùng con số khi **bỏ nhóm không mang allele nào**, vì nhóm ấy gộp những bộ gen chỉ giống nhau ở chỗ cùng trống.

## Dự đoán, viết trước khi chạy

**DO1.** Tỉ lệ lệch nhãn theo cặp, gộp bảy thuốc, cohort ngoài, **cao hơn 0,0033** của đợt AZ. Tin chừng 80 phần trăm.

**DO2.** Tỉ lệ ấy **dưới 0,10**. Tin chừng 65 phần trăm.

**DO3.** Khi bỏ nhóm trống allele, tỉ lệ lệch **cao hơn** khi giữ nhóm ấy. Tin chừng 60 phần trăm.

**DO4.** Cohort nội bộ có tỉ lệ lệch **thấp hơn** cohort ngoài. Tin chừng 55 phần trăm.

## Luật đọc kết quả, chốt trước

- DO1 đạt: sàn 0,0033 của đợt AZ là **sàn dưới**, không phải mức nhiễu thật, và mọi câu "luật còn sai 0,5 phần trăm" phải đọc cạnh con số mới này.
- DO2 trượt: tỉ lệ lệch lớn tới mức mọi phép so luật với mô hình ở mức ô đều nằm trong nhiễu nhãn, và em phải nói thẳng điều đó.

## Không được nói

- Lệch nhãn giữa hai bộ gen cùng kiểu gen **không** chứng minh nhãn nào sai; nó chỉ nói kiểu gen không quyết định được nhãn ở cặp ấy.
- Nhóm trống allele gồm những bộ gen chỉ giống nhau ở chỗ không mang gene nào, nên nó không phải "sinh đôi" theo nghĩa chặt.
