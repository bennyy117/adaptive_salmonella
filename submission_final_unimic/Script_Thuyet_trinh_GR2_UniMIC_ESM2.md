# KỊCH BẢN THUYẾT TRÌNH CUỐI KỲ GR2: UniMIC-ESM2

Sinh viên: Nguyễn Bích Loan (20235966, Global ICT, SoICT, HUST)
Giảng viên hướng dẫn: TS. Nguyễn Hồng Quang
Thời lượng dự kiến: 12 đến 15 phút (21 slide)

## Slide 1: Title Slide

Kính chào thầy cô trong hội đồng. Em là Nguyễn Bích Loan, sinh viên chương trình Global ICT, Trường Công nghệ Thông tin và Truyền thông, Đại học Bách khoa Hà Nội. Hôm nay em xin trình bày kết quả đề tài Graduation Research II dưới sự hướng dẫn của TS. Nguyễn Hồng Quang: hệ thống UniMIC-ESM2 dự báo nồng độ ức chế tối thiểu MIC kèm khoảng tin cậy Conformal, không dùng bảng tra gen kháng thuốc thủ công, và đã được kiểm chứng xuyên qua nhiều bộ vi khuẩn và nhiều châu lục.

## Slide 2: Executive Summary at a Glance

Slide này tóm tắt nhanh bốn con số quan trọng nhất của toàn bộ nghiên cứu. Chúng em kiểm thử mù trên 26.780 mẫu MIC nuôi cấy pha loãng ngoài phòng thí nghiệm, trải dài 4.503 bộ gen, 5 chi và 3 bộ vi khuẩn. Trên 10 serovar Salmonella hoàn toàn chưa thấy, tỉ lệ bỏ sót ca kháng nguy hiểm VME chỉ còn 2,12%, thấp hơn 20 đến 23 lần so với cây quyết định không gán trọng số. Mô đun tách gen lõi không giám sát đạt độ chính xác tuyệt đối 225 trên 225 mà không dùng nhãn. Và toàn bộ 104 phép kiểm toán tự động đều khớp hoàn toàn trên CPU laptop.

## Slide 3: 1. Clinical Problem: Why Censored MIC & Uncertainty Matter

Về mặt lâm sàng, xét nghiệm kháng sinh đồ nuôi cấy mất từ 24 đến 72 giờ, khiến bác sĩ phải dùng kháng sinh theo kinh nghiệm trong lúc chờ đợi. Khi chuyển sang dự báo từ bộ gen, có hai thách thức lớn. Thứ nhất, máy xét nghiệm thực tế thường cho kết quả bị kiểm duyệt kiểu nhỏ hơn hoặc lớn hơn ngưỡng, chiếm tới 91% dữ liệu ở bệnh viện. Thứ hai, hai loại sai sót có hậu quả rất khác nhau: bỏ sót ca kháng thuốc VME đe dọa tính mạng bệnh nhân. Vì vậy, hệ thống cần xuất ra khoảng tin cậy 90% để chỉ kết luận chắc chắn với ca an toàn và chuyển ca giáp ranh đi nuôi cấy.

## Slide 4: Baseline Critique: You et al. (Engineering, 2025) vs. UniMIC-ESM2

Đề tài của em cải tiến trực tiếp trên bài báo gốc SARPLLM của You và cộng sự đăng trên tạp chí Engineering năm 2025. Bài gốc dùng chọn lọc đặc trưng toàn cục và fine-tune mô hình ngôn ngữ lớn Qwen2 trên 1.167 bộ gen thuộc duy nhất một serovar Salmonella để phân loại nhị phân S và R. So với bài gốc, UniMIC-ESM2 khắc phục năm điểm nghẽn: dự báo phân phối MIC kiểm duyệt kèm khoảng tin cậy, mở rộng lên 26.780 mẫu MIC qua 5 chi và 3 bộ vi khuẩn, bỏ hoàn toàn bảng tra gen thuốc thủ công, xử lý dịch chuyển lục địa và thời gian, đồng thời chạy rất nhẹ trên CPU laptop.

## Slide 5: 2. System Architecture Overview (7 Modular Blocks)

Bây giờ em xin trình bày kiến trúc UniMIC-ESM2 qua ba sơ đồ tách lớp rõ ràng. Ở mức tổng quan gồm 7 khối: Khối 1 làm sạch dữ liệu WGS và MIC; Khối 2 xây dựng đồ thị tương đồng protein bằng ESM-2 150M đóng băng; Khối 3 là SelfCoreDecouple tự động cắt liên kết sai từ gen lõi không cần nhãn; Khối 4 là nhánh mở rộng đột biến điểm QRDR và mất porin; Khối 5 hồi quy MIC kiểm duyệt kết hợp AdaptiveTransfer và SelfTau; Khối 6 hiệu chuẩn Conformal có trọng số; và Khối 7 kiểm thử mù chống rò rỉ dữ liệu.

## Slide 6: 2A. Stage 1 Architecture: Features, Core Decoupling & QRDR/Porin

Đi sâu vào Giai đoạn 1 trích xuất đặc trưng gồm ba luồng song song. Luồng A đưa 669 chuỗi protein RefSeq qua ESM-2 150M đóng băng, tâm hóa chỉ trên tập train để tránh rò rỉ, rồi dựng đồ thị cosine từ 0,85 trở lên và chuẩn hóa bậc. Luồng B là điểm nhấn quan trọng: trên bộ gen chưa gán nhãn của loài đích, SelfCoreDecouple gom các cụm protein giống nhau từ 0,97 và xuất hiện ở ít nhất 80% số chủng để đánh dấu gen lõi, sau đó cắt đứt cạnh nối chéo giữa gen lõi và gen phụ kiện trước khi gộp cực đại max-pool. Luồng C trích xuất 8 bit đột biến điểm gyrA, parC và mất kênh porin rồi nối vào ma trận cuối.

## Slide 7: 2B. Stage 2 Architecture: Censored MIC Model & Weighted Conformal

Tiếp theo là Giai đoạn 2 gồm mô hình hóa và hiệu chuẩn độ bất định. Ở nửa trên, ma trận đặc trưng đi qua AdaptiveTransfer dùng cross-validation lồng 3 fold ngay trong tập train để tự chọn giữ hay tắt tiên nghiệm từ Salmonella. Hàm mất mát NLL kiểm duyệt xử lý đồng thời cả ba loại nhãn bằng, nhỏ hơn bằng và lớn hơn, kết hợp tiên nghiệm giãn cách SelfTau rồi tối ưu bằng L-BFGS-B với đạo hàm giải tích chính xác. Ở nửa dưới, điểm dự báo và phân phối xác suất được đưa sang không gian tiên lượng để ước lượng tỉ số mật độ, điều tiết bằng chia đôi đảm bảo kích thước mẫu hiệu dụng Kish ít nhất 15%, từ đó xuất ra khoảng tin cậy 90% và quyết định lâm sàng.

## Slide 8: Key Innovation 1 & 2: ESM-2 HomGraph & SelfCoreDecouple

Slide này làm rõ hai cải tiến cốt lõi ở tầng biểu diễn. Thứ nhất, dùng max-pooling trên đồ thị ESM-2 thay vì lấy trung bình giúp bảo toàn trọn vẹn tín hiệu của gen kháng lạ khi một họ gen chưa từng gặp xuất hiện, nhờ đó chuyển giao thành công 4 trên 5 họ gen bị che hoàn toàn. Thứ hai, khi chuyển từ Salmonella sang E. coli, gen lõi blaEC có mặt ở 95,5% chủng E. coli lại giống tới 95% với gen plasmid blaCMY-2, gây báo động giả hàng loạt. SelfCoreDecouple tự phát hiện và cắt cạnh chéo với độ chính xác 225 trên 225 qua 4 chi và 3 bộ vi khuẩn mà không cần bất kỳ nhãn MIC nào.

## Slide 9: Key Innovation 3 & 4: AdaptiveTransfer & SelfTau

Ở tầng mô hình hóa, hai cải tiến giúp vượt qua dịch chuyển giữa các bệnh viện và các loài. AdaptiveTransfer dùng kiểm chứng chéo lồng 3 fold ngay trong tập huấn luyện đích: với thuốc dùng chung cơ chế như gentamicin trên K. pneumoniae, nó giữ tiên nghiệm mạnh; ngược lại với cefoxitin nơi cơ chế chuyển sang carbapenemase, nó tự tắt tiên nghiệm tới 90% số lần để học đúng blaKPC, blaNDM-1 và blaOXA-48. Trong khi đó, SelfTau neo khoảng cách giữa các ngưỡng MIC bị khuyết về 1 logit mỗi bậc pha loãng hai lần, chữa dứt điểm lỗi sụp đổ ngưỡng khi đổi máy xét nghiệm giữa các châu lục.

## Slide 10: Key Innovation 5 & Extension: w_prog_ess & QRDR/Porin

Hai mảnh ghép cuối cùng giải quyết dịch chuyển phân bố và đột biến điểm. Dưới dịch chuyển lục địa, độ phủ Conformal không trọng số tụt xuống còn 76,48%. Mô đun w_prog_ess ước lượng tỉ số mật độ trong không gian tiên lượng gọn gàng và dùng thuật toán chia đôi ép sàn Kish ESS tối thiểu 15%, kéo độ phủ về chuẩn 90,50% mà không đụng vào nhãn test. Song song đó, nhánh mở rộng QRDR và Porin trích 8 đặc trưng không giám sát từ gyrA, parC, OmpF và OmpC, giúp tăng mạnh độ chính xác cho nhóm fluoroquinolone và dữ liệu theo thời gian.

## Slide 11: 3. Blind Multi-Order Dataset & Anti-Leakage Design

Về dữ liệu, toàn bộ 26.780 mẫu MIC kiểm thử ngoài đều được lọc nghiêm ngặt: 100% đo bằng phương pháp phòng thí nghiệm pha loãng mg/L, 0% khoanh giấy khuếch tán và 0 trùng lặp BioSample trên toàn bộ 4.503 bộ gen. Dữ liệu phủ ba bộ vi khuẩn khác nhau gồm Enterobacterales, Moraxellales và Pseudomonadales với 669 protein RefSeq duy nhất. Mọi thống kê tiền xử lý, tâm hóa đồ thị, chọn siêu tham số và hiệu chuẩn Conformal đều được khóa chặt bên trong tập huấn luyện để chống rò rỉ tuyệt đối.

## Slide 12: Training Convergence: Real L-BFGS-B Optimization

Biểu đồ này ghi lại đường cong hội tụ thực tế của bộ tối ưu L-BFGS-B trên dữ liệu thật A. baumannii imipenem. Cả hàm mất mát huấn luyện lẫn kiểm định đều giảm trơn tru và hội tụ nhanh trong vòng 15 đến 35 bước lặp, trong khi chuẩn đạo hàm giải tích giảm nhanh xuống dưới ngưỡng dừng.

## Slide 13: Hyperparameter Stability: Wide Flat Sensitivity Plateaus

Slide này chứng minh các siêu tham số mặc định không hề bị chọn theo cảm tính hay ăn khớp tập test. SelfCoreDecouple cho kết quả chính xác 100% giống hệt nhau trên cả 5 điểm lưới, còn SelfTau và w_prog_ess đều nằm giữa vùng cao nguyên phẳng rộng gấp 7 đến 16 lần.

## Slide 14: 4. Result 1: Catalog-Free Salmonella & LOFO Transfer

Bước sang phần kết quả thực nghiệm. Trước hết, trên 10 serovar Salmonella hoàn toàn chưa thấy với 14.683 mẫu MIC, UniMIC-ESM2 không dùng bảng tra gen thuốc đạt tỉ lệ VME chỉ 2,12%, tức 46 ca sót trên 2.172 ca kháng, tương ứng độ nhạy ca kháng 97,88% đồng thời vẫn loại trừ chắc chắn 83,05% ca nhạy cảm. Độ phủ Conformal đạt 91,51%, AUROC đạt 0,9847 và log-likelihood đạt -0,9606 nats. Đặc biệt ở bài kiểm tra che hoàn toàn cả họ gen LOFO, mô hình chuyển giao thành công 4 trên 5 họ gen trong khi 3-mer và mô hình rời rạc chỉ đạt 0 trên 5.

## Slide 15: Result 1B: Fair Unweighted ML Decomposition

Để đối chứng công bằng nhất với các mô hình học máy cổ điển, chúng em loại bỏ hoàn toàn trọng số lớp gây lệch xác suất trên GBDT, Random Forest và MLP, thậm chí đưa chính đặc trưng đồ thị ESM-2 của chúng em vào cho GBDT. Kết quả tách bạch rất rõ: đồ thị ESM-2 tự nó giúp GBDT tăng 7,1 điểm phần trăm AUROC. Tuy nhiên, nếu thiếu mô hình hồi quy kiểm duyệt và cận trên Conformal, các mô hình cây không trọng số bị vọt VME lên tới 41,7% đến 49,4%, bỏ sót khoảng 1.000 ca kháng thuốc. UniMIC-ESM2 vừa giảm VME từ 20 đến 23 lần, vừa thắng có ý nghĩa thống kê toàn bộ 5 đối thủ về log-likelihood.

## Slide 16: Result 2 & 3: SelfCoreDecouple & Cross-Genus Few-Shot

Khi chuyển sang các chi vi khuẩn khác là E. coli và K. pneumoniae, SelfCoreDecouple lập tức giải cứu dự báo không cần nhãn trên E. coli: số ca kết luận chắc chắn với cefoxitin tăng 15 lần từ 5,2% lên 77,5%, và với amoxicillin/clavulanate tăng 195 lần từ 0,3% lên 50,8%. Khi có thêm ít mẫu gán nhãn từ 20 đến 50 chủng đích, AdaptiveTransfer giảm VME trên K. pneumoniae đa kháng gấp 10 lần ngay tại 20 mẫu (từ 33,8% xuống 3,3%) và không hề gặp hiện tượng chuyển giao âm.

## Slide 17: Result 4: Four Real Cross-Continent Shifts & Vitek Causal Test

Ở kịch bản triển khai xuyên lục địa giữa Bắc Mỹ, Châu Âu và Đông Nam Á, mô hình không điều chuẩn ngưỡng bị sụp đổ nặng tới -13,85 nats trên thuốc nalidixic acid và độ phủ Conformal tụt xuống 76,48%. Nhờ kết hợp SelfTau và w_prog_ess, log-likelihood trên nalidixic acid tăng vọt +11,85 nats, trung bình 4 chiều lục địa tăng từ -2,289 lên -1,355 nats, vượt cả phiên bản dùng ngưỡng Salmonella, còn độ phủ Conformal hồi phục chuẩn lên 90,50%. Phép thử nhân quả thu hẹp khung đo theo chuẩn máy Vitek khẳng định SelfTau thắng tuyệt đối 6 trên 6 kháng sinh.

## Slide 18: Result 5: Multi-Order (CRAB6, Paer6), Temporal & QRDR/Porin

Ở thử nghiệm mở rộng đa bộ vi khuẩn và theo thời gian, chúng em chứng minh hệ thống mở rộng tốt sang hai bộ vi khuẩn xa hơn và biến đổi theo thời gian. Với nhánh QRDR và Porin trên E. coli tương lai giai đoạn 2013 đến 2022, mọi độ đo đều tăng đồng loạt: log-likelihood tăng +0,404 nats, EA tăng lên 84,3% và VME ciprofloxacin giảm về đúng 0,00%. Trên bộ vi khuẩn thứ hai A. baumannii CRAB gồm 6 thuốc, UniMIC đứng số 1 về log-likelihood (-0,9061) với AUROC carbapenem 0,9045. Trên bộ vi khuẩn thứ ba P. aeruginosa, UniMIC đứng số 1 cả về log-likelihood lẫn AUROC, thắng tuyệt đối 30 trên 30 trước GBDT.

## Slide 19: Statistical Verification: Paired Bootstrap & Wilcoxon Tests

Mọi khẳng định vượt trội đều được kiểm định thống kê chặt chẽ bằng paired Bootstrap 2.000 lần lặp và kiểm định Wilcoxon hai phía trên từng cặp đơn vị đánh giá. Như bảng tóm tắt cho thấy, khoảng tin cậy 95% đều dương rõ rệt và giá trị p rất nhỏ trên cả Salmonella, chuyển giao liên chi, mở rộng QRDR và hai bộ vi khuẩn Order 2, Order 3.

## Slide 20: 5. Honest Limits, Clinical SOP & Future Work

Cuối cùng, chúng em trình bày thẳng thắn những giới hạn thực tế của hệ thống. Theo chuẩn FDA cho thiết bị xét nghiệm độc lập, VME phải dưới 1,5% và EA đạt ít nhất 90% trên mọi thuốc. Vì các cơ chế ngoài vùng mã hóa như đột biến promoter hay bơm đẩy điều hòa ở P. aeruginosa vẫn tạo trần sinh học, UniMIC-ESM2 được định vị trung thực là công cụ giám sát bộ gen và phân tầng rủi ro lâm sàng. Quy trình triển khai khuyến nghị gồm tách lõi không nhãn tại bệnh viện, hiệu chuẩn lại sau mỗi 50 chủng mới và chuyển các ca giáp ranh đi nuôi cấy. Hướng mở rộng tiếp theo là mã hóa vùng promoter, dự báo kháng sinh mới với ChemBERTa-2 và kiểm chứng tiến cứu tại bệnh viện.

## Slide 21: Thank You & Q&A

Phần trình bày của em đến đây là kết thúc. Em xin trân trọng cảm ơn thầy cô đã lắng nghe và rất mong nhận được câu hỏi cũng như góp ý từ hội đồng ạ.
