# Phản biện dự kiến cho bài Q1, và bài đang trả lời được tới đâu (24/12/2026)

Em viết tệp này sau hai lượt soát độc lập, để biết trước những câu người phản biện gần như chắc sẽ hỏi. Mỗi mục: câu hỏi, bài đang trả lời thế nào,
và còn hở gì.

1. **"Bằng chứng cơ chế phần lớn đến từ một serovar, một chương trình."** Trả lời: phần đọc thô đứng ở cả hai cohort (74 trên 86 ô bỏ sót đã soi vắng
   gene); dòng chủng nhạy ở cohort ngoài nhất quán nhưng mỏng; chuyện lô không lặp lại và bài nói thẳng như vậy. Còn hở: một cohort có độ phân giải
   dòng mịn hơn MLST (cụm SNP của NCBI Pathogen Detection) và có lý lịch lấy mẫu rõ.
2. **"Vắng gene đã biết trong đọc thô vẫn hợp với một cơ chế chưa biết."** Trả lời: bỏ sót ở nhiều lớp thuốc cùng lúc, MIC ở đỉnh thang (ở hai thuốc
   thang còn phân giải), dòng chủng nhạy, mẫu đứng cạnh trùng kiểu gene. Còn hở: với từng bộ gen riêng thì không loại hẳn được; bài đã ghi ở phần giới hạn.
3. **"Không có dữ liệu đo lại."** Còn hở lớn nhất. Cột "Is Lost Resistance On Retest" có trên Dryad nhưng cần đăng nhập; chỉ người làm chủ dự án tải
   được (hướng dẫn ở `TOM_TAT_KHUNG_VI.md`).
4. **"CDC có biết gì về lô 2015 tới 2016 không?"** Còn hở: cần hỏi người giữ cohort (danh sách hỏi sẵn ở `results/gr1_catalog_20261208/hoi_lab_bo_gen.csv`).
5. **"Các cặp sinh đôi không độc lập."** Trả lời: bài nay ghi mức bộ gen: 29.906 cặp đứng trên 42 bộ gen ở phía ít hơn, 34 bộ cách cả sinh đôi gần nhất
   từ hai lần nhân đôi; sulfisoxazole là ngoại lệ.
6. **"Phép soi đọc thô tự viết, độ nhạy ra sao?"** Trả lời: đối chứng dương 19 trên 19, mọi gene bản lắp ráp gọi đều thấy trong đọc thô, giới hạn vết
   chừng 2 phần trăm tế bào. Còn hở: chạy một công cụ chuẩn đọc thô (ví dụ KMA với ResFinder) trên vài chục bộ gen để đối chiếu; đây là việc em làm
   được nếu tải công cụ được phép.
7. **"Danh mục và các ngưỡng soát có phải tự chọn cho đẹp không?"** Trả lời: 81 tổ hợp ngưỡng cho cùng số ô sai (đợt DU), danh mục soát chéo cohort để
   khỏi rò rỉ.
8. **"Plasmid ở một phần quần thể hay nhiễm mẫu?"** Trả lời: bài ghi cả hai, nhãn hậu nghiệm, chỉ ở ba bộ gen. Còn hở: tìm vị trí dị hợp (hai alen ở một
   điểm SNP) trong đọc thô để xem có hai chủng trong mẫu không.
9. **"Ca blaVIM là đánh rơi hay nhiễm?"** Trả lời: chưa phân định. Thông tin thêm (hậu nghiệm): bộ gen 192955.369 là Kentucky ST198 thu từ người năm 2010,
   bản lắp ráp dài 4,84 Mb trong 48 contig, tức không phình như khi lẫn cả một bộ gen khác; sul1 trong đọc thô cũng ở 4,8 lần, hợp với một integron
   lớp 1 mang blaVIM trên plasmid nhiều bản sao (`results/doc_tho_20261224/part_blavim_meta_console.txt`,
   `part_fo_hau_nghiem_console.txt`). Đáng hỏi NCBI hay CDC.
10. **"Khuyến nghị có quá tay không?"** Trả lời: đã giảm giọng sau hai lượt soát ("probably understates", "best explained by").
11. **"191 dự đoán sai trên 598 có làm yếu bài không?"** Trả lời: đó là điểm mạnh về minh bạch; bảng đầy đủ để ở phụ lục, kèm hiệu chuẩn độ tin.
12. **"Sao lại có GCN trong một bài phân tích phần dư?"** Trả lời: chỉ để chứng minh bảng tra là trần; có thể chuyển chi tiết GCN xuống phụ lục nếu tạp
    chí giới hạn chữ.
13. **"Sao không dùng SISTR hay SeqSero2 để định serovar từ bộ gen?"** Trả lời: bài dùng MLST bảy gene do BV-BRC tính trên cùng bản lắp ráp làm phép kiểm
    chuẩn (C30: 10 trên 10 và 14 trên 14 bản ghi lệch phân giải được đều lệch MLST, so với 4 trên 2.377). Còn hở: chạy SISTR cần cài một công cụ và cơ sở
    dữ liệu của nó; em chưa cài vì cần người làm chủ dự án đồng ý.
14. **"Có thể BV-BRC đã lắp ráp nhầm đọc, chứ không phải lô bị xoay?"** Trả lời: lượt chạy nào cũng thuộc đúng BioSample và serovar BioSample trùng BV-BRC
    (FY1, FY2); đợt GB đếm thẳng đọc thô của bốn lượt trong bộ xoay; và kháng sinh đồ đi theo phép xoay (GC1: bản ghi kế tiếp kháng đúng sáu thuốc mà
    blaCMY-2, sul2, tet(A) của bộ gen ở lượt trước giải thích).
15. **"Đọc bị lệch hay metadata bị lệch?"** Trả lời: dữ liệu công khai không phân biệt được; cần hỏi phòng thí nghiệm của FDA CVM, hoặc so với bản ghi
    NARMS gốc theo tên chủng (bộ dữ liệu NARMS Now của FDA có mã chủng).
16. **"Nếu phần lớn bản ghi trái serovar vẫn dự báo đúng kiểu hình của chính nó, thì cơ chế của các anh còn lại bao nhiêu?"** Đây là câu hỏi nặng nhất
    sau đêm 54, và bài tự nêu trước: trên 575 ô phân biệt, bộ gen hợp chính bản ghi 478 lần và hợp hàng xóm 97 lần. Trả lời: phép kiểm serovar chỉ ra
    **hai** kiểu lỗi; kiểu vô hại (nhãn sai) phổ biến hơn, và bài nói thẳng điều đó. Bằng chứng cho cơ chế không nằm ở phép kiểm serovar mà ở đọc thô
    của chính cohort (gene vắng trong ADN đã giải trình tự ở 74 trên 86 ô bỏ sót quét được). Phép kiểm serovar là phép đo **cỡ** của một phần, không
    phải nền móng của bài.
17. **"Hiệu ứng chỉ 1,71 lần và khoảng 2 tới 3 phần trăm, vậy có đáng đăng không?"** Trả lời: đóng góp của bài không phải cỡ hiệu ứng mà là **giải
    phẫu**: chứng minh một phần tàn dư là lỗi xuất xứ chứ không phải sinh học, đo được bằng dữ liệu công khai, và tách được hai kiểu lỗi bằng một bước
    thứ hai rẻ tiền. Bài cũng nói thẳng rằng phần lớn tàn dư vẫn chưa được giải thích, nên nó không hứa quá.
18. **"Liên hệ ngoài cohort biến mất khi bỏ một dự án nữa. Vậy đó là hiệu ứng chung hay chỉ là vài sự cố?"** Trả lời: **vài sự cố**, và bài viết đúng
    thế. Đó cũng là lý do bài khuyến nghị mỗi chương trình tự đo tỉ lệ của mình chứ không dùng trung bình của cơ sở dữ liệu: tỉ lệ dao động từ 0 trên
    328 bản ghi tới trên 6 phần trăm giữa các dự án cỡ vừa.
19. **"Phép tìm gene là của chính các anh. Lấy gì bảo đảm?"** Trả lời: khớp 3.666 trên 3.668 ô lớp với chú giải NDARO do BV-BRC chạy trên cùng 917 bản
    lắp ráp, và khớp 380 trên 380 ô với phép cửa sổ 100 base của chính bài ở ngưỡng 0,3 và 0,5 (379 trên 380 ở 0,7 và 0,9). Hai chỗ lệch duy nhất là một
    gene sul1 bị cắt đúng ở mép contig, đã đo chứ không suy đoán. Vẫn phải nói: hai đường ống đọc cùng bản lắp ráp, nên đây là đồng thuận giữa hai phép
    gọi gene, không phải độ chính xác với chủng thật.
20. **"Các anh dự đoán sai nhiều quá, sao tin được?"** Trả lời: sổ dự đoán công khai, 639 phép thử thật và 210 lần sai từ đêm thứ hai, mỗi dự đoán có
    tiền đăng ký ghi giờ tạo tệp và ngưỡng đặt trước khi mở dữ liệu. Riêng khoảng này, GL1 trượt vì 1,92 dưới ngưỡng 2 dù p là 0,0017, GO1 trượt vì sai
    hẳn chiều, và cả bốn dự đoán về dự án mới đều trượt. Một bài chỉ báo kết quả đạt thì không kiểm được; bài này cho người đọc đếm cả phần sai.

## Thêm sau kiểm toán toàn bài lần mười một (12/12/2026)

21. **"Một sự cố duy nhất ở một phòng thí nghiệm giải thích hết phần nội bộ của các anh."** Đây là câu nặng nhất còn lại. Toàn bộ lập luận
    "chủng khác" ở cohort nội bộ đứng trên 16 bộ gen, 15 trong đó thuộc một lô hồi cứu 2015 tới 2016, và con số giám sát mở đầu (29 trên 413
    so với 9 trên 508) cũng chính là lô ấy. Một lô tủ đông dán nhãn sai, một bảng tính trượt một dòng, một khay đọc sai thứ tự: bất cứ cái nào
    cũng sinh ra đồng thời bộ gen trống gene, chúng dồn vào số mẫu liền nhau, bốn ca hàng xóm khớp, dòng chủng nhạy, và độ dốc theo thời đại.
    Bài thừa nhận từng mảnh nhưng chưa nói rằng **một** sự cố là đủ. Còn hở: không có phép nào tách phòng thí nghiệm gửi mẫu khỏi thời đại; cần
    trường "phòng thí nghiệm gửi" hoặc mã lô giải trình tự cho 1.167 bộ gen nội bộ, mà dữ liệu trên đĩa không có.
22. **"Phép thử mất plasmid của các anh là phép thử sai chỗ."** Đợt FS so bộ gen gọi **đúng** (0 trên 59 so với 8 trên 61 ở lô giải trình tự
    ngay). Nên nó bắt được mất **một phần** hoặc mất **dần**, chứ không bắt được **mất hoàn toàn** — vì mất hoàn toàn không để lại dấu độ phủ
    dưới một bản sao nào cả, và đó đúng là dạng các ô bỏ sót thể hiện. Trả lời được một nửa: phép dòng chỉ dùng k-mer nhiễm sắc thể nên plasmid
    dùng chung không kéo các bộ gen kháng lại gần nhau được. Còn hở: khoảng cách SNP lõi từ mỗi bộ gen bỏ sót tới hàng xóm nghi là nguồn.
23. **"Chỗ duy nhất các anh chứng minh được cơ chế lại giải thích gần như không gì trong đề tài."** Phép xoay 13 lượt sinh ra 9 ô sai, bảy
    trong đó là **báo nhầm**, tức chỉ hai ô bỏ sót; phép tìm lại cho hai ô bỏ sót và hai ô báo nhầm. Bài nói về **bỏ sót**, còn minh chứng lại
    là hiện tượng **báo nhầm**. Bài có ghi ở Giới hạn (2 trong 13 bộ gen trống allele ngoài là do lệch, 11 chưa giải thích được) nhưng không
    nêu sự chênh ấy thành một câu.
24. **"Lỗi nhãn ở trên cả hai cơ sở dữ liệu giải thích gần hết, vậy đóng góp sinh học của bài là gì?"** Tiêu đề và kết luận của bài ("chủng
    đem giải trình tự khác chủng đem đo") đúng dưới **cả hai** cách đọc, nên nó sống; nhưng câu Importance ("tàn dư phần lớn là tính chất của
    mẫu chứ không của vi khuẩn") và khuyến nghị thực hành (so serovar suy từ bộ gen với bản ghi) là cách đọc **quản lý dữ liệu**, không phải
    cách đọc **sinh học canh cấy**, và bài chưa tách hai cái cho người đọc. Nên trả lời bằng cách nhận hẳn cách đọc yếu hơn và hữu dụng hơn.
25. **"Phần dư của các anh đo trên bảng tra của chính các anh."** Bài đã có 3.666 trên 3.668 so với NDARO và 380 trên 380 so với phép cửa sổ
    của chính bài. Còn hở: tỉ lệ 2 tới 3 phần trăm chưa có khoảng tin, và luật cho phép gọi PRJNA817369 là sự cố trong khi PRJNA183848 thì
    không nằm ở `PREREGISTRATION_GH.md` nhưng bài chưa dẫn ra, nên trông như xử hai dự án hai kiểu.
