"""Slide dinh chinh dem thu hai muoi (08/12/2026) cho deck 74 toi 78, ban tieng Viet.

Cac cau ve GCN cua GR1 la ve ban da cong bo, dau ra da sup, khong ve kien truc. Nguon: results/gr1_gcn/readout_20261114
(thang 11: collapse_measurements.json, test_evaluation.csv) va results/gr1_era_20261208/part_cn_console.txt.
"""


def slide(prs, blank, body, deck):
    lead = {
        "74": "Slide về GCN ở ngân sách của luật đọc 59 ca kháng bị bỏ sót như một tính chất của GCN của GR1.",
        "75": "Các slide về điều GCN nhìn thấy đọc GCN của GR1 như xếp ngang năm con số tóm tắt đồ thị và kém một bảng tra dòng.",
        "76": "Slide trong dòng đọc GCN của GR1 như xếp ngược bên trong một dòng, 0,397.",
        "77": "Slide vượt thời kỳ đọc GCN của GR1 như xếp ngược trong dòng cả khi vượt thời kỳ, 0,454.",
        "78": "Slide trong dòng dẫn GCN của GR1 ở mức 0,397 để so.",
    }
    s = blank(prs, "Đính chính, thêm ở đêm thứ hai mươi")
    body(s, [lead[deck] + " Điều ấy chỉ đúng với bản đã công bố.",
             "Em đã không đọc các thí nghiệm GCN tháng 11 của dự án. Chúng cho thấy đầu ra của bản đã công bố bị sụp: 36 tới 41 "
             "trên 64 đơn vị ẩn ở đầu phân loại chết trên mọi bộ gen, và ở ba thuốc không bộ gen nào đạt được xác suất 0,5. Chỉ "
             "thêm một bước chuẩn hóa sau phép gộp thì diện tích ROC tập kiểm từ 0,758 lên 0,897.",
             "Mô hình đã chữa ấy xếp đúng trong dòng, 0,661 so với 0,397, và hơn bảng tra dòng. Nên điều các slide này nói về GCN "
             "là về bản đã công bố với đầu ra đã sụp, không về kiến trúc. BW1 tới BW4 đã có đáp án trên đĩa từ trước, nên "
             "không còn tính là phép thử."], top=1.5, height=5.2)
