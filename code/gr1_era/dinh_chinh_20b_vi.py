"""Slide dinh chinh thu hai cua dem thu hai muoi (08/12/2026) cho deck 77 va 78, ban tieng Viet. Cung noi dung voi ban tieng Anh."""


def slide(prs, blank, body, deck):
    lead = {
        "77": "Deck này trình bày luật blaCARB cho AUG và chuyện ngưỡng streptomycin như phát hiện mới.",
        "78": "Deck này trình bày ca trung gian AUG ngoài cohort mang blaTEM, phần lớn ở Saintpaul, như một phát hiện mới.",
    }
    s = blank(prs, "Đính chính thứ hai, thêm ở đêm thứ hai mươi")
    body(s, [lead[deck] + " Chúng đã có trên đĩa.",
             "Một lượt quét mọi thư mục mà các tệp tổng kết của em không trích đã tìm ra ghi chép ngày 06/12 của dự án: một luật AUG ba mức, "
             "trong đó chỉ có blaCARB thì là trung gian, gọi đúng 64 trên 68 ca trung gian; ca trung gian ngoài cohort mang blaTEM, phần lớn ở "
             "Saintpaul; và với breakpoint NARMS, báo nhầm streptomycin ngoài cohort giảm từ 20 xuống 13. Chuyện khác breakpoint streptomycin "
             "đã được viết ngày 29/11.",
             "Nên phần làm sau của đợt CC và CI là tái phát hiện, và CE2 không còn tính là phép thử. Các phép so đã chấm của CC1 tới CC4 và CI1 "
             "chưa có trên đĩa, nên vẫn tính."], top=1.5, height=5.2)
