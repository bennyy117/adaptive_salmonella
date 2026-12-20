"""Deck 112, tieng Viet: tong ket nhung gi da nghien cuu. Thanh cong va co tiem nang viet ra tung slide; moi huong truot don vao mot slide.
Theo yeu cau 13/12/2026: chu den nen trang, mot mau chu, khong gach ngang, khong cham noi (build_newgap_deck.clean chan san cac ky tu ay).
"""
import importlib.util
from pathlib import Path
from pptx import Presentation
from pptx.util import Inches

ROOT = Path(__file__).resolve().parents[2]
_s = importlib.util.spec_from_file_location("vi", ROOT / "code/gr1_reads/build_newgap_deck.py")
vi = importlib.util.module_from_spec(_s); _s.loader.exec_module(vi)
blank, text, table, body, BIG = vi.blank, vi.text, vi.table, vi.body, vi.BIG
OUT = ROOT / "slides/112_what_we_found_vi.pptx"


def tieu_de(prs):
    s = blank(prs)
    text(s, 0.72, 3.05, 11.9, 1.4, ["Đã nghiên cứu được gì"], size=BIG, bold=True)
    for sh in list(s.shapes):  # slide dau chi giu tieu de, bo so trang
        if sh.has_text_frame and sh.text_frame.text.strip() == "01":
            sh._element.getparent().remove(sh._element)


def du_lieu(prs):
    s = blank(prs, "Dữ liệu và cách làm")
    table(s, [
        ["Nhóm", "Số bộ gen", "Nguồn"],
        ["Cohort nội bộ", "1.167 Typhimurium", "Chương trình NARMS của CDC, 2015 tới 2022"],
        ["Cohort ngoài", "2.518, tám serovar", "Cơ sở dữ liệu BV BRC"],
        ["Quét cơ sở dữ liệu", "24.002 bản ghi", "Mọi bản ghi Salmonella có kháng sinh đồ trên BV BRC"],
    ], top=1.35, first_col=3.6, row_h=0.50)
    body(s, ["Với mỗi bộ gen, em gọi gene kháng bằng một bảng tra 30 họ gene, so với kháng sinh đồ đo trong phòng thí nghiệm, rồi đi tìm "
             "nguyên nhân ở từng ô mà hai bên không khớp.",
             "Mỗi vòng phân tích được tiền đăng ký trước khi mở dữ liệu: câu hỏi, dự đoán đánh số kèm độ tin, và quy tắc đọc kết quả viết sẵn. "
             "Dự đoán trượt được báo là trượt, không sửa lại cho đẹp."], top=3.75, height=3.0)


def bang_tra(prs):
    s = blank(prs, "Không mô hình học nào hơn bảng tra gene")
    body(s, ["Em thử hai lớp mô hình học trên cùng dữ liệu: GCN của đồ án GR1 và hồi quy L1. Không cái nào hơn bảng tra 30 họ gene. Bản GCN "
             "đã công bố có đầu ra sụp; sửa xong thì nó gọi đúng cùng những bộ gen mà bảng tra gọi, nghĩa là nó học lại chính bảng tra.",
             "Phép thử gắt nhất: chỉ xét những bộ gen bảng tra gọi nhạy, một mô hình huấn luyện trên cohort này và kiểm trên cohort kia cho "
             "diện tích ROC 0,481, tức kém cả tung đồng xu, và bắt được 0 trên 41 ca kháng. Không còn gì trong gene để mô hình nhặt thêm.",
             "Ý nghĩa: phần dư không phải lỗi của mô hình. Nguyên nhân phải nằm ở chỗ khác, và các slide sau đi tìm nó."], top=1.45, height=5.2)


def khong_phai_nhieu(prs):
    s = blank(prs, "Phần dư không phải nhiễu của phép đo")
    body(s, ["Nếu chỗ lệch chỉ là nhiễu khi đọc MIC, hai chủng cùng kiểu gen mà lệch nhãn phải cách nhau đúng một bậc nhân đôi. Trong 29.906 "
             "cặp sinh đôi lệch nhãn của cohort nội bộ, 99,93 phần trăm cách nhau từ hai bậc trở lên, trong khi một mô hình nhiễu một bậc chỉ "
             "sinh ra 2,6 tới 17,6 phần trăm.",
             "Nhiễu một bậc có thật, nhưng nằm gọn trong dải trung gian, 91 ô mà giám sát vẫn vứt đi. Ở hai thuốc mà thang MIC còn phân giải, "
             "chín trên mười ô bị bỏ sót nằm ở đỉnh thang: đó là chủng kháng mạnh, không phải chủng sát ngưỡng.",
             "Một giới hạn phải nói: các cặp dùng chung bộ gen, 29.906 cặp dựa trên 42 bộ gen ở phía ít hơn, và sulfisoxazole là ngoại lệ."],
         top=1.45, height=5.2)


def gene_vang(prs):
    s = blank(prs, "Gene kháng vắng hẳn trong ADN đã giải trình tự")
    body(s, ["Đây là phát hiện trung tâm. Em đọc thẳng đọc thô của từng ô bị bỏ sót, không qua bản lắp ráp. Ở 74 trên 86 ô soi được, không có "
             "gene nào của lớp thuốc ấy, kể cả ở mức vết, trong khi đối chứng dương đều thấy gene ở độ phủ một bản sao.",
             "Nên đây không phải lỗi tin sinh học đánh rơi gene: gene không có ở đó. Một chủng kháng mà không mang gene kháng nào thì khó giải "
             "thích bằng sinh học, và dễ giải thích nếu canh cấy đem đo không phải canh cấy đem giải trình tự. Nhiều bộ gen còn bị bỏ sót ở "
             "nhiều lớp thuốc cùng lúc.",
             "Em kiểm thêm ở mức protein để bắt cả họ hàng xa của gene đã biết. Sau khi trừ nền đúng cách, chỉ 5 trên 73 ô vượt nền, và vượt rất "
             "mỏng. Phép đo ấy có nhạy thật: ở 18 trên 19 bộ gen kháng đúng, nó tìm lại đủ mọi họ gene mà bản lắp ráp đã gọi."],
         top=1.45, height=5.2)


def locus(prs):
    s = blank(prs, "Không có đột biến ở bơm đẩy hay porin")
    body(s, ["Cách đọc đối thủ còn lại là một cơ chế không mắc phải: hỏng một gene điều hoà như ramR, acrR hay marR thì bơm AcrAB TolC mở ra, "
             "hỏng một porin thì thuốc vào tế bào ít đi. Hai cơ chế ấy tác động lên beta lactam, chloramphenicol và tetracycline, phần lớn các "
             "thuốc của bài, và trước đợt này chưa vòng nào nhìn vào đấy.",
             "Em dựng lại bảy locus nhiễm sắc thể từ đọc thô của 46 bộ gen Typhimurium. Hiệu chuẩn trước, trên ba bộ gen công khai có đột biến "
             "ramR đã được chú giải: tìm lại đủ ba trên ba, một ca lệch một codon, và không một dương tính giả nào trên bộ gen cùng serovar với "
             "tham chiếu.",
             "Kết quả: không bộ nào trong 17 bộ gen bỏ sót mang đột biến mất chức năng ở bất kỳ gene nào trong bảy, và 19 bộ sinh đôi cũng "
             "không. Bốn dự đoán tiền đăng ký đều đạt. Hai bộ bỏ sót mang một SNP ở vùng điều hoà marO mà không sinh đôi nào mang, nhưng hai "
             "sinh đôi mang SNP cách đó ba base, 2 trên 17 so với 2 trên 19, nên đó là chỗ hay biến đổi chứ không phải tín hiệu.",
             "Giới hạn: năm trong bảy gene đã được chú giải chuẩn soi sẵn, nên với chúng đây là phép đối chiếu; và phép đo không đo mức biểu hiện."],
         top=1.45, height=5.2)


def lo_hoi_cuu(prs):
    s = blank(prs, "Một lô hồi cứu, và không phải do một phòng")
    body(s, ["15 trên 16 bộ gen bị bỏ sót mà trống gene là chủng 2015 và 2016 được giải trình tự hồi cứu, hai tới ba năm sau khi thu. Bảng tra "
             "bỏ sót 29 trên 413 ô kháng ở hai năm ấy, so với 9 trên 508 ở 2017 tới 2022. Bốn trong mười sáu bộ gen nằm cạnh một mẫu có kiểu gen "
             "khớp đúng kiểu hình của nó, so với 0,26 kỳ vọng.",
             "Một sự cố ở một phòng gửi mẫu duy nhất sẽ sinh ra đúng hình ảnh này. Nên em phân tầng theo mười vùng gửi mẫu của NARMS: hiệu ứng "
             "thời kỳ vẫn đứng trong lòng từng vùng, tỉ số chênh Mantel Haenszel 3,41 với p 0,0012, độ lớn đồng nhất giữa các vùng, và ô bỏ sót "
             "nằm ở sáu vùng khác nhau.",
             "Giới hạn: một vùng gồm nhiều phòng, nên phép này loại trừ chuyện một phòng duy nhất giải thích hết, chứ không loại trừ sai sót "
             "phòng thí nghiệm nói chung."], top=1.45, height=5.2)


def xoay(prs):
    s = blank(prs, "Mười ba lượt giải trình tự bị xoay một vị trí")
    body(s, ["Đây là lần duy nhất em bắt được cơ chế tận tay. Trong một lô của FDA năm 2012, bộ gen của mười ba lượt liền nhau khớp với serovar "
             "ghi cho lượt kế tiếp, mười ba trên mười ba, lượt cuối vòng về lượt đầu. Trong 200.000 lần xếp ngẫu nhiên, không lần nào đạt "
             "mười ba trên mười ba.",
             "Mô hình trượt một vị trí đã đoán đúng trước bộ gen của hai bản ghi chưa ai mở. Đọc thô xác nhận các bộ gen ấy. Và kháng sinh đồ "
             "đi theo phép xoay: bản ghi kế tiếp kháng đúng sáu thuốc mà gene của bộ gen ở lượt trước giải thích.",
             "Lệch kiểu này còn lặp lại ở vài dự án khác trên BV BRC. Dữ liệu công khai không cho biết là đọc bị lệch hay bảng metadata bị lệch, "
             "và chưa phòng thí nghiệm nào xác nhận."], top=1.45, height=5.2)


def hai_kieu_loi(prs):
    s = blank(prs, "Hai kiểu lỗi bản ghi, chỉ một kiểu có hại")
    body(s, ["Bản ghi có bộ gen trái với serovar ghi trên nhãn thì dồn vào chỗ bảng tra gọi sai: 5 trên 83 bộ gen có ô sai, so với 21 trên "
             "2.435 bộ gen gọi đúng.",
             "Nhưng không phải bản ghi trái nào cũng là nhầm bộ gen. Trên 575 ô phân biệt ở cả cơ sở dữ liệu, bộ gen hợp kiểu hình của chính bản "
             "ghi 478 lần và hợp của hàng xóm 97 lần: phần lớn chỉ là nhãn serovar ghi sai, vô hại cho việc đoán kháng thuốc. Phần nhầm bộ gen "
             "là thiểu số, nhưng dày gấp 4,48 lần ở bản ghi trái so với đối chứng.",
             "Nên quy trình hai bước: so serovar suy từ bộ gen với bản ghi để bắt cờ, rồi xem gene khớp kiểu hình của ai để tách nhãn sai vô hại "
             "khỏi bộ gen bị gắn nhầm."], top=1.45, height=5.2)


def ra_ngoai(prs):
    s = blank(prs, "Ra ngoài cả hai cohort")
    body(s, ["Trên 936 bản ghi công khai không thuộc hai cohort, bản ghi trái serovar mang ô sai 22,2 phần trăm, so với 13,0 phần trăm ở đối "
             "chứng khớp serovar, gấp 1,71 lần. Kiểu sai cũng khác: báo nhầm dày hơn hẳn, tỉ số chênh 4,28, đúng chiều chờ đợi khi bộ gen "
             "mang gene mà canh cấy đem đo không có.",
             "So trong lòng từng dự án, liên hệ vẫn còn, Mantel Haenszel 1,75, nên khác biệt giữa các dự án không tạo ra nó. Nhưng độ lớn không "
             "đồng nhất giữa các dự án: đó là vài sự cố trong vài dự án, không phải một tỉ lệ nền của cơ sở dữ liệu.",
             "Và cờ serovar không phải cách đếm gene gián tiếp: hiệu chỉnh theo lượng gene thì tỉ số chênh còn tăng, từ 1,92 lên 2,17."],
         top=1.45, height=5.2)


def kiem_ngoai(prs):
    s = blank(prs, "Phép tìm gene được kiểm từ bên ngoài")
    body(s, ["Toàn bộ lập luận đứng trên phép tìm gene của chính em, nên em so nó với một chú giải không phải của em: NDARO do BV BRC chạy "
             "trên cùng 917 bản lắp ráp. Hai bên khớp nhau ở 3.666 trên 3.668 ô lớp thuốc.",
             "Hai chỗ lệch duy nhất là một gene sul1 bị cắt đúng ở mép contig, đã đo chứ không suy đoán. Phép đọc nhanh của em cũng khớp phép "
             "cửa sổ 100 base ở 380 trên 380 ô.",
             "Cả bản thảo cũng được kiểm theo cùng tinh thần ấy: mọi con số trong chính văn truy được về một tệp do máy viết, và một đường tính "
             "lại độc lập chạy 1.328 phép kiểm, không chỗ nào lệch."], top=1.45, height=5.2)


def nho(prs):
    s = blank(prs, "Cơ chế này có thật, và nhỏ")
    body(s, ["Ở dữ liệu công khai, bản ghi trái serovar giải thích chừng 2 tới 3 phần trăm số bản ghi có ô sai. Em bootstrap con số ấy hai cách. "
             "Lấy lại mẫu theo bản ghi: 0,6 tới 3,8 phần trăm. Lấy lại mẫu theo cả dự án, vì bản ghi cùng dự án không độc lập: âm 0,2 tới 5,4 "
             "phần trăm, tức chứa cả không.",
             "Đây là con số làm bài yếu đi, và em giữ nó vì nó đúng. Nó chặn bài khỏi bị đọc thành lỗi xuất xứ giải thích phần lớn chỗ lệch "
             "giữa kiểu gen và kiểu hình.",
             "Đóng góp của bài vì thế không phải cỡ của cơ chế, mà là giải phẫu phần dư: chứng minh một phần của nó là lỗi xuất xứ mẫu chứ "
             "không phải sinh học, đo được bằng dữ liệu công khai, và tách được bằng một bước kiểm rẻ."], top=1.45, height=5.2)


def bao_nham(prs):
    s = blank(prs, "Có tiềm năng: báo nhầm có dấu riêng ở mức vết")
    body(s, ["Báo nhầm, tức bảng tra gọi kháng mà phòng thí nghiệm đo nhạy, có giải phẫu khác hẳn bỏ sót. 66 trên 77 ô báo nhầm có gene ở độ "
             "phủ một bản sao: gene có thật, nên chỗ sai nằm ở phía kiểu hình hoặc danh mục, trong đó có cả 23 ô ceftriaxone với blaHERA.",
             "Đáng chú ý nhất: 7 trong 11 ô báo nhầm nội bộ mang gene ở chỉ 12 tới 44 phần trăm độ phủ một bản sao, tức một plasmid chỉ có ở một "
             "phần canh cấy. Trong 190 ô gọi đúng bốc ngẫu nhiên, không ô nào ở mức vết. Mức vết vì thế là một dấu có thể dùng để sàng báo nhầm.",
             "Còn mở: chưa phân biệt được plasmid ở một phần quần thể với chuyện lẫn mẫu."], top=1.45, height=5.2)


def mot_dong(prs):
    s = blank(prs, "Câu hỏi mở đáng làm nhất: mười sáu bộ gen là một dòng")
    body(s, ["11 trên 16 bộ gen bị bỏ sót nằm trong cùng một cụm dòng dựng từ SNP bộ gen lõi. So với bộ gen cùng thời kỳ có nhãn kháng, xác "
             "suất ngẫu nhiên là 0,001. Và dòng mạnh hơn thời kỳ: trong cụm, 10 trên 23 bộ gen có nhãn kháng mà trống gene, ngoài cụm 5 trên 97; "
             "còn chênh lệch theo thời kỳ bên trong cụm thì không đạt.",
             "Điều này mở ra một cách đọc chưa thử: một nhánh mang cơ chế ngoài danh mục. Hai điều chống lại nó. Cụm ấy chính là dòng nhạy lớn "
             "của cohort, nghèo nhãn kháng gấp ba rưỡi. Và ở cohort ngoài, các bộ gen tương ứng không dồn dòng: chúng trải sáu serovar và bảy ST, "
             "gần một nửa ở ST hiếm kháng.",
             "Em báo kết quả này dù nó làm yếu câu chuyện lô hồi cứu. Nó không mù: nhãn cụm đã in từ trước."], top=1.45, height=5.2)


def cach_lam(prs):
    s = blank(prs, "Cách làm, và vì sao tin được")
    table(s, [
        ["Sổ sách", "Con số"],
        ["Phép thử thật từ đêm thứ hai, trong đó trượt", "674 và 216"],
        ["Phép thử thật mọi đợt, trong đó trượt", "732 và 229"],
        ["Phép kiểm của đường tính lại độc lập", "1.328, không chỗ nào lệch"],
        ["Lần kiểm toán độc lập trên chữ bản thảo", "mười ba"],
    ], top=1.35, first_col=7.0, row_h=0.48)
    body(s, ["Mỗi vòng được tiền đăng ký trước khi mở dữ liệu, và mỗi dự đoán trượt nằm trong bài kèm lý do. Các lần kiểm toán tìm ra và sửa "
             "hết những chỗ nói quá, kể cả những lỗi do chính lần sửa trước sinh ra."], top=4.15, height=2.4)


def that_bai(prs):
    s = blank(prs, "Những hướng đã trượt")
    table(s, [
        ["Hướng đã thử", "Vì sao không thành"],
        ["GCN của đồ án GR1", "Đầu ra sụp; sửa xong chỉ học lại bảng tra"],
        ["Phép hậu kiểm sinh đôi làm sản phẩm", "NARMS đã đo lại mọi ô lệch, rẻ hơn và đủ hơn"],
        ["Thu hẹp danh mục gene", "Có lãi ở cohort này, sang cohort kia thì hại"],
        ["Công cụ bắt báo nhầm", "84,5 phần trăm nằm trên kiểu gen chưa từng gặp"],
        ["Dấu bộ gen ngắn hơn sinh đôi", "Không lặp lại ở cohort ngoài"],
        ["Lô hồi cứu ở cohort ngoài", "Không lặp lại, lẫn với tuổi của chủng"],
        ["Phép thử mất plasmid khi lưu trữ", "Không bắt được mất hoàn toàn"],
        ["Liên hệ gấp đôi ngoài cohort", "Chỉ 1,92, dưới ngưỡng đặt trước"],
        ["Bốn dự đoán về dự án PRJNA183848", "Trượt cả bốn"],
        ["Tiêu chí hợp hàng xóm", "Bộ gen trống gene hợp mọi bản ghi nhạy"],
        ["Ngưỡng của phép đọc protein", "Hiệu chuẩn trên chuỗi ngẫu nhiên, sai nền"],
        ["Độ lớn đồng nhất giữa dự án", "Breslow Day bác, p 0,0021"],
    ], top=1.2, first_col=5.0, row_h=0.405)
    text(s, 0.72, 6.6, 11.9, 0.4, ["Tính chung, 229 trên 732 dự đoán tiền đăng ký đã trượt, và tất cả đều nằm trong bài."])


def con_lai(prs):
    s = blank(prs, "Bài báo đang ở đâu")
    body(s, ["Bản thảo để nộp đã xong, nhắm Microbial Genomics: tóm tắt dưới 250 chữ, bảy hình, danh mục tài liệu đầy đủ, mọi khẳng định có "
             "nguồn. Các phát hiện ở trên đều đã viết vào bài, kể cả những cái làm bài yếu đi.",
             "Còn thiếu ba việc chỉ người làm chủ dự án làm được: một xác nhận từ phòng thí nghiệm giữ chủng, thông tin tác giả và nguồn tài "
             "trợ, và đưa mã cùng các tệp kết quả lên một kho công khai.",
             "Câu hỏi khoa học đáng làm tiếp nhất là mười sáu bộ gen một dòng: một cohort thứ ba với cụm SNP chuẩn sẽ trả lời được đó là một "
             "nhánh sinh học hay chỉ là cái kho mà bộ gen bị gắn nhầm hay được rút ra."], top=1.45, height=5.2)


ORDER = [tieu_de, du_lieu, bang_tra, khong_phai_nhieu, gene_vang, locus, lo_hoi_cuu, xoay, hai_kieu_loi, ra_ngoai, kiem_ngoai,
         nho, bao_nham, mot_dong, cach_lam, that_bai, con_lai]


def build():
    prs = Presentation()
    prs.slide_width, prs.slide_height = Inches(13.333), Inches(7.5)
    vi.PAGE["n"] = 0
    for f in ORDER:
        f(prs)
    prs.save(OUT)
    print(f"viet {OUT} voi {len(prs.slides)} slide")


if __name__ == "__main__":
    build()
