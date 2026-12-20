"""Deck 108, tieng Viet: dem thu sau muoi mot va sau muoi hai, cung mot phep thu lam trong du an va trong vung, va hai cau tra loi khac nhau (18 va 20/01/2027)."""
import importlib.util
from pathlib import Path
from pptx import Presentation
from pptx.util import Inches

ROOT = Path(__file__).resolve().parents[2]
_s = importlib.util.spec_from_file_location("vi", ROOT / "code/gr1_reads/build_newgap_deck.py")
vi = importlib.util.module_from_spec(_s); _s.loader.exec_module(vi)
blank, text, table, body, BIG = vi.blank, vi.text, vi.table, vi.body, vi.BIG
OUT = ROOT / "slides/108_inside_the_groups_vi.pptx"


def title(prs):
    s = blank(prs)
    text(s, 0.72, 2.25, 11.9, 1.4, ["Cùng một phép thử làm hai lần", "và hai câu trả lời khác nhau"], size=BIG, bold=True, spacing=6)
    text(s, 0.72, 4.05, 11.9, 2.2, [
        "Cả hai kết quả chính của em đều so hai nhóm mà hai nhóm ấy còn khác nhau ở chỗ làm ra lúc nào và ở đâu. Nên em làm lại mỗi phép so "
        "ngay bên trong cái có thể gây nhầm: dự án ở dữ liệu công khai, vùng gửi mẫu ở cohort của em.",
        "Cả hai liên hệ đều còn. Nhưng một cái có cùng độ lớn khắp nơi, cái kia thì không, và chính chỗ khác ấy quyết định mỗi kết quả được "
        "phép nói gì.",
    ])
    text(s, 0.72, 6.7, 11.9, 0.4, ["18 và 20/01/2027, đêm thứ sáu mươi mốt và sáu mươi hai"])


def why(prs):
    s = blank(prs, "Vì sao một con số gộp có thể dẫn sai")
    body(s, ["Khi em nói bản ghi có bộ gen trái serovar hay có ô sai hơn, hai nhóm ấy lấy từ nhiều dự án giải trình tự cùng lúc. Các dự án khác "
             "nhau về thời kỳ, về phòng thí nghiệm, về bộ thuốc đã thử. Một dự án hay sinh bản ghi trái cũng có thể hay sinh ô sai vì lý do "
             "riêng của nó, và khi ấy liên hệ có thật trong cơ sở dữ liệu mà không có bên trong bất kỳ dự án nào của nó.",
             "Cùng nỗi lo ấy, gay hơn, ở cohort của em. Gần như mọi bộ gen thiếu gene kháng đều thuộc một lô hồi cứu các chủng 2015 và 2016. Một "
             "sự cố ở một phòng gửi mẫu, trong một mùa, sẽ sinh ra đúng mọi thứ em có: bộ gen trống, chúng dồn vào số mẫu liền nhau, hàng xóm "
             "có kiểu gen khớp, và cả độ dốc theo thời kỳ."], top=1.45, height=5.0)


def method(prs):
    s = blank(prs, "Em làm gì với chuyện đó")
    body(s, ["Em phân tầng mỗi phép so rồi gộp bằng ước lượng Mantel Haenszel, cách gộp chỉ lấy tỉ số chênh bên trong từng tầng và không bao giờ "
             "so giữa các tầng. Rồi em thử xem các tầng có đồng ý với nhau không, bằng phép Breslow Day. Cả hai đều tự viết trong mã dự án, và "
             "cả hai đều có đường tính lại trong tệp kiểm.",
             "Cả hai lần em chốt trước cùng bốn dự đoán: ước lượng phân tầng vẫn trên một, nó nhỏ hơn ước lượng không phân tầng, các tầng đồng ý "
             "với nhau, và phần lớn tầng chỉ cùng hướng. Chính việc viết trước dự đoán về đồng nhất mới làm nó đắt: một lần em đã sai."], top=1.45, height=5.0)


def public(prs):
    s = blank(prs, "Dữ liệu công khai, so trong lòng dự án")
    table(s, [
        ["Chín dự án, 169 bản ghi trái và 592 bản ghi khớp", "Kết quả"],
        ["Tỉ số chênh Mantel Haenszel", "1,75, từ 1,12 tới 2,75"],
        ["p một phía", "0,0088"],
        ["Tỉ số chênh không phân tầng", "1,92"],
        ["Phép Breslow Day về cùng độ lớn", "p 0,0021"],
    ], top=1.3, first_col=7.6, row_h=0.46)
    body(s, ["Liên hệ còn bên trong dự án, nên khác biệt giữa các dự án không tạo ra nó. Nhưng các tầng không đồng ý, và dự đoán ấy của em "
             "trượt. Theo từng dự án, tỉ số chênh chạy từ không, 0,56 và 0,63 lên 1,85, rồi 11,0 và 23,0.",
             "Quy tắc em viết trước khi xem nói rằng khi độ lớn không đồng nhất thì em không được báo một con số gộp làm độ lớn. Nên cách đọc "
             "trung thực là vài sự cố trong vài dự án, không phải một tỉ lệ nền của cơ sở dữ liệu."], top=4.2, height=2.8)


def internal(prs):
    s = blank(prs, "Cohort của em, so trong lòng vùng gửi mẫu")
    table(s, [
        ["Bảy vùng, 326 ô kháng thời kỳ sớm và 372 ô muộn", "Kết quả"],
        ["Tỉ số chênh Mantel Haenszel cho 2015 và 2016", "3,41, từ 1,56 tới 7,46"],
        ["p một phía", "0,0012"],
        ["Tỉ số chênh không phân tầng", "4,19"],
        ["Phép Breslow Day về cùng độ lớn", "p 0,077"],
    ], top=1.3, first_col=7.6, row_h=0.46)
    body(s, ["Ở đây cả bốn dự đoán đạt. Hiệu ứng thời kỳ sống sót bên trong vùng, nó nhỏ hơn con số thô, các vùng đồng ý về độ lớn, và sáu trên "
             "bảy vùng chỉ cùng hướng. Ô bỏ sót thời kỳ sớm nằm ở sáu vùng khác nhau, không phải một.",
             "Một hiệu ứng cùng độ lớn ở sáu vùng cùng lúc là dáng của một thay đổi trên cả chương trình, không phải một tai nạn địa phương. "
             "Chủng lưu của hai năm ấy được giải trình tự hồi cứu ở khắp nơi."], top=4.2, height=2.8)


def limit(prs):
    s = blank(prs, "Phép này không giải quyết được gì")
    body(s, ["Một vùng của NARMS gom nhiều phòng của bang. Nên phép này loại trừ được chuyện một phòng duy nhất giải thích hết. Nó không loại "
             "trừ sai sót phòng thí nghiệm, và không thể: dữ liệu công khai không có mã phòng cũng không có mã lượt giải trình tự, nên bên "
             "trong một vùng thì thời kỳ và lô vẫn là một thứ.",
             "Em cũng phải nói rằng bảng vùng không phải bằng chứng mới. Một đợt trước đã in số mười sáu bộ gen ấy theo vùng, và em đã đọc nó. "
             "Tiền đăng ký của em ghi rõ chuyện ấy, và em không đặt dự đoán nào về việc chúng trải mấy vùng. Cái thật sự chưa mở, và cái mấy "
             "con số này thử, là tỉ lệ bên trong từng vùng."], top=1.45, height=5.0)


def tally(prs):
    s = blank(prs, "Tám dự đoán, một cái sai")
    table(s, [
        ["Đợt", "Phép thử thật", "Đạt", "Trượt"],
        ["GV, trong lòng dự án", "4", "3", "1"],
        ["GX, trong lòng vùng", "4", "4", "0"],
    ], top=1.35, first_col=6.4, row_h=0.50)
    body(s, ["Cái trượt đúng là cái em mong đạt nhất, và nó là cái nói được nhiều hơn trong hai. Cộng đêm thứ hai tới sáu mươi hai: 662 phép "
             "thử thật, 214 sai. Đường tính lại độc lập nay ở 1258 phép kiểm, không chỗ nào lệch.",
             "Một đợt kiểm toán độc lập toàn bản thảo tuần này tìm ra mười sáu vấn đề, trong đó có một câu nói rằng hai ca được tìm lại mà không "
             "ai bảo, trong khi một trong hai em đã mở từ trước. Cả mười sáu đã sửa và đã ghi lại."], top=3.3, height=3.2)


ORDER = [title, why, method, public, internal, limit, tally]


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
