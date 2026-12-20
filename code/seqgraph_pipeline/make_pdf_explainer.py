# -*- coding: utf-8 -*-
"""Build the Vietnamese layperson explainer PDF with reportlab (Unicode font + figures)."""
import os
from reportlab.lib.pagesizes import A4
from reportlab.lib.units import cm
from reportlab.lib import colors
from reportlab.lib.styles import getSampleStyleSheet, ParagraphStyle
from reportlab.lib.enums import TA_JUSTIFY, TA_LEFT
from reportlab.pdfbase import pdfmetrics
from reportlab.pdfbase.ttfonts import TTFont
from reportlab.platypus import (BaseDocTemplate, PageTemplate, Frame, Paragraph, Spacer,
                                Image, Table, TableStyle, KeepTogether)

import matplotlib
FD=os.path.join(os.path.dirname(matplotlib.__file__),"mpl-data/fonts/ttf")
pdfmetrics.registerFont(TTFont("DJ", f"{FD}/DejaVuSans.ttf"))
pdfmetrics.registerFont(TTFont("DJB", f"{FD}/DejaVuSans-Bold.ttf"))
pdfmetrics.registerFontFamily("DJ", normal="DJ", bold="DJB", italic="DJ", boldItalic="DJB")
st_italic_note=None

FIG="/Users/nloan/Downloads/salmonella/figures"
OUT="/Users/nloan/Downloads/salmonella/BAO_CAO_DE_HIEU_tieng_viet.pdf"
NAVY=colors.HexColor("#14315f"); BLUE=colors.HexColor("#1d4e89")
ss=getSampleStyleSheet()
def S(name,**kw):
    base=dict(fontName="DJ",fontSize=11,leading=15.5,textColor=colors.HexColor("#1a1a1a"),alignment=TA_JUSTIFY,spaceAfter=5)
    base.update(kw); return ParagraphStyle(name,**base)
st_body=S("body")
st_h1=S("h1",fontName="DJB",fontSize=20,leading=24,textColor=NAVY,alignment=TA_LEFT,spaceAfter=3)
st_sub=S("sub",fontSize=11.5,leading=15,textColor=colors.HexColor("#555"),alignment=TA_LEFT,spaceAfter=12)
st_h2=S("h2",fontName="DJB",fontSize=14,leading=18,textColor=NAVY,alignment=TA_LEFT,spaceBefore=12,spaceAfter=4)
st_h3=S("h3",fontName="DJB",fontSize=11.5,leading=15,textColor=BLUE,alignment=TA_LEFT,spaceBefore=7,spaceAfter=2)
st_cap=S("cap",fontSize=9,leading=12,textColor=colors.HexColor("#666"),alignment=TA_LEFT,spaceAfter=8)
st_li=S("li",leftIndent=12,bulletIndent=2,spaceAfter=3)
st_boxtitle=S("bx",fontSize=11,leading=15)
st_tl=S("tl",fontName="DJ",fontSize=11,leading=15.5,textColor=colors.white)
st_dt=S("dt",fontName="DJB",fontSize=10.5,leading=13,textColor=NAVY,spaceBefore=4,spaceAfter=0)
st_dd=S("dd",fontSize=10.5,leading=13,spaceAfter=0)

story=[]
def P(t,s=st_body): story.append(Paragraph(t,s))
def H1(t): story.append(Paragraph(t,st_h1))
def H2(t): story.append(Paragraph(t,st_h2))
def H3(t): story.append(Paragraph(t,st_h3))
def SP(h=6): story.append(Spacer(1,h))
def bullets(items):
    for it in items: story.append(Paragraph(it,st_li,bulletText="•"))
def box(text,bg,border):
    tb=Table([[Paragraph(text,st_boxtitle)]],colWidths=[16.6*cm])
    tb.setStyle(TableStyle([("BACKGROUND",(0,0),(-1,-1),bg),("BOX",(0,0),(-1,-1),0,bg),
        ("LINEBEFORE",(0,0),(0,-1),3,border),("LEFTPADDING",(0,0),(-1,-1),10),
        ("RIGHTPADDING",(0,0),(-1,-1),10),("TOPPADDING",(0,0),(-1,-1),7),("BOTTOMPADDING",(0,0),(-1,-1),7)]))
    story.append(tb); SP(7)
def vd(t): box(t,colors.HexColor("#f1f6fc"),colors.HexColor("#2f6db5"))
def key(t): box(t,colors.HexColor("#eafaf0"),colors.HexColor("#2e8b57"))
def warn(t): box(t,colors.HexColor("#fdf3ec"),colors.HexColor("#e08214"))
def tl(t):
    tb=Table([[Paragraph(t,st_tl)]],colWidths=[16.6*cm])
    tb.setStyle(TableStyle([("BACKGROUND",(0,0),(-1,-1),NAVY),("LEFTPADDING",(0,0),(-1,-1),13),
        ("RIGHTPADDING",(0,0),(-1,-1),13),("TOPPADDING",(0,0),(-1,-1),10),("BOTTOMPADDING",(0,0),(-1,-1),10)]))
    story.append(tb); SP(9)
def figure(path,cap):
    from PIL import Image as PILImage
    iw,ih=PILImage.open(path).size; w=16.4*cm; h=w*ih/iw
    if h>9.5*cm: h=9.5*cm; w=h*iw/ih
    story.append(KeepTogether([Image(path,width=w,height=h),Spacer(1,3),Paragraph(cap,st_cap)]))
    SP(4)

b=lambda t:f"<b>{t}</b>"; i=lambda t:f"<i>{t}</i>"

H1("Hiểu dự án này trong 15 phút")
P("Dùng máy tính đọc \"bản thiết kế\" của vi khuẩn Salmonella để đoán kháng sinh nào còn hiệu quả — và một cuộc kiểm toán trung thực xem máy học thực sự giúp được tới đâu. Giải thích bằng tiếng Việt đời thường cho người chưa biết gì về lĩnh vực này.",st_sub)
tl(f"{b('Tóm tắt một đoạn:')} Vi khuẩn ngày càng \"lì đòn\" với kháng sinh. Nếu đọc được bộ gen (bản thiết kế) của một con vi khuẩn, ta có thể đoán thuốc nào còn giết được nó — giúp bác sĩ chọn thuốc nhanh. Dự án này kiểm tra thật nghiêm xem cách làm đó có đáng tin khi gặp vi khuẩn \"lạ\" (chưa từng thấy) hay không. Ba kết luận lớn: (1) {b('cách mô tả bộ gen')} quan trọng hơn chọn thuật toán; (2) khi gặp vi khuẩn lạ mô hình {b('không bị mù')}, nó chỉ \"đặt vạch quyết định sai\" và chỉ cần vài chục mẫu là chỉnh lại được; (3) phần lớn \"kháng thuốc bí ẩn\" {b('không phải sinh học mới')} mà là lỗi kỹ thuật (phần mềm cũ bỏ sót gen, và cách đo khác nhau) — sửa được.")

H2("1. Vấn đề: vì sao kháng kháng sinh đáng sợ")
P("Kháng sinh là thuốc để tiêu diệt vi khuẩn gây bệnh. Nhưng vi khuẩn sinh sôi rất nhanh và biến đổi liên tục; dần dần có những con \"học\" được cách chống lại thuốc. Khi đó thuốc trở nên vô dụng với chúng — gọi là "+b("kháng thuốc (AMR)")+". Đây là một trong những mối đe dọa sức khỏe lớn nhất toàn cầu: những ca nhiễm trùng trước đây dễ chữa có thể trở nên nguy hiểm.")
vd(f"{b('Ví dụ dễ hiểu:')} Hãy coi kháng sinh như thuốc trừ sâu, còn vi khuẩn như sâu bọ. Dùng mãi một loại, vài con sâu có \"gen chịu đòn\" sống sót, sinh ra cả đàn miễn nhiễm. Lúc đó thuốc cũ hết tác dụng.")
P(f"Với bác sĩ, câu hỏi sống còn là: {i('Con vi khuẩn trong người bệnh nhân này còn sợ thuốc nào?')} Cách truyền thống là nuôi cấy vi khuẩn rồi thử từng thuốc — mất 1–3 ngày. Nếu đọc bộ gen đoán được ngay thì nhanh hơn nhiều.")

H2("2. Ý tưởng: đọc bộ gen để đoán thuốc")
P(f"Mỗi vi khuẩn mang một bộ {b('gen')} — giống như cuốn sách công thức quy định nó làm được gì. Một số \"trang\" trong cuốn sách đó là {b('gen kháng thuốc')}: chúng tạo ra \"lá chắn\" giúp vi khuẩn chống một loại kháng sinh cụ thể.")
vd(f"{b('Ví dụ:')} Gen tên {i('blaTEM')} giống như công thức chế ra \"cái kéo\" cắt nát thuốc nhóm penicillin. Vi khuẩn nào có trang công thức này thì kháng được penicillin.")
P(f"{b('Máy học (machine learning)')} là việc cho máy tính xem rất nhiều ví dụ \"bộ gen này → kháng/nhạy thuốc kia\", để nó tự rút ra quy luật và đoán cho ca mới. Giống như dạy trẻ nhận mặt chữ bằng cách cho xem nhiều thẻ.")

H2("3. Câu hỏi then chốt: liệu có dùng được cho vi khuẩn \"lạ\"?")
P(f"Salmonella có nhiều \"dòng họ\" khác nhau, gọi là {b('serovar')} (ví dụ: Typhimurium, Newport, Infantis...). Một nghiên cứu trước đó huấn luyện máy chỉ trên {b('một dòng họ')} (Typhimurium) và đạt độ chính xác ~95% — nghe rất cao.")
warn(f"{b('Nhưng có một cái bẫy:')} học thuộc trên một dòng họ rồi kiểm tra cũng trên dòng họ đó thì dễ \"điểm cao\". Thực tế bệnh viện lại thường gặp những dòng họ khác. Vậy câu hỏi thật sự là: {b('mô hình có còn đúng khi gặp dòng họ chưa từng thấy không?')}")
P(f"Dự án này huấn luyện trên dòng họ Typhimurium rồi đem kiểm tra trên {b('2.662 vi khuẩn thuộc 8 dòng họ hoàn toàn khác')} — đúng kiểu \"thi với đề chưa từng ôn\".")

H2("4. Kiểm tra sao cho trung thực (không tự lừa mình)")
bullets([
 f"{b('Giấu đề thi:')} luôn kiểm tra trên dòng họ mà máy chưa hề được học.",
 f"{b('Dùng nhãn chuẩn vàng:')} kết quả \"kháng/nhạy\" đo bằng phương pháp phòng thí nghiệm chính xác nhất (gọi là MIC), thay vì gộp lẫn nhiều cách đo.",
 f"{b('Kiểm định thống kê:')} mọi \"cải thiện\" đều phải vượt phép thử xem có thật hay chỉ may rủi.",
 f"{b('Thành thật:')} cái gì không hiệu quả cũng báo cáo; thậm chí tự bác bỏ phỏng đoán của chính mình nếu dữ liệu không ủng hộ.",
])

H2("5. Những phát hiện chính")
H3("5.1. \"Mô tả bộ gen bằng cách nào\" quan trọng hơn \"chọn thuật toán nào\"")
P("Có 3 cách đưa bộ gen cho máy: (a) "+b("mechanism")+" — chỉ lấy đúng những gen kháng đã được chuyên gia chọn lọc; (b) "+b("k-mer")+" — băm nhỏ toàn bộ gen thành các \"mẩu chữ\" ngắn, không chọn lọc; (c) "+b("pan-genome")+" — danh sách thô các gen có/không. Kết quả: cách (a) mechanism cho dự đoán tốt nhất khi gặp dòng họ lạ.")
vd(f"{b('Ví dụ:')} Để đoán một cuốn sách nói về chủ đề gì, dùng vài {b('từ khóa cốt lõi')} (mechanism) hiệu quả hơn là đọc vụn từng chữ cái (k-mer) hay chỉ xem mục lục thô (pan-genome).")
figure(f"{FIG}/nf_representation.png","Cột càng cao càng tốt. Cách \"mechanism\" (trái) cho điểm cao nhất khi dự đoán trên dòng họ vi khuẩn chưa từng gặp, hơn hẳn hai cách còn lại. Khác biệt này đã được kiểm định là có thật (không phải may rủi).")

H3("5.2. Khi gặp vi khuẩn lạ, mô hình không \"mù\" — nó chỉ \"đặt vạch sai\"")
P("Khi test trên dòng họ lạ (hoặc vi khuẩn từ thời kỳ khác), điểm số tụt. Nhưng nhìn kỹ thì khả năng "+b("phân biệt")+" kháng với nhạy vẫn còn tốt (chỉ số AUC cao). Vấn đề nằm ở "+b("cái vạch quyết định")+": máy xếp nhầm ranh giới \"từ đâu trở lên coi là kháng\", nên "+b("bỏ sót nhiều ca thực sự kháng")+" — lỗi nguy hiểm nhất về mặt lâm sàng (gọi là VME).")
vd(f"{b('Ví dụ:')} Một cái cân rất nhạy, phân biệt được nặng/nhẹ chính xác — nhưng ai đó chỉnh sai vạch số 0. Cân vẫn tốt, chỉ cần {b('chỉnh lại vạch')} là đúng ngay, không phải mua cân mới.")
P(f"{b('Tin tốt:')} chỉ cần một nhúm nhỏ (khoảng 50 mẫu) của dòng họ mới để \"chỉnh lại vạch\" là kéo kết quả gần như về mức tốt nhất.")
figure(f"{FIG}/nf_operating_point.png","Trái: khi chuyển sang vi khuẩn \"mới\", khả năng phân biệt (AUC, cột cam) gần như không đổi, nhưng điểm F1 tụt và tỉ lệ bỏ sót ca kháng (VME, cột đỏ) tăng vọt — tức lỗi ở \"cái vạch\". Phải: chỉ cần 50 mẫu để chỉnh lại, tỉ lệ bỏ sót VME giảm từ 0,90 xuống 0,26, gần bằng mức lý tưởng.")

H3("5.3. \"Kháng thuốc bí ẩn\" phần lớn là lỗi kỹ thuật, không phải sinh học mới")
P("Trong giới nghiên cứu có một bí ẩn lâu nay: nhiều vi khuẩn kháng thuốc mà "+b("không tìm thấy gen kháng nào")+" giải thích. Nhiều người nghĩ đó là \"cơ chế mới chưa biết\". Dự án kiểm tra kỹ và thấy:")
bullets([
 f"Với {b('6 trên 7 thuốc')}: các gen đã biết giải thích được 96–100% số ca kháng — gần như không có gì \"bí ẩn\".",
 f"Thuốc duy nhất \"bí ẩn\" là nhóm {b('sulfonamide')}. Điều tra sâu cho thấy gen kháng (tên {i('sul')}) {b('thực sự CÓ trong bộ gen')}, nhưng {b('phần mềm dò gen phiên bản cũ (2019) đã bỏ sót')} nó. Chạy lại bằng phần mềm chuẩn {b('phiên bản mới (2026)')} thì tìm ra ngay 93% số ca với độ khớp 100%.",
])
vd(f"{b('Ví dụ:')} Giống như dùng kính lúp cũ mờ nên không đọc được dòng chữ nhỏ, rồi kết luận \"trang này trống\". Đổi kính lúp mới là thấy chữ ngay — chữ vẫn luôn ở đó.")
figure(f"{FIG}/nf_darkmatter.png","Trái: với 6/7 thuốc, gen đã biết giải thích gần hết (cột xanh ~1,0); chỉ sulfonamide (FIS) bằng 0. Giữa: nhóm vi khuẩn \"bí ẩn\" thật ra có số bản sao gen tạo đích của sulfonamide cao bất thường (dấu hiệu mang gen kháng). Phải: công cụ cũ tìm ra 0%, công cụ mới tìm ra 93% — chứng tỏ gen luôn có, chỉ bị bỏ sót.")

H3("5.4. Nhãn \"kháng/nhạy\" đo bằng nhiều cách khác nhau gây sai lệch")
P("Dữ liệu gom từ nhiều phòng lab, dùng nhiều phương pháp đo khác nhau. Một số cách đo kém chính xác làm "+b("thổi phồng")+" tỉ lệ kháng gấp 2–3 lần. Nhiều ca \"kháng bí ẩn\" (ví dụ dòng họ Anatum với thuốc NAL, Kentucky với thuốc CIP) "+b("biến mất")+" khi chỉ dùng cách đo chuẩn vàng.")
vd(f"{b('Ví dụ:')} Đo chiều cao bằng thước tốt và bằng cách ước lượng bằng mắt sẽ ra số khác nhau. Gộp lẫn hai cách rồi kết luận thì dễ sai.")
figure(f"{FIG}/nf_artifact.png","Trái: nhãn trộn lẫn phương pháp (cam) cho tỉ lệ kháng cao hơn hẳn nhãn đo chuẩn (xanh) ở nhiều thuốc. Phải: những ca \"kháng bí ẩn\" nổi tiếng gần như biến mất khi đo bằng phương pháp chuẩn — tức là lỗi cách đo, không phải sinh học thật.")

H3("5.5. Thành thật: những thứ KHÔNG hiệu quả")
bullets([
 "Các mô hình \"đồ thị\" (graph/mạng lưới) phức tạp "+b("không")+" tốt hơn cách đơn giản — thử nhiều kiểu đều vậy.",
 "Một vài \"cải thiện\" trông hấp dẫn lúc đầu đã "+b("biến mất khi kiểm tra kỹ bằng nhãn chuẩn và thống kê")+" — hóa ra chỉ là nhiễu. Dự án báo cáo thẳng, không giấu.",
])
key(f"{b('Vì sao điều này tốt chứ không xấu:')} Biết tự bác bỏ phỏng đoán của mình là dấu hiệu của khoa học nghiêm túc, đáng tin. Nó giúp tránh những kết luận sai mà nhiều nghiên cứu khác mắc phải.")

H2("6. Vì sao công trình này có giá trị")
bullets([
 "Không chỉ chạy theo \"điểm số cao hơn\", mà chỉ ra "+b("khi nào máy học thực sự thêm giá trị")+" và cảnh báo các cái bẫy khiến kết luận bị sai.",
 "Chỉ ra rằng phần lớn \"kháng thuốc bí ẩn\" là "+b("lỗi kỹ thuật sửa được")+" (phần mềm cũ + cách đo lẫn lộn), không phải sinh học huyền bí.",
 "Đưa ra cách khắc phục thực tế: dùng đặc trưng cơ chế, chỉnh lại \"vạch quyết định\" bằng vài chục mẫu, và cập nhật công cụ dò gen.",
])

H2("7. Hạn chế (nói thẳng)")
bullets([
 "Dữ liệu huấn luyện nội bộ chỉ thuộc "+b("một dòng họ")+" (Typhimurium) nên chưa đa dạng; đây cũng là lý do phải đi kiểm tra trên dòng họ khác.",
 "Dữ liệu bên ngoài là "+b("mẫu tiện lợi")+" (gom từ ngân hàng công khai), có thể lệch về một số vùng/thời điểm — đã được lưu ý nhưng không loại bỏ hoàn toàn được.",
])

H2("8. Kết luận một câu")
tl("Đọc bộ gen để đoán kháng thuốc là khả thi và hữu ích; điểm mấu chốt không phải thuật toán hào nhoáng mà là "+b("mô tả gen đúng cách, chỉnh \"vạch quyết định\" cho từng bối cảnh, và dùng dữ liệu/công cụ sạch")+" — vì phần lớn \"bí ẩn\" trong lĩnh vực này thật ra là lỗi kỹ thuật có thể sửa.")

H2("Bảng thuật ngữ (giải thích từ khó)")
terms=[
 ("Kháng sinh","Thuốc tiêu diệt vi khuẩn gây bệnh."),
 ("Kháng thuốc (AMR)","Khi vi khuẩn không còn bị thuốc tiêu diệt nữa."),
 ("Kháng / Nhạy","\"Kháng\" = thuốc vô dụng với con vi khuẩn đó; \"Nhạy\" = thuốc còn giết được nó."),
 ("Bộ gen","Toàn bộ \"bản thiết kế/công thức\" di truyền của một sinh vật."),
 ("Gen kháng (determinant)","Một đoạn gen giúp vi khuẩn chống lại một loại kháng sinh."),
 ("Serovar (dòng họ)","Một nhánh của loài Salmonella; ví dụ Typhimurium, Newport, Infantis."),
 ("Máy học","Cho máy tính học từ nhiều ví dụ để tự đoán cho trường hợp mới."),
 ("Huấn luyện / Kiểm tra","\"Huấn luyện\" = cho máy học từ dữ liệu đã biết đáp án; \"Kiểm tra\" = thử trên dữ liệu mới."),
 ("AUC","Thước đo khả năng phân biệt kháng với nhạy (càng gần 1 càng tốt). AUC cao = máy \"nhìn\" tốt."),
 ("Vạch quyết định (ngưỡng)","Mức ranh giới để quyết định \"từ đâu trở lên thì gọi là kháng\"."),
 ("VME (very major error)","Lỗi nguy hiểm nhất: nói \"nhạy\" trong khi thực ra \"kháng\" → có thể dùng nhầm thuốc vô dụng."),
 ("MIC (nhãn chuẩn vàng)","Cách đo mức độ kháng chính xác trong phòng thí nghiệm, đáng tin nhất."),
 ("AMRFinderPlus","Phần mềm chuẩn của cộng đồng để dò các gen kháng thuốc trong bộ gen."),
]
for t,d in terms:
    story.append(Paragraph(t,st_dt)); story.append(Paragraph(d,st_dd))

# ---- build with footer page numbers ----
def footer(canvas,doc):
    canvas.saveState(); canvas.setFont("DJ",8.5); canvas.setFillColor(colors.HexColor("#888"))
    canvas.drawCentredString(A4[0]/2,1.0*cm,f"Trang {doc.page}")
    canvas.restoreState()
doc=BaseDocTemplate(OUT,pagesize=A4,leftMargin=2.2*cm,rightMargin=2.2*cm,topMargin=2*cm,bottomMargin=1.8*cm)
frame=Frame(doc.leftMargin,doc.bottomMargin,doc.width,doc.height,id="f")
doc.addPageTemplates([PageTemplate(id="main",frames=[frame],onPage=footer)])
doc.build(story)
print("saved",OUT)
