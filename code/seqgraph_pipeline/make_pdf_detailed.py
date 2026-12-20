# -*- coding: utf-8 -*-
"""Detailed Vietnamese technical explainer PDF: research gap of the baseline paper + what was
achieved in the new direction (slides 27-28) after the first 26 slides."""
import os
from reportlab.lib.pagesizes import A4
from reportlab.lib.units import cm
from reportlab.lib import colors
from reportlab.lib.styles import ParagraphStyle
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
FIG="/Users/nloan/Downloads/salmonella/figures"
OUT="/Users/nloan/Downloads/salmonella/BAO_CAO_CHI_TIET_tieng_viet.pdf"
NAVY=colors.HexColor("#14315f"); BLUE=colors.HexColor("#1d4e89")
def S(n,**k):
    b=dict(fontName="DJ",fontSize=10.5,leading=14.5,textColor=colors.HexColor("#1a1a1a"),alignment=TA_JUSTIFY,spaceAfter=4); b.update(k); return ParagraphStyle(n,**b)
body=S("b"); h1=S("h1",fontName="DJB",fontSize=19,leading=23,textColor=NAVY,alignment=TA_LEFT,spaceAfter=3)
sub=S("sub",fontSize=11,leading=14,textColor=colors.HexColor("#555"),alignment=TA_LEFT,spaceAfter=11)
h2=S("h2",fontName="DJB",fontSize=13.5,leading=17,textColor=NAVY,alignment=TA_LEFT,spaceBefore=12,spaceAfter=4)
h3=S("h3",fontName="DJB",fontSize=11,leading=14,textColor=BLUE,alignment=TA_LEFT,spaceBefore=7,spaceAfter=2)
cap=S("cap",fontSize=8.8,leading=11.5,textColor=colors.HexColor("#666"),alignment=TA_LEFT,spaceAfter=7)
li=S("li",leftIndent=12,spaceAfter=2.5); bx=S("bx",fontSize=10.5,leading=14)
tlst=S("tl",textColor=colors.white,leading=14.5); dtt=S("dt",fontName="DJB",fontSize=10,textColor=NAVY,spaceBefore=3)
story=[]
def P(t,s=body): story.append(Paragraph(t,s))
def H1(t): story.append(Paragraph(t,h1))
def H2(t): story.append(Paragraph(t,h2))
def H3(t): story.append(Paragraph(t,h3))
def SP(h=5): story.append(Spacer(1,h))
def BL(items):
    for it in items: story.append(Paragraph(it,li,bulletText="•"))
def box(t,bg,bd):
    tb=Table([[Paragraph(t,bx)]],colWidths=[16.6*cm]); tb.setStyle(TableStyle([("BACKGROUND",(0,0),(-1,-1),bg),
     ("LINEBEFORE",(0,0),(0,-1),3,bd),("LEFTPADDING",(0,0),(-1,-1),10),("RIGHTPADDING",(0,0),(-1,-1),10),
     ("TOPPADDING",(0,0),(-1,-1),7),("BOTTOMPADDING",(0,0),(-1,-1),7)])); story.append(tb); SP(6)
def vd(t): box(t,colors.HexColor("#f1f6fc"),colors.HexColor("#2f6db5"))
def warn(t): box(t,colors.HexColor("#fdf3ec"),colors.HexColor("#e08214"))
def key(t): box(t,colors.HexColor("#eafaf0"),colors.HexColor("#2e8b57"))
def tl(t):
    tb=Table([[Paragraph(t,tlst)]],colWidths=[16.6*cm]); tb.setStyle(TableStyle([("BACKGROUND",(0,0),(-1,-1),NAVY),
     ("LEFTPADDING",(0,0),(-1,-1),12),("RIGHTPADDING",(0,0),(-1,-1),12),("TOPPADDING",(0,0),(-1,-1),9),("BOTTOMPADDING",(0,0),(-1,-1),9)])); story.append(tb); SP(8)
def figure(path,c,maxh=8.4):
    from PIL import Image as PI; iw,ih=PI.open(path).size; w=16.3*cm; h=w*ih/iw
    if h>maxh*cm: h=maxh*cm; w=h*iw/ih
    story.append(KeepTogether([Image(path,width=w,height=h),Spacer(1,3),Paragraph(c,cap)])); SP(3)
cellst=S("cell",fontSize=9,leading=11.5,alignment=TA_LEFT,spaceAfter=0)
cellhd=S("cellhd",fontName="DJB",fontSize=9,leading=11.5,alignment=TA_LEFT,spaceAfter=0,textColor=NAVY)
def table(data,widths,hdr=True):
    wrapped=[[Paragraph(str(c),cellhd if (hdr and r==0) else cellst) for c in row] for r,row in enumerate(data)]
    t=Table(wrapped,colWidths=[w*cm for w in widths]); sty=[("GRID",(0,0),(-1,-1),0.5,colors.HexColor("#c9d4e3")),
     ("VALIGN",(0,0),(-1,-1),"MIDDLE"),("TOPPADDING",(0,0),(-1,-1),4),("BOTTOMPADDING",(0,0),(-1,-1),4),
     ("LEFTPADDING",(0,0),(-1,-1),5),("RIGHTPADDING",(0,0),(-1,-1),5)]
    if hdr: sty+=[("BACKGROUND",(0,0),(-1,0),colors.HexColor("#eef3fa"))]
    t.setStyle(TableStyle(sty)); story.append(t); SP(6)
b=lambda t:f"<b>{t}</b>"; i=lambda t:f"<i>{t}</i>"

H1("Báo cáo chi tiết: Khoảng trống của bài báo gốc và thành quả đã đạt được")
P("Dự đoán tính kháng kháng sinh của Salmonella từ bộ gen. Tài liệu này nêu rõ: (1) khoảng trống nghiên cứu (research gap) của bài báo gốc; (2) vì sao cần một hướng mới sau 26 slide đầu; (3) hướng mới đã lấp từng khoảng trống ra sao, kèm số liệu.",sub)

tl(f"{b('Thông điệp chính:')} Bài báo gốc (You et al., 2025) báo cáo ~95% chính xác nhưng chỉ trên MỘT dòng họ Salmonella và bằng cách đánh giá dễ dãi. Hướng mới chứng minh được điều bài báo chưa làm: {b('dự đoán chuyển được sang 8 dòng họ CHƯA TỪNG GẶP')} (chính xác ~0,93; AUC ~0,96) với sai số lâm sàng định lượng; đồng thời {b('kiểm toán nghiêm')} và chỉ ra rằng phần lớn \"kháng thuốc bí ẩn\" cùng nhiều \"cải thiện\" trong lĩnh vực này thực chất là {b('lỗi kỹ thuật (công cụ/nhãn) sửa được')}, không phải sinh học mới.")

H2("0. Bối cảnh: 26 slide đầu đã làm gì và vì sao chưa đủ")
P("26 slide đầu đi theo hướng của bài báo gốc: dùng ma trận "+b("gene có/không (presence/absence)")+" của 1.167 bộ gen Typhimurium, rồi lần lượt thử các kỹ thuật máy học để nâng kết quả: baseline, chọn đặc trưng, ensemble, mô hình đồ thị, kiểm định thống kê, hiệu chuẩn xác suất (calibration), phân tích theo dòng (lineage), đột biến...")
BL([
 "Đạt được: độ chính xác nội bộ rất cao (~98,6% trung bình) dưới đánh giá lặp lại nghiêm hơn bài báo, cùng nhiều phân tích độ tin cậy mà bài báo không có.",
 "Vấn đề cốt lõi: dữ liệu "+b("gần đơn dòng (near-clonal)")+" và chỉ MỘT dòng họ → mọi kỹ thuật đều bị \"khóa trần\" ~0,93 F1 ở đánh giá ngẫu nhiên; không phương pháp explainable nào (đồ thị, nhân quả, ensemble) vượt trần có ý nghĩa.",
 "Kết luận: muốn đóng góp thật sự thì phải đổi câu hỏi — không chạy theo con số nội bộ, mà kiểm tra "+b("khả năng tổng quát hóa")+" và "+b("độ tin cậy")+".",
])

H2("1. Research gap của bài báo gốc (You et al., Engineering 2025)")
P("Bài báo gốc: You và cộng sự, "+i("Engineering")+" 2025, 48(5):174–184. Ba khoảng trống lớn:")
BL([
 b("Gap 1 — Không kiểm tra tổng quát hóa.")+" Toàn bộ 1.167 bộ gen là một serovar (Typhimurium) và ~97% một dòng clonal; chỉ chia ngẫu nhiên một lần. Đây là chế độ \"dễ\": học thuộc trên một dòng họ rồi kiểm tra cũng trên dòng họ đó. Thực tế lâm sàng gặp nhiều serovar khác.",
 b("Gap 2 — Biểu diễn hạn chế.")+" Dùng gene có/không; cách này KHÔNG mã hóa được đột biến điểm (point mutation) trong gen lõi — vốn là cơ chế chính kháng nhóm fluoroquinolone (gen gyrA/parC). Cũng chưa so với biểu diễn không-chọn-lọc (k-mer) hay pan-genome.",
 b("Gap 3 — Độ tin cậy của accuracy và nhãn.")+" Accuracy là chỉ số dễ trên dữ liệu lệch (đoán \"toàn nhạy\" đã ~83–94%). Nhãn kháng/nhạy gom từ nhiều phòng lab, nhiều phương pháp đo — chưa ai kiểm xem có bị thổi phồng không.",
])
warn(f"{b('Hệ quả:')} ~95% của bài báo là con số {b('trong-phân-phối (in-distribution)')} trên một dòng họ; nó không nói gì về việc mô hình có dùng được cho vi khuẩn lạ, cũng không đảm bảo bản thân nhãn và cơ chế là đúng.")

H2("2. Hướng mới (sau 26 slide): dữ liệu và phương pháp")
BL([
 b("Dữ liệu ngoài:")+" tải 2.662 bộ gen Salmonella thuộc 8 serovar KHÁC (Newport, Enteritidis, Heidelberg, Kentucky, Infantis, Saintpaul, Anatum, Montevideo) kèm kết quả kháng sinh đồ thật.",
 b("Giao thức \"giấu dòng họ\":")+" leave-one-serovar-out — huấn luyện trên Typhimurium (hoặc các serovar khác), kiểm tra trên serovar chưa từng thấy.",
 b("Nhãn chuẩn vàng:")+" ưu tiên nhãn đo bằng pha loãng canh thang (broth-MIC) thay vì gộp lẫn phương pháp.",
 b("Đặc trưng trình tự:")+" tải trình tự protein gyrA/parC thật để đọc đột biến QRDR (vị trí S83/D87, S80/E84) cho fluoroquinolone.",
 b("Thống kê nghiêm:")+" khoảng tin cậy bootstrap, kiểm định cặp (paired) và hoán vị (permutation); mọi \"cải thiện\" phải vượt kiểm định.",
])

H2("3. Kết quả: lấp từng khoảng trống")

H3("3.1. Lấp Gap 1 — Dự đoán chuyển được sang serovar chưa từng gặp")
P("Huấn luyện trên Typhimurium, kiểm tra trên 8 serovar lạ (2.662 bộ gen): trung bình "+b("chính xác 0,93; AUC 0,96")+", ổn định 0,74–1,00 ở mọi serovar. Đây chính là năng lực tổng quát hóa bài báo chưa từng chứng minh.")
figure(f"{FIG}/af_transfer_perdrug.png","Chuyển giao Typhimurium → 8 serovar lạ, theo từng thuốc. Đa số thuốc đạt/gần mức ~0,95 của bài báo nhưng trên dòng họ CHƯA gặp (khó hơn nhiều). Yếu nhất là sulfonamide (FIS).")
figure(f"{FIG}/af_serovar_heatmap.png","Độ chính xác theo từng serovar × từng thuốc: giữ 0,74–1,00 trên cả 8 serovar lạ.",maxh=7.6)

H3("3.2. Lấp Gap 1 (sâu hơn) — Bền với cấu trúc quần thể, và Gap 2 — Biểu diễn")
P("Dưới đánh giá chặn-theo-dòng (lineage-blocked), đặc trưng cơ chế/allele "+b("tụt ít hơn hẳn")+" so với gene có/không của bài báo — tức ít bị \"ăn gian\" bởi cấu trúc quần thể.")
figure(f"{FIG}/af_stage1_robustness.png","Khi ép mô hình tổng quát qua các dòng khác nhau, biểu diễn cơ chế (giữa) tụt F1 ít hơn biểu diễn gene có/không của bài báo (trái). Tra cứu theo luật (phải) gần như không đổi.",maxh=7.4)
P("So sánh đầy đủ 3 biểu diễn trên toàn bộ dữ liệu ngoài: đặc trưng "+b("cơ chế")+" tốt nhất, hơn k-mer (không chọn lọc) có ý nghĩa và hơn hẳn pan-genome.")
figure(f"{FIG}/nf_representation.png","Đặc trưng cơ chế (trái) cho điểm cao nhất khi chuyển sang serovar lạ, hơn k-mer (ΔF1 +0,12; p=0,001) và pan-genome (ΔF1 +0,15; p=2,6e-5). Cả hai khác biệt đã kiểm định.")

H3("3.3. Lấp Gap 2 — Fluoroquinolone cần đọc TRÌNH TỰ (đột biến điểm)")
P("Kháng fluoroquinolone do đột biến điểm trong gen gyrA/parC — "+b("gene có/không của bài báo không thể thấy")+". Khi đọc trình tự thật: có đột biến QRDR thì tỉ lệ kháng NAL là 0,97; không có thì chỉ 0,09. Tức đột biến QRDR là điều kiện cần.")
figure(f"{FIG}/af_qrdr.png","Trái: kháng NAL gắn chặt với đột biến QRDR (0,97 so với 0,09). Phải: tỉ lệ kháng do QRDR khác nhau giữa serovar — có dòng chủ yếu do QRDR, có dòng (Anatum, Montevideo) gần như không, gợi ý cơ chế/nhiễu khác.",maxh=7.4)

H3("3.4. Lấp Gap 3 — Vì sao thất bại khi gặp dòng lạ: lỗi NGƯỠNG, không phải mất khả năng phân biệt")
P("Khi chuyển sang serovar (hoặc thời kỳ) khác, điểm tụt. Nhưng "+b("khả năng phân biệt (AUC) vẫn cao")+"; cái sai là "+b("ngưỡng quyết định")+" không chuyển được → bỏ sót nhiều ca kháng (VME cao). Chỉ cần ~50 mẫu của dòng đích để chỉnh lại ngưỡng là kéo về gần mức tốt nhất.")
figure(f"{FIG}/nf_operating_point.png","Trái: ra ngoài phân phối, AUC (cam) gần như không đổi nhưng F1 tụt và VME (đỏ) tăng vọt → lỗi ở ngưỡng. Phải: 50 nhãn đích đưa VME của FIS từ 0,90 xuống 0,26 (p<0,001).")

H3("3.5. Lấp Gap 3 — \"Kháng thuốc bí ẩn\" phần lớn là artifact")
P("Với 6/7 thuốc, gen đã biết giải thích 96–100% số ca kháng. Thuốc \"bí ẩn\" duy nhất (sulfonamide) hóa ra do gen sul "+b("CÓ trong bộ gen nhưng công cụ dò gen phiên bản cũ (2019) bỏ sót")+". Bằng chứng: nhóm bí ẩn có số bản sao gen đích (DHPS) cao bất thường (p=2,5e-19); trình tự khớp sul1/sul2; và "+b("AMRFinderPlus phiên bản 2026 tìm ra 51/55 ca (93%) với độ khớp 100%")+".")
figure(f"{FIG}/nf_darkmatter.png","Trái: 6/7 thuốc giải thích gần hết; chỉ FIS = 0. Giữa: nhóm bí ẩn có số bản sao DHPS cao bất thường. Phải: công cụ cũ 0%, công cụ mới 93% — gen luôn có, chỉ bị bỏ sót.")

H3("3.6. Lấp Gap 3 — Nhãn trộn phương pháp làm sai lệch")
P("Nhãn gom từ nhiều phương pháp đo thổi phồng tỉ lệ kháng 2–3 lần (NAL/GEN/CHL). Nhiều ca \"kháng bí ẩn\" nổi tiếng (Anatum–NAL, Kentucky–CIP) "+b("biến mất")+" khi chỉ dùng nhãn đo chuẩn broth-MIC.")
figure(f"{FIG}/nf_artifact.png","Trái: nhãn trộn (cam) cho tỉ lệ kháng cao hơn hẳn nhãn chuẩn (xanh). Phải: \"kháng bí ẩn\" gần như biến mất khi dùng phương pháp chuẩn — là lỗi cách đo, không phải sinh học.")

H2("4. Trung thực: những gì KHÔNG hiệu quả")
BL([
 "Mô hình đồ thị (graph attention + GNN lưỡng phân) "+b("không")+" vượt được cách biểu diễn đơn giản — thử nhiều kiến trúc đều vậy.",
 "\"Khai thác kháng chéo\" (classifier chain) trông có lợi với nhãn trộn nhưng "+b("biến mất khi dùng nhãn sạch + kiểm định")+" (p=0,82).",
 "Hiệu chỉnh few-shot chỉ có ý nghĩa ở thuốc thực sự có khoảng trống (FIS); có thể làm hại thuốc vốn đã chuẩn (AXO).",
])
key(f"{b('Vì sao điều này làm công trình mạnh hơn:')} tự bác bỏ cả phỏng đoán của chính mình (ví dụ giả thuyết \"plasmid pESI\" đã bị rút lại khi dữ liệu không ủng hộ) là dấu hiệu nghiên cứu nghiêm túc, tránh đúng những kết luận sai mà nhiều nghiên cứu AMR-ML mắc phải.")

H2("5. Thành quả so với bài báo gốc và so với 26 slide cũ")
table([
 ["Khía cạnh","Bài báo gốc / 26 slide cũ","Hướng mới (slide 27–28)"],
 ["Phạm vi","1 serovar, in-distribution","8 serovar lạ, cross-serovar"],
 ["Biểu diễn","gene có/không","cơ chế/allele + QRDR trình tự (tốt nhất, có kiểm định)"],
 ["Fluoroquinolone","không mã hóa được","đọc đột biến QRDR (cần & đủ)"],
 ["Chỉ số","accuracy","accuracy + VME/ME lâm sàng + MIC"],
 ["Độ tin cậy","1 split, không CI","bootstrap CI, paired/permutation, nhãn MIC"],
 ["Phát hiện mới","—","thất bại = lỗi ngưỡng; \"dark matter\" = artifact catalog/nhãn, sửa được"],
],[4.0,5.6,7.0])

H2("6. Hạn chế và hướng tới chuẩn tạp chí Q1")
BL([
 "Dữ liệu nội bộ chỉ 1 serovar; dữ liệu ngoài là mẫu tiện lợi (đã mô tả thiên lệch, chưa loại bỏ hết).",
 "Đã bịt lỗ hổng lớn nhất: chạy lại AMRFinderPlus bản mới xác nhận \"dark matter\" là lỗi catalog; chạy full-data (không subsample) xác nhận kết luận biểu diễn.",
 "Góc trình bày phù hợp Q1: một bài \"kiểm toán nghiêm về khả năng chuyển giao của AMR-ML\" — cùng dòng với Hu 2024 và Cao 2025.",
])

H2("7. Kết luận một câu")
tl("Đóng góp thật không phải \"điểm cao hơn\" mà là: chứng minh dự đoán kháng thuốc "+b("chuyển được sang serovar chưa từng gặp")+", chỉ ra thất bại ngoài phân phối là "+b("lỗi ngưỡng (hiệu chỉnh rẻ)")+" chứ không phải mất khả năng phân biệt, và vạch trần rằng phần lớn \"bí ẩn\" trong lĩnh vực này là "+b("artifact kỹ thuật sửa được")+" — một thông điệp trung thực và hữu ích cho cả cộng đồng.")

def footer(c,d):
    c.saveState(); c.setFont("DJ",8.5); c.setFillColor(colors.HexColor("#888"))
    c.drawCentredString(A4[0]/2,1.0*cm,f"Trang {d.page}"); c.restoreState()
doc=BaseDocTemplate(OUT,pagesize=A4,leftMargin=2.2*cm,rightMargin=2.2*cm,topMargin=2*cm,bottomMargin=1.8*cm)
doc.addPageTemplates([PageTemplate(id="m",frames=[Frame(doc.leftMargin,doc.bottomMargin,doc.width,doc.height)],onPage=footer)])
doc.build(story); print("saved",OUT)
