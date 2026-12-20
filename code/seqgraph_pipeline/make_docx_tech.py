# -*- coding: utf-8 -*-
"""Technical Word doc: datasets + column meanings, the graph experiments (why no gain), code map."""
from docx import Document
from docx.shared import Pt, RGBColor, Cm
from docx.enum.table import WD_TABLE_ALIGNMENT
from docx.oxml.ns import qn
OUT="/Users/nloan/Downloads/salmonella/TAI_LIEU_KY_THUAT_tieng_viet.docx"
NAVY=RGBColor(0x14,0x31,0x5f); GREY=RGBColor(0x66,0x66,0x66); RED=RGBColor(0xc0,0x39,0x2b)
F="Arial"
doc=Document()
ns=doc.styles["Normal"]; ns.font.name=F; ns.font.size=Pt(11); ns.element.rPr.rFonts.set(qn('w:eastAsia'),F)
for s in ["Heading 1","Heading 2","Heading 3"]: doc.styles[s].font.name=F

def P(t,size=11,italic=False,bold=False,color=None,after=6):
    p=doc.add_paragraph(); p.paragraph_format.space_after=Pt(after)
    r=p.add_run(t); r.font.name=F; r.font.size=Pt(size); r.italic=italic; r.bold=bold
    if color is not None: r.font.color.rgb=color
    return p
def H(t,lv=1,size=None):
    h=doc.add_heading(level=lv); r=h.add_run(t); r.font.name=F; r.font.color.rgb=NAVY; r.bold=True
    if size: r.font.size=Pt(size)
def BL(items,size=11):
    for it in items:
        p=doc.add_paragraph(style="List Bullet"); p.paragraph_format.space_after=Pt(3)
        r=p.add_run(it); r.font.name=F; r.font.size=Pt(size)
def tbl(rows,widths,fs=9.5):
    t=doc.add_table(rows=0,cols=len(widths)); t.alignment=WD_TABLE_ALIGNMENT.CENTER; t.style="Table Grid"
    for ri,row in enumerate(rows):
        cells=t.add_row().cells
        for ci,val in enumerate(row):
            para=cells[ci].paragraphs[0]; para.paragraph_format.space_after=Pt(1)
            r=para.add_run(str(val)); r.font.name=F; r.font.size=Pt(fs)
            if ri==0: r.bold=True; r.font.color.rgb=NAVY
    for row in t.rows:
        for ci,c in enumerate(row.cells): c.width=Cm(widths[ci])
    doc.add_paragraph().paragraph_format.space_after=Pt(2)

# ===== TITLE =====
H("Tài liệu kỹ thuật: dataset, giải thích cột, thí nghiệm graph, vị trí code",lv=1,size=17)
P("Đi kèm dự án dự đoán kháng kháng sinh Salmonella. Ba phần: (1) các bộ dữ liệu và ý nghĩa từng cột; "
  "(2) các thí nghiệm mô hình graph và vì sao không tốt hơn; (3) toàn bộ code nằm ở đâu.",
  italic=True,color=GREY,after=12)

# ===== PART 1 =====
H("1. Các bộ dữ liệu sử dụng",lv=1)
P("Hai nguồn: (a) nội bộ 1.167 bộ gen Salmonella Typhimurium từ bài báo gốc (repo dữ liệu 347251369); "
  "(b) ngoài, 2.675 bộ gen của 8 serovar khác tải từ ngân hàng BV-BRC. Bản đông cứng để tái lập nằm ở "
  "results/seqgraph_data/. Các file gốc như accessory.npz, mic.csv, meta.csv thuộc repo dữ liệu gốc.")

H("1.1. Dữ liệu nội bộ — Typhimurium (1.167 bộ gen)",lv=2)
tbl([
 ["File","Kích thước","Nội dung"],
 ["labels.csv","1.167 x 7","Nhãn kháng/nhạy, mỗi cột một thuốc (0 = nhạy, 1 = kháng)"],
 ["determ_allele.csv","1.167 x 71","Gen kháng mức allele (có/không); cột là tên allele, ví dụ blaTEM-1B, aadA1, gyrA(83)"],
 ["determ_gene.csv","1.167 x ~","Như trên nhưng gộp về mức gene (bớt chi tiết allele)"],
 ["accessory.npz","1.167 x 18.125","Ma trận pan-genome có/không của 18.125 gene. Đây là CÁCH BIỂU DIỄN của bài báo gốc"],
 ["mic.csv","1.167 x 7","Giá trị MIC (nồng độ ức chế tối thiểu) cho 7 thuốc, dạng số"],
 ["meta.csv","1.167 x 3","Serotype (đều Typhimurium), Data Year (năm), Region Name (vùng)"],
 ["lineage_clusters.csv","1.167 x 8","Nhãn cụm dòng: cluster_K10 đến cluster_K300 (chia quần thể thành 10 đến 300 nhóm)"],
],[3.6,2.6,10.4])

H("1.2. Dữ liệu ngoài — 8 serovar khác (2.675 bộ gen, BV-BRC)",lv=2)
P("8 serovar: Newport, Enteritidis, Heidelberg, Kentucky, Infantis, Saintpaul, Anatum, Montevideo.")
tbl([
 ["File","Kích thước","Nội dung"],
 ["external_labels.csv","2.675 x 10","Nhãn kháng/nhạy cho 10 thuốc (7 thuốc như nội bộ cộng CIP, NAL, GEN)"],
 ["external_determ.csv","2.675 x 59","Gen kháng mức họ gene; cột là họ, ví dụ CMY, CTX-M, TET, FloR, AAC"],
 ["external_meta.csv","2.675 x 4","serovar (dòng họ), mlst (kiểu dòng), geo (vùng), year (năm 1937 đến 2024)"],
 ["external_qrdr_residues.csv","2.662 x 4","Amino acid thật tại 4 vị trí QRDR: gyrA_83, gyrA_87, parC_80, parC_84 (đọc từ trình tự)"],
 ["external_qrdr.csv","2.662 x 5","Mã hóa đột biến: cột _mut = 1 nếu khác kiểu dại; any_QRDR_mut = có bất kỳ đột biến nào"],
 ["external_labels_brothMIC.csv","~ x 7","Nhãn CHUẨN VÀNG: chỉ giữ kết quả đo bằng pha loãng canh thang (broth-MIC)"],
],[4.3,2.3,10.0])

H("1.3. Dữ liệu tham chiếu",lv=2)
BL([
 "AMRProt: catalog gen kháng của AMRFinderPlus bản 2019, dùng để dựng đồ thị tương đồng trình tự và dò gen ban đầu.",
 "AMRFinderPlus database 2026-08: bản mới, dùng kiểm chứng phần sulfonamide (cài trong môi trường conda tên amr).",
])

H("1.4. Giải thích mã cột hay gặp",lv=2)
P("Mã thuốc (dùng chung cho labels và MIC):",bold=True,after=2)
tbl([
 ["Mã","Thuốc","Mã","Thuốc"],
 ["AMP","ampicillin","FOX","cefoxitin"],
 ["AUG","amoxicillin/clavulanic acid","TET","tetracycline"],
 ["AXO","ceftriaxone","CIP","ciprofloxacin"],
 ["CHL","chloramphenicol","NAL","nalidixic acid"],
 ["FIS","sulfisoxazole (sulfonamide)","GEN","gentamicin"],
],[2.0,6.4,2.0,6.2])
BL([
 "Cột gen kháng (determinant): tên gen hoặc họ gen tạo cơ chế kháng. Ví dụ blaTEM, blaCMY, blaCTX-M (beta-lactam); "
 "tet (tetracycline); sul (sulfonamide); aadA, aac, aph (aminoglycoside); floR, cat (phenicol); gyrA, parC (fluoroquinolone).",
 "Cột QRDR residue: amino acid tại một codon. Kiểu dại là S83, D87 ở gyrA và S80, E84 ở parC; khác đi tức là có đột biến.",
 "Cột lineage cluster_KN: khi chia 1.167 bộ gen thành N nhóm theo độ giống nhau, mỗi genome thuộc nhóm nào.",
 "Nhãn 0/1: 0 là nhạy (thuốc còn tác dụng), 1 là kháng (thuốc mất tác dụng).",
])

# ===== PART 2 =====
H("2. Thí nghiệm mô hình graph và vì sao KHÔNG tốt hơn",lv=1)
P("Ý tưởng graph là coi các bộ gen, hoặc các gen, như các nút trong một mạng lưới, rồi để thông tin lan qua các nút "
  "giống nhau, hi vọng dự đoán tốt hơn. Nhóm đã thử 6 kiểu graph khác nhau. Kết quả: tất cả đều ngang bằng hoặc kém "
  "hơn cách làm đơn giản (F1 càng cao càng tốt).")
tbl([
 ["Mô hình graph","Chế độ","Không graph","Có graph","Kết luận"],
 ["Label spreading (lọc thông thấp)","random CV","0,932","0,927","Ngang bằng (Δ −0,005, p>0,05)"],
 ["GATv2 (graph attention)","random CV","0,926","0,835","Kém rõ"],
 ["GATv2 (graph attention)","blocked theo dòng","0,789","0,462","Kém rất nặng"],
 ["High-pass (lọc thông cao)","random CV","0,901","0,892","Hại nhẹ"],
 ["Gene-graph autoencoder","random CV","0,919","0,906","Không giúp"],
 ["Gene-graph autoencoder","blocked theo dòng","0,824","0,752","Kém hơn"],
 ["Sequence-graph embedding","cross-serovar","0,709","0,47","Kém hơn cơ chế"],
 ["Bipartite genome–determinant GNN","cross-serovar","0,740","0,519","Kém hơn (độ chính xác 0,93 xuống 0,87)"],
],[5.0,2.9,2.3,2.0,4.4])
P("Ghi chú: cột 'Không graph' là mô hình marker/cơ chế đơn giản; 'Có graph' là mô hình graph tương ứng. "
  "Hai dòng cross-serovar lấy mốc so là đặc trưng cơ chế (mechanism) trên dữ liệu ngoài.",size=9.5,color=GREY,after=10)

H("2.1. Vì sao graph không giúp (giải thích)",lv=2)
BL([
 "Dữ liệu gần như một dòng duy nhất: độ giống nhau trung bình giữa các bộ gen (Jaccard) khoảng 0,76, nên đồ thị gần như một khối dày đặc.",
 "Theo lý thuyết phổ (Perron–Frobenius), vector riêng chính của đồ thị gần như trùng với chỉ báo của dòng clonal áp đảo. "
 "Lọc thông thấp (label spreading, GAT) do đó trả về xấp xỉ tỉ lệ kháng trung bình theo dòng; với thuốc kháng hiếm (6 đến 17%) "
 "thì gần như đoán toàn nhạy, nên bỏ sót nhiều ca kháng. Đây chính là hiện tượng over-smoothing thấy ở GAT.",
 "Đặc trưng marker/cơ chế đã bắt tín hiệu gần kịch mức; phần mà đồ thị thêm vào lại trùng với dòng dõi, vốn là yếu tố gây nhiễu "
 "chứ không phải nhân quả, nên không thêm được thông tin dự báo mới.",
 "Kết luận: đây là giới hạn do cấu trúc của dữ liệu, không phải do chưa tinh chỉnh. Vì thế nhóm báo cáo đây là kết quả âm có chứng minh.",
])

# ===== PART 3 =====
H("3. Code nằm ở đâu",lv=1)
H("3.1. Pipeline chính: code/seqgraph_pipeline/",lv=2)
tbl([
 ["Nhóm","Script","Việc"],
 ["Dữ liệu","build_features.py, external_fetch.py, lineage_cluster.py, canon.py, harness.py","Dựng đặc trưng nội bộ, tải dữ liệu ngoài, phân cụm dòng, ánh xạ tên gen, khung đánh giá"],
 ["Graph (seq) ","build_allele_graph.py","Dựng đồ thị tương đồng trình tự allele + embedding"],
 ["Graph (GNN)","exp_gnn.py","Bipartite genome–determinant GNN (cross-serovar)"],
 ["Graph (embedding)","cross_serovar_eval.py","So embedding đồ thị trình tự với đặc trưng cơ chế"],
 ["Graph attention gốc","code/27_graph_attention.ipynb","Label spreading, GATv2, high-pass, gene-graph (script gốc nằm ở scratchpad đã bị dọn, notebook tái lập)"],
 ["Transfer + so sánh","cross_serovar_eval.py, serovar_breakdown.py, exp_showdown.py, exp_pgfam_full.py, exp_kmer_full.py","Chuyển giao cross-serovar, so biểu diễn (cơ chế / k-mer / pan-genome)"],
 ["QRDR / đột biến","qrdr_extract.py, qrdr_eval.py, exp_qrdr_extend.py, exp_qrdr_validate.py","Đọc đột biến QRDR, mở rộng panel, kiểm chứng"],
 ["Thống kê / lâm sàng","stats_ci.py, exp_loso.py, exp_threshold_transfer.py, exp_calibration.py, exp_mic.py","CI bootstrap, LOSO, chuyển ngưỡng, hiệu chuẩn, MIC"],
 ["Dark matter / nhãn","exp_darkmatter.py, exp_dhps*.py, exp_provenance.py, exp_broth.py, prep_amr_fasta.py","Điều tra sulfonamide, số bản sao DHPS, audit nhãn, chạy AMRFinderPlus"],
 ["Negative khác","exp_coresistance*.py, exp_fis.py, exp_temporal.py","Kháng chéo, FIS, theo thời gian"],
 ["Slide / báo cáo","make_slide_figs*.py, build_deck_merged.py, make_docx.py, make_pdf_*.py","Sinh hình, deck, Word, PDF"],
],[3.0,6.0,8.0])

H("3.2. Dữ liệu và kết quả",lv=2)
BL([
 "Dữ liệu đông cứng (tái lập): results/seqgraph_data/",
 "Số liệu kết quả: results/*.csv (ví dụ graph: pilot_gat2.csv, gene_graph.csv, highpass.csv, AE_random_cv.csv, "
 "transfer_bipartite_gnn.csv, showdown_3rep_matched.csv)",
 "Tài liệu phân tích: results/*.md (ví dụ NEWGAP_DARKMATTER.md, STATISTICAL_VALIDATION_C4.md, EXPERIMENTS_OVERNIGHT_LOG.md)",
])

H("3.3. Môi trường chạy",lv=2)
BL([
 "Python: /opt/anaconda3/bin/python (có torch, torch_geometric, xgboost, scikit-learn).",
 "AMRFinderPlus bản mới: môi trường conda tên amr, lệnh /opt/anaconda3/envs/amr/bin/amrfinder.",
 "Lưu ý khi chạy lại trên máy này: đặt biến KMP_DUPLICATE_LIB_OK=TRUE để tránh lỗi thư viện.",
])

doc.save(OUT); print("saved",OUT)
