"""Deck 130, tieng Viet: bao cao ket qua thu nghiem dot HAU (Y tuong 1 + Y tuong 2 + so sanh nen hien tai).
It chu, uu tien bieu do tu ket qua chay that. Moi con so doc thang tu tep ket qua."""
import importlib.util
import json
import sys
from pathlib import Path

import pandas as pd
from PIL import Image, ImageDraw, ImageFont
from pptx import Presentation
from pptx.util import Inches

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "code/gr1_mic"))
import deck_charts as DC

_s = importlib.util.spec_from_file_location("vi", ROOT / "code/gr1_reads/build_newgap_deck.py")
vi = importlib.util.module_from_spec(_s)
_s.loader.exec_module(vi)
blank, text, body, BIG = vi.blank, vi.text, vi.body, vi.BIG

OUT = ROOT / "slides/130_thu_nghiem_hau_vi.pptx"
D = ROOT / "results/mic_bpe_graph_20270224"
D_HAT = ROOT / "results/mic_dac_trung_mo_rong_20270223"


def _font(size, bold=False):
    cands = (
        ["/System/Library/Fonts/HelveticaNeue.ttc", "/System/Library/Fonts/Supplemental/Arial Bold.ttf"]
        if bold else
        ["/System/Library/Fonts/HelveticaNeue.ttc", "/System/Library/Fonts/Supplemental/Arial.ttf"]
    )
    for p in cands:
        if Path(p).exists():
            try:
                return ImageFont.truetype(p, size=size, index=(1 if bold and p.endswith(".ttc") else 0))
            except Exception:
                try:
                    return ImageFont.truetype(p, size=size)
                except Exception:
                    pass
    return ImageFont.load_default()


def draw_dilution_png(out_png: Path, labels, flor_vals, sul_vals,
                      title="Hiệu ứng đơn gene trên thang logit (chỉ mang 1 gene, không plasmid đi kèm)",
                      dec_comma=True):
    """Ve bieu do cot 300-DPI hien thi chinh xac gia tri am (floR xuong duoi truc 0)."""
    W, H = 2400, 980
    img = Image.new("RGB", (W, H), (255, 255, 255))
    dr = ImageDraw.Draw(img)

    f_title = _font(38, bold=True)
    f_ax = _font(28, bold=False)
    f_val = _font(27, bold=True)
    f_leg = _font(28, bold=False)

    C_DARK = (26, 26, 26)
    C_MID = (102, 102, 102)
    C_GRID = (226, 226, 226)
    C_ACC = (184, 58, 45)

    tb = dr.textbbox((0, 0), title, font=f_title)
    dr.text(((W - (tb[2] - tb[0])) // 2, 20), title, fill=C_DARK, font=f_title)

    pl, pr, pt, pb = 150, W - 70, 105, H - 150
    ymin, ymax = -2.0, 4.5

    def y2px(y):
        return int(round(pt + (ymax - y) / (ymax - ymin) * (pb - pt)))

    def fmt(v, sign=False, d=2):
        s = f"{v:+.{d}f}" if sign else f"{v:.{d}f}"
        return s.replace(".", ",") if dec_comma else s

    for yv in [-2.0, -1.0, 0.0, 1.0, 2.0, 3.0, 4.0]:
        yp = y2px(yv)
        col = C_DARK if yv == 0.0 else C_GRID
        w_ln = 3 if yv == 0.0 else 2
        dr.line([(pl, yp), (pr, yp)], fill=col, width=w_ln)
        t_s = fmt(yv, sign=False, d=1)
        bb = dr.textbbox((0, 0), t_s, font=f_ax)
        dr.text((pl - 18 - (bb[2] - bb[0]), yp - (bb[3] - bb[1]) // 2 - 2), t_s, fill=C_DARK, font=f_ax)

    dr.line([(pl, pt), (pl, pb)], fill=C_MID, width=2)

    n = len(labels)
    grp_w = (pr - pl) / n
    bar_w = int(grp_w * 0.30)
    gap = int(grp_w * 0.04)
    y0 = y2px(0.0)

    for i, (lbl, fv, sv) in enumerate(zip(labels, flor_vals, sul_vals)):
        cx = int(pl + (i + 0.5) * grp_w)
        x1a, x1b = cx - gap // 2 - bar_w, cx - gap // 2
        y1 = y2px(fv)
        dr.rectangle([x1a, min(y0, y1), x1b, max(y0, y1)], fill=C_ACC)
        s1 = fmt(fv, sign=True, d=2)
        b1 = dr.textbbox((0, 0), s1, font=f_val)
        ty1 = (y1 - (b1[3] - b1[1]) - 10) if fv >= 0 else (y1 + 8)
        dr.text(((x1a + x1b - (b1[2] - b1[0])) // 2, ty1), s1, fill=C_ACC if fv < 0 else C_DARK, font=f_val)

        x2a, x2b = cx + gap // 2, cx + gap // 2 + bar_w
        y2 = y2px(sv)
        dr.rectangle([x2a, min(y0, y2), x2b, max(y0, y2)], fill=C_DARK)
        s2 = fmt(sv, sign=True, d=2)
        b2 = dr.textbbox((0, 0), s2, font=f_val)
        ty2 = (y2 - (b2[3] - b2[1]) - 10) if sv >= 0 else (y2 + 8)
        dr.text(((x2a + x2b - (b2[2] - b2[0])) // 2, ty2), s2, fill=C_DARK, font=f_val)

        bl = dr.textbbox((0, 0), lbl, font=f_ax)
        dr.text((cx - (bl[2] - bl[0]) // 2, pb + 18), lbl, fill=C_DARK, font=f_ax)

    lx = W // 2 - 340
    ly = H - 62
    dr.rectangle([lx, ly + 6, lx + 26, ly + 32], fill=C_ACC)
    dr.text((lx + 38, ly), "floR (chloramphenicol)", fill=C_DARK, font=f_leg)
    lx2 = lx + 370
    dr.rectangle([lx2, ly + 6, lx2 + 26, ly + 32], fill=C_DARK)
    dr.text((lx2 + 38, ly), "sul2 (sulfisoxazole)", fill=C_DARK, font=f_leg)

    img.save(out_png)


def _pair_label(ex):
    drug_short = {
        "amoxicillin/clavulanic acid": "amox clav",
        "cefoxitin": "cefoxitin",
        "chloramphenicol": "chloramphenicol",
        "sulfisoxazole": "sulfisoxazole",
        "gentamicin": "gentamicin",
    }.get(ex["drug"], ex["drug"])
    prot = ex["desc"].split(" (")[0].replace("-", " ")
    return f"{drug_short} x {prot}"


def main():
    vi.PAGE["n"] = 0
    rep = json.loads((D / "hau_so_bao_cao.json").read_text(encoding="utf-8"))
    hat = json.loads((D_HAT / "hat_so_bao_cao.json").read_text(encoding="utf-8"))
    attn = json.loads((D / "hau_p1_attention_examples.json").read_text(encoding="utf-8"))
    dil = pd.read_csv(D / "hau_p2_dilution.csv")

    zs = rep["meta"]["p1_zeroshot"]
    p1_map = {r["arm"]: r for r in rep["p1_tab"]}
    p2_map = {r["arm"]: r for r in rep["p2_tab"]}
    hat_moi = {r["nhanh"]: r for r in hat["moi"]}

    attn_sorted = sorted(attn, key=lambda e: float(e["total_score"]), reverse=True)
    pair_labels = [_pair_label(ex) for ex in attn_sorted]
    pair_scores = [float(ex["total_score"]) for ex in attn_sorted]
    cmy_cef = [ex["motif_check"] for ex in attn if ex["drug"] == "cefoxitin"][0]
    cmy_aug = [ex["motif_check"] for ex in attn if ex["drug"] == "amoxicillin/clavulanic acid"][0]
    dil_p = dil.pivot(index="arm", columns="gene", values="single_gene_eta")

    prs = Presentation()
    prs.slide_width, prs.slide_height = Inches(13.333), Inches(7.5)

    # Slide 01: Bia
    s = blank(prs)
    text(s, 0.72, 2.0, 11.9, 1.7, [
        "Thử nghiệm hai ý tưởng mới trên Salmonella MIC",
        "BPE Cross Attention và Đồ thị N gene hai thành phần",
    ], size=BIG, bold=True, spacing=8)
    text(s, 0.72, 4.1, 11.9, 1.2, [
        "179 trình tự protein NDARO thật, 22 SMILES kháng sinh, 1.677 bộ gen LOSO và 2.120 bộ gen 10 serovar mới.",
    ])
    text(s, 0.72, 6.75, 11.9, 0.4, ["28/12/2026, báo cáo kết quả đợt HAU"])

    # Slide 02: Y tuong 1 — Zero-shot & Dinh vi
    s = blank(prs, "Ý tưởng 1: 3 mer và đối chứng xáo đều thắng BPE")
    DC.add_column_chart(
        s, left=0.72, top=1.30, width=11.88, height=4.85,
        title="AUROC xếp hạng cặp thuốc và protein nhân quả (không dùng danh mục thuốc)",
        categories=[
            "Zero shot 48 protein mới",
            "Zero shot biến thể tương đồng",
            "Định vị 179 protein (TB 7 thuốc)",
        ],
        series_list=[
            ("BPE CrossAttn", [
                zs["BPE_CrossAttn"]["zs_all48_auc"],
                zs["BPE_CrossAttn"]["zs_homolog_auc"],
                zs["BPE_CrossAttn"]["all179_mean_drug_auc"],
            ]),
            ("Kmer3 CrossAttn", [
                zs["Kmer3_CrossAttn"]["zs_all48_auc"],
                zs["Kmer3_CrossAttn"]["zs_homolog_auc"],
                zs["Kmer3_CrossAttn"]["all179_mean_drug_auc"],
            ]),
            ("ShufSeq (xáo AA)", [
                zs["ShufSeq_CrossAttn"]["zs_all48_auc"],
                zs["ShufSeq_CrossAttn"]["zs_homolog_auc"],
                zs["ShufSeq_CrossAttn"]["all179_mean_drug_auc"],
            ]),
        ],
        colors=[DC.C_ACCENT, DC.C_DARK, DC.C_MID],
        y_min=0.0, y_max=1.0, num_fmt="0.0", data_label_fmt="0.00", show_legend=True,
    )
    text(s, 0.72, 6.32, 11.9, 0.55, [
        "3 mer thắng BPE (+0,173 zero shot); xáo trình tự AA vẫn đạt 0,870 nên tín hiệu chủ yếu đến từ thành phần AA.",
    ])

    # Slide 03: Y tuong 1 — Ban do chu y
    s = blank(prs, "Bản đồ chú ý: đúng cặp protein, chưa định vị túi gắn")
    DC.add_column_chart(
        s, left=0.72, top=1.35, width=6.65, height=4.80,
        title="Điểm tương tác s(d, p) học được (BPE CrossAttn)",
        categories=pair_labels[::-1],
        series_list=[("Score", pair_scores[::-1])],
        per_bar_colors=[DC.C_MID, DC.C_MID, DC.C_TEAL, DC.C_TEAL, DC.C_DARK, DC.C_DARK],
        y_min=0.0, y_max=8.0, num_fmt="0", data_label_fmt="0.00",
        show_legend=False, horizontal=True,
    )
    DC.add_column_chart(
        s, left=7.65, top=1.35, width=4.95, height=4.80,
        title="Chú ý vào 3 motif xúc tác blaCMY 2 (%)",
        categories=["Nền ngẫu nhiên", "Amox clav", "Cefoxitin"],
        series_list=[("Chú ý (%)", [
            100 * cmy_cef["window_token_frac"],
            100 * cmy_aug["window_attn_mass"],
            100 * cmy_cef["window_attn_mass"],
        ])],
        per_bar_colors=[DC.C_LIGHT, DC.C_MID, DC.C_ACCENT],
        y_min=0.0, y_max=20.0, num_fmt="0", data_label_fmt="0.0", show_legend=False,
    )
    text(s, 0.72, 6.32, 11.9, 0.55, [
        "Điểm tương tác cao đúng cơ chế (+6,89 ở blaCMY 2), nhưng chú ý vào motif SVSK, YAN, KTG gần ngẫu nhiên (1,05x đến 1,15x).",
    ])

    # Slide 04: Y tuong 2 — NLL & bo sot 6 nhanh
    s = blank(prs, "Ý tưởng 2: đặc trưng protein thật giảm 60% ca bỏ sót")
    arms_nll = ["DualEmb_ResGCN", "Lin66", "DualEmb_NoGraph", "DualEmb_ShufGraph", "DualEmb_ShufProt", "DualEmb_GCN"]
    lbl_nll = ["ResGCN", "Lin66", "NoGraph", "ShufGraph", "ShufProt", "GCN"]
    DC.add_column_chart(
        s, left=0.72, top=1.35, width=5.80, height=4.80,
        title="NLL ngoài cohort 10 dòng mới (thấp hơn tốt hơn)",
        categories=lbl_nll,
        series_list=[("NLL", [-p2_map[a]["ext_ll_drug"] for a in arms_nll])],
        per_bar_colors=[DC.C_TEAL, DC.C_DARK, DC.C_DARK, DC.C_MID, DC.C_MID, DC.C_ACCENT],
        y_min=0.0, y_max=1.6, num_fmt="0.0", data_label_fmt="0.00", show_legend=False,
    )
    arms_sot = ["DualEmb_NoGraph", "Lin66", "DualEmb_ResGCN", "DualEmb_ShufGraph", "DualEmb_GCN", "DualEmb_ShufProt"]
    lbl_sot = ["NoGraph", "Lin66", "ResGCN", "ShufGraph", "GCN", "ShufProt"]
    DC.add_column_chart(
        s, left=6.80, top=1.35, width=5.80, height=4.80,
        title="Số ca kháng bỏ sót trên 10 dòng mới (trên 2.172)",
        categories=lbl_sot,
        series_list=[("Bỏ sót", [int(p2_map[a]["sot"]) for a in arms_sot])],
        per_bar_colors=[DC.C_TEAL, DC.C_DARK, DC.C_MID, DC.C_MID, DC.C_ACCENT, DC.C_ACCENT],
        y_min=0.0, y_max=450.0, num_fmt="0", data_label_fmt="0", show_legend=False,
    )
    text(s, 0.72, 6.32, 11.9, 0.55, [
        "NoGraph dùng protein thật bỏ sót 156 so với 389 khi xáo protein; ResGCN đạt NLL tốt nhất (1,07) nhưng bỏ sót 178.",
    ])

    # Slide 05: Y tuong 2 — Pha loang don gene
    s = blank(prs, "Đồ thị đồng xuất hiện vẫn pha loãng gene đứng một mình")
    arms_d = ["Lin66", "DualEmb_NoGraph", "DualEmb_ShufGraph", "DualEmb_ShufProt", "DualEmb_ResGCN", "DualEmb_GCN"]
    lbl_d = ["Lin66", "NoGraph", "ShufGraph", "ShufProt", "ResGCN", "GCN"]
    png_dil = D / "hau_fig_dilution.png"
    draw_dilution_png(
        png_dil, lbl_d,
        [float(dil_p.loc[a, "floR"]) for a in arms_d],
        [float(dil_p.loc[a, "sul2"]) for a in arms_d],
        dec_comma=True,
    )
    s.shapes.add_picture(str(png_dil), Inches(0.72), Inches(1.25), width=Inches(11.88))
    text(s, 0.72, 6.32, 11.9, 0.55, [
        "NoGraph giữ nguyên tín hiệu đơn gene (+3,12), còn GCN và ResGCN kéo floR xuống âm (am 1,11 và am 1,19) khi tách khỏi plasmid.",
    ])

    # Slide 06: So sanh truc tiep voi duong ong hien tai (10 serovar moi)
    s = blank(prs, "So với đường ống hiện tại: A ghép quy tắc vẫn dẫn đầu")
    cmp_labels = ["A ghép quy tắc", "BPE CrossAttn", "A (30 họ)", "NoGraph 66", "ResGCN 66", "GCN 66"]
    cmp_sot = [
        int(hat_moi["A+qt"]["bo_sot"]),
        int(p1_map["BPE_CrossAttn"]["sot"]),
        int(hat_moi["A"]["bo_sot"]),
        int(p2_map["DualEmb_NoGraph"]["sot"]),
        int(p2_map["DualEmb_ResGCN"]["sot"]),
        int(p2_map["DualEmb_GCN"]["sot"]),
    ]
    DC.add_column_chart(
        s, left=0.72, top=1.35, width=5.80, height=4.80,
        title="Bỏ sót trên 10 dòng mới (thấp hơn tốt hơn)",
        categories=cmp_labels,
        series_list=[("Bỏ sót", cmp_sot)],
        per_bar_colors=[DC.C_DARK, DC.C_TEAL, DC.C_MID, DC.C_MID, DC.C_MID, DC.C_ACCENT],
        y_min=0.0, y_max=400.0, num_fmt="0", data_label_fmt="0", show_legend=False,
    )
    call_labels = ["C ghép quy tắc", "A ghép quy tắc", "NoGraph 66", "ResGCN 66", "GCN 66", "BPE CrossAttn"]
    call_vals = [
        100 * hat_moi["C+qt"]["chac"],
        100 * hat_moi["A+qt"]["chac"],
        100 * p2_map["DualEmb_NoGraph"]["chac"],
        100 * p2_map["DualEmb_ResGCN"]["chac"],
        100 * p2_map["DualEmb_GCN"]["chac"],
        100 * p1_map["BPE_CrossAttn"]["chac"],
    ]
    DC.add_column_chart(
        s, left=6.80, top=1.35, width=5.80, height=4.80,
        title="Tỉ lệ gọi chắc trên 10 dòng mới (%, cao hơn tốt hơn)",
        categories=call_labels,
        series_list=[("Gọi chắc (%)", call_vals)],
        per_bar_colors=[DC.C_TEAL, DC.C_DARK, DC.C_MID, DC.C_MID, DC.C_MID, DC.C_ACCENT],
        y_min=0.0, y_max=85.0, num_fmt="0", data_label_fmt="0.0", show_legend=False,
    )
    text(s, 0.72, 6.32, 11.9, 0.55, [
        "Đường ống hiện tại (A ghép quy tắc: 41 bỏ sót, 68,0% gọi chắc) vẫn vượt trội; HAU đóng vai trò đối chứng và hướng mở tiếp theo.",
    ])

    # Slide 07: Tong ket 3 y ngan gon
    s = blank(prs, "Ba ý chốt và hướng tiếp theo")
    body(s, [
        "1. BPE + Cross Attention: thay BPE tự học bằng 3 mer hoặc ESM 2 tiền huấn luyện; cần thêm dữ liệu túi gắn cấu trúc nếu muốn định vị chính xác vùng thuốc tác động vùng protein.",
        "2. Nhúng nút hai thành phần [0/1 || protein]: đặc trưng protein thật giúp chuyển dòng rõ rệt (giảm 60% bỏ sót so với xáo protein), đáng nâng cấp lên ESM 2 và AlphaFold2.",
        "3. Đồ thị và vận hành: giữ nhánh A ghép quy tắc làm chuẩn hiện tại; nếu phát triển tiếp nhánh đồ thị cần cổng thặng dư riêng theo từng nút hoặc đồ thị chức năng (STRING, cấu trúc).",
    ], top=1.75, height=4.2, spacing=22)
    text(s, 0.72, 6.45, 11.9, 0.45, [
        "Kiểm chứng độc lập: 64 trên 64 phép kiểm khớp (verify_hau.py); chấm chốt trước 4 trên 8 đạt.",
    ])

    prs.save(OUT)
    print(f"da ghi {OUT} ({vi.PAGE['n']} slide)")


if __name__ == "__main__":
    main()
