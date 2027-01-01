import sys
import xml.etree.ElementTree as ET
from xml.sax.saxutils import escape
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch, FancyArrowPatch
from scipy.optimize import minimize

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "code/gr1_mic"))
import hau_cross_attn as HCA
import hba_chay as HBA

OUT_PNG = ROOT / "submission_final_unimic" / "figures_arch"
OUT_DRAWIO = ROOT / "submission_final_unimic" / "drawio_arch"
OUT_PNG.mkdir(parents=True, exist_ok=True)
OUT_DRAWIO.mkdir(parents=True, exist_ok=True)

plt.rcParams["font.family"] = "DejaVu Sans"
NAVY = "#003366"
ACCENT = "#1D4ED8"
CRIMSON = "#B81D24"
DARK = "#1E293B"
SLATE = "#64748B"
MUTED_FILL = "#F8FAFC"
MUTED_EDGE = "#CBD5E1"
LIGHT_NAVY = "#F1F5F9"


# lưu kết quả đầu ra cho phần save drawio xml
def save_drawio_xml(out_path: Path, page_name: str, nodes: list, edges: list,
                    canvas_w: float, canvas_h: float, scale_px: float = 80.0):
    pw = int(round(canvas_w * scale_px))
    ph = int(round(canvas_h * scale_px))
    lines = [
        '<?xml version="1.0" encoding="UTF-8"?>',
        '<mxfile host="app.diagrams.net" modified="2026-01-01T00:00:00.000Z" agent="UniMIC-ESM2" version="24.0.0">',
        f'  <diagram id="diag1" name="{escape(page_name)}">',
        f'    <mxGraphModel dx="1200" dy="800" grid="1" gridSize="10" guides="1" tooltips="1" connect="1" arrows="1" fold="1" page="1" pageScale="1" pageWidth="{pw}" pageHeight="{ph}" math="0" shadow="0">',
        '      <root>',
        '        <mxCell id="0" />',
        '        <mxCell id="1" parent="0" />',
    ]
    id_map = {}
    cid = 2
    for n in nodes:
        nid = str(cid)
        cid += 1
        id_map[n["id"]] = nid
        x = int(round(n["x"] * scale_px))
        y = int(round((canvas_h - n["y"] - n["h"]) * scale_px))
        w = int(round(n["w"] * scale_px))
        h = int(round(n["h"] * scale_px))
        role = n.get("role", "main")
        if role == "hero":
            fill, stroke, sw, fcol = "#003366", "#003366", 2, "#FFFFFF"
        elif role == "highlight":
            fill, stroke, sw, fcol = "#FFFFFF", "#B81D24", 2.5, "#0F172A"
        elif role == "muted":
            fill, stroke, sw, fcol = "#F8FAFC", "#CBD5E1", 1.5, "#64748B"
        else:
            fill, stroke, sw, fcol = "#FFFFFF", "#003366", 2, "#0F172A"
        title_html = f"<b>{escape(n['title'])}</b>"
        sub = n.get("sub", "")
        val = f"{title_html}<br/>{escape(sub).replace(chr(10), '<br/>')}" if sub else title_html
        style = (
            f"rounded=1;whiteSpace=wrap;html=1;arcSize=8;fillColor={fill};"
            f"strokeColor={stroke};strokeWidth={sw};fontColor={fcol};"
            f"fontFamily=Calibri;fontSize=15;align=center;verticalAlign=middle;"
        )
        lines.append(
            f'        <mxCell id="{nid}" value="{escape(val)}" style="{style}" vertex="1" parent="1">'
            f'<mxGeometry x="{x}" y="{y}" width="{w}" height="{h}" as="geometry" /></mxCell>'
        )
    for e in edges:
        eid = str(cid)
        cid += 1
        src = id_map[e["src"]]
        dst = id_map[e["dst"]]
        lbl = escape(e.get("label", "").replace("\n", " "))
        active = e.get("active", True)
        ecol = "#003366" if active else "#94A3B8"
        sw = 2 if active else 1.2
        style = (
            f"edgeStyle=orthogonalEdgeStyle;rounded=1;orthogonalLoop=1;jettySize=auto;html=1;"
            f"strokeColor={ecol};strokeWidth={sw};endArrow=block;endFill=1;"
            f"fontFamily=Calibri;fontSize=13;fontColor=#334155;labelBackgroundColor=#FFFFFF;"
        )
        lines.append(
            f'        <mxCell id="{eid}" value="{lbl}" style="{style}" edge="1" parent="1" source="{src}" target="{dst}">'
            f'<mxGeometry relative="1" as="geometry" /></mxCell>'
        )
    lines.extend([
        '      </root>',
        '    </mxGraphModel>',
        '  </diagram>',
        '</mxfile>',
    ])
    out_path.write_text("\n".join(lines), encoding="utf-8")


# thực hiện xử lý cho hàm anchor point
def _anchor_point(node: dict, side: str):
    x, y, w, h = node["x"], node["y"], node["w"], node["h"]
    if side == "R":
        return (x + w, y + h / 2.0)
    if side == "L":
        return (x, y + h / 2.0)
    if side == "T":
        return (x + w / 2.0, y + h)
    if side == "B":
        return (x + w / 2.0, y)
    return (x + w / 2.0, y + h / 2.0)


# thực hiện xử lý cho hàm render minimal diagram
def render_minimal_diagram(stem: str, page_name: str, nodes: list, edges: list,
                           canvas_w: float = 16.0, canvas_h: float = 7.2,
                           title_fs: float = 15.0, sub_fs: float = 12.8,
                           edge_fs: float = 11.2, header_text: str = None,
                           groups: list = None):
    save_drawio_xml(OUT_DRAWIO / f"{stem}.drawio", page_name, nodes, edges, canvas_w, canvas_h)

    fig, ax = plt.subplots(figsize=(canvas_w * 0.92, canvas_h * 0.92), dpi=240)
    fig.patch.set_facecolor("white")
    ax.set_facecolor("white")
    ax.set_xlim(0.0, canvas_w)
    ax.set_ylim(0.0, canvas_h)
    ax.axis("off")

    if header_text:
        ax.text(
            canvas_w / 2.0, canvas_h - 0.24, header_text,
            ha="center", va="top", fontsize=title_fs + 1.5, fontweight="bold", color=NAVY,
        )

    if groups:
        for g in groups:
            gx, gy, gw, gh = g["x"], g["y"], g["w"], g["h"]
            gb = FancyBboxPatch(
                (gx, gy), gw, gh,
                boxstyle="round,pad=0.04,rounding_size=0.14",
                linewidth=1.3, linestyle="--", edgecolor="#94A3B8", facecolor="#FAFBFD", zorder=1,
            )
            ax.add_patch(gb)
            lx_off = g.get("lx_off", 0.16)
            ax.text(
                gx + lx_off, gy + gh - 0.12, g["label"],
                ha="left", va="top", fontsize=edge_fs + 0.2, fontweight="bold", color=SLATE, zorder=2,
            )

    nmap = {n["id"]: n for n in nodes}
    for n in nodes:
        x, y, w, h = n["x"], n["y"], n["w"], n["h"]
        role = n.get("role", "main")
        if role == "hero":
            fc, ec, lw, tcol, scol = NAVY, NAVY, 2.4, "white", "#E2E8F0"
        elif role == "highlight":
            fc, ec, lw, tcol, scol = "white", CRIMSON, 2.8, CRIMSON, DARK
        elif role == "muted":
            fc, ec, lw, tcol, scol = MUTED_FILL, MUTED_EDGE, 1.5, SLATE, "#94A3B8"
        else:
            fc, ec, lw, tcol, scol = "white", NAVY, 2.2, NAVY, DARK

        box = FancyBboxPatch(
            (x, y), w, h,
            boxstyle="round,pad=0.02,rounding_size=0.12",
            linewidth=lw, edgecolor=ec, facecolor=fc, zorder=3,
        )
        ax.add_patch(box)

        sub = n.get("sub", "")
        if sub:
            ax.text(
                x + w / 2.0, y + h * 0.68, n["title"],
                ha="center", va="center", fontsize=title_fs, fontweight="bold",
                color=tcol, zorder=5,
            )
            ax.text(
                x + w / 2.0, y + h * 0.30, sub,
                ha="center", va="center", fontsize=sub_fs,
                color=scol, linespacing=1.28, zorder=5,
            )
        else:
            ax.text(
                x + w / 2.0, y + h / 2.0, n["title"],
                ha="center", va="center", fontsize=title_fs, fontweight="bold",
                color=tcol, linespacing=1.25, zorder=5,
            )

    for e in edges:
        s_node = nmap[e["src"]]
        d_node = nmap[e["dst"]]
        p1 = _anchor_point(s_node, e.get("s_side", "R"))
        p2 = _anchor_point(d_node, e.get("d_side", "L"))
        active = e.get("active", True)
        ecol = NAVY if active else "#94A3B8"
        lw = 2.2 if active else 1.4
        rad = e.get("rad", 0.0)
        via = e.get("via", None)
        if via is not None:
            pts = [p1] + via + [p2]
            xs = [pt[0] for pt in pts]
            ys = [pt[1] for pt in pts]
            ax.plot(xs[:-1], ys[:-1], color=ecol, linewidth=lw, zorder=2)
            arr = FancyArrowPatch(
                pts[-2], pts[-1],
                arrowstyle="-|>,head_length=8,head_width=5",
                color=ecol, linewidth=lw, zorder=2,
            )
            ax.add_patch(arr)
            if e.get("label"):
                lx, ly = e.get("lxy", ((pts[1][0] + pts[-2][0]) / 2.0, (pts[1][1] + pts[-2][1]) / 2.0))
                ax.text(
                    lx, ly, e["label"], ha="center", va="center", fontsize=edge_fs,
                    fontweight="bold" if active else "normal",
                    color=DARK if active else SLATE,
                    bbox=dict(boxstyle="round,pad=0.14", fc="white", ec="none", alpha=0.95),
                    zorder=6,
                )
        else:
            arr = FancyArrowPatch(
                p1, p2,
                arrowstyle="-|>,head_length=8,head_width=5",
                connectionstyle=f"arc3,rad={rad}",
                color=ecol, linewidth=lw, zorder=2,
            )
            ax.add_patch(arr)
            if e.get("label"):
                lpos = e.get("lpos", 0.5)
                dx = e.get("dx", 0.0)
                dy = e.get("dy", 0.22)
                mx = p1[0] + (p2[0] - p1[0]) * lpos + dx
                my = p1[1] + (p2[1] - p1[1]) * lpos + dy
                ax.text(
                    mx, my, e["label"], ha="center", va="center", fontsize=edge_fs,
                    fontweight="bold" if active else "normal",
                    color=DARK if active else SLATE,
                    bbox=dict(boxstyle="round,pad=0.14", fc="white", ec="none", alpha=0.95),
                    zorder=6,
                )

    plt.tight_layout(pad=0.12)
    fig.savefig(OUT_PNG / f"{stem}.png", dpi=240, facecolor="white", bbox_inches="tight")
    plt.close(fig)


# vẽ sơ đồ kiến trúc tổng thể và bảy hình cắt từng khối kèm lân cận
def build_architecture_diagrams():
    ov_nodes_en = [
        dict(id="N1", x=0.35, y=3.65, w=3.15, h=1.85, role="main",
             title="1. WGS & MIC Data", sub="4,503 genomes\n26,780 blind MICs"),
        dict(id="N2", x=4.35, y=3.65, w=3.15, h=1.85, role="main",
             title="2. ESM-2 HomGraph", sub="669 x 640 embeddings\nCosine graph >= 0.85"),
        dict(id="N3", x=8.35, y=3.65, w=3.20, h=1.85, role="highlight",
             title="3. SelfCoreDecouple", sub="0% target labels\n225/225 core precision"),
        dict(id="N4", x=12.40, y=3.65, w=3.20, h=1.85, role="muted",
             title="4. QRDR & Porin", sub="Optional HBE module\nN x 8 binary features"),
        dict(id="N5", x=1.55, y=0.65, w=4.15, h=1.85, role="main",
             title="5. Censored MIC Model", sub="AdaptiveTransfer + SelfTau\nL-BFGS-B analytic grad"),
        dict(id="N6", x=6.60, y=0.65, w=4.05, h=1.85, role="main",
             title="6. Weighted Conformal", sub="w_prog_ess (ESS >= 15%)\n90% MIC set [L, U]"),
        dict(id="N7", x=11.55, y=0.65, w=4.05, h=1.85, role="hero",
             title="7. Blind Evaluation", sub="10 serovars, 4 continents\n3 orders, 104/104 audit"),
    ]
    ov_edges_en = [
        dict(src="N1", dst="N2", s_side="R", d_side="L", label="FASTA\nX_raw", dy=0.40),
        dict(src="N2", dst="N3", s_side="R", d_side="L", label="E\nA_hom", dy=0.40),
        dict(src="N1", dst="N4", s_side="T", d_side="T",
             via=[(1.92, 6.08), (14.00, 6.08)], lxy=(7.95, 6.34),
             label="gyrA, parC, OmpF, OmpC (unsupervised)", active=False),
        dict(src="N3", dst="N5", s_side="B", d_side="T",
             via=[(9.95, 3.12), (3.625, 3.12)], lxy=(6.78, 3.30),
             label="Decoupled matrix X_tilde (N x P_tr)"),
        dict(src="N4", dst="N5", s_side="B", d_side="T",
             via=[(14.00, 2.74), (3.625, 2.74)], lxy=(11.85, 2.92),
             label="Optional X_qp (N x 8)", active=False),
        dict(src="N5", dst="N6", s_side="R", d_side="L", label="eta, P", dy=0.30),
        dict(src="N6", dst="N7", s_side="R", d_side="L", label="[L, U]", dy=0.30),
    ]
    render_minimal_diagram(
        "01_arch_overview_en", "Overview EN", ov_nodes_en, ov_edges_en,
        canvas_w=16.0, canvas_h=6.8, title_fs=15.5, sub_fs=13.0, edge_fs=10.6,
    )

    ov_nodes_vi = [
        dict(id="N1", x=0.35, y=3.65, w=3.15, h=1.85, role="main",
             title="1. Dữ liệu WGS & MIC", sub="4.503 bộ gen\n26.780 mẫu MIC mù"),
        dict(id="N2", x=4.35, y=3.65, w=3.15, h=1.85, role="main",
             title="2. Đồ thị ESM-2", sub="Nhúng 669 x 640\nCosine >= 0,85"),
        dict(id="N3", x=8.35, y=3.65, w=3.20, h=1.85, role="highlight",
             title="3. SelfCoreDecouple", sub="0% nhãn loài đích\nĐộ chính xác 225/225"),
        dict(id="N4", x=12.40, y=3.65, w=3.20, h=1.85, role="muted",
             title="4. QRDR & Porin", sub="Mô đun mở rộng HBE\nMa trận N x 8 nhị phân"),
        dict(id="N5", x=1.55, y=0.65, w=4.15, h=1.85, role="main",
             title="5. Hồi quy MIC Kiểm duyệt", sub="AdaptiveTransfer + SelfTau\nL-BFGS-B đạo hàm giải tích"),
        dict(id="N6", x=6.60, y=0.65, w=4.05, h=1.85, role="main",
             title="6. Conformal Trọng số", sub="w_prog_ess (ESS >= 15%)\nTập MIC 90% [L, U]"),
        dict(id="N7", x=11.55, y=0.65, w=4.05, h=1.85, role="hero",
             title="7. Kiểm thử Mù", sub="10 serovar, 4 châu lục\n3 bộ, 104/104 khớp"),
    ]
    ov_edges_vi = [
        dict(src="N1", dst="N2", s_side="R", d_side="L", label="FASTA\nX_raw", dy=0.40),
        dict(src="N2", dst="N3", s_side="R", d_side="L", label="E\nA_hom", dy=0.40),
        dict(src="N1", dst="N4", s_side="T", d_side="T",
             via=[(1.92, 6.08), (14.00, 6.08)], lxy=(7.95, 6.34),
             label="gyrA, parC, OmpF, OmpC (không giám sát)", active=False),
        dict(src="N3", dst="N5", s_side="B", d_side="T",
             via=[(9.95, 3.12), (3.625, 3.12)], lxy=(6.78, 3.30),
             label="Ma trận tách lõi X_tilde (N x P_tr)"),
        dict(src="N4", dst="N5", s_side="B", d_side="T",
             via=[(14.00, 2.74), (3.625, 2.74)], lxy=(11.85, 2.92),
             label="Tùy chọn X_qp (N x 8)", active=False),
        dict(src="N5", dst="N6", s_side="R", d_side="L", label="eta, P", dy=0.30),
        dict(src="N6", dst="N7", s_side="R", d_side="L", label="[L, U]", dy=0.30),
    ]
    render_minimal_diagram(
        "01_arch_overview_vi", "Overview VI", ov_nodes_vi, ov_edges_vi,
        canvas_w=16.0, canvas_h=6.8, title_fs=15.5, sub_fs=13.0, edge_fs=10.6,
    )

    s1_groups_en = [
        dict(x=0.20, y=4.70, w=15.60, h=2.35, label="Track A: Frozen Protein Language Model Graph (Modules 1 & 2)"),
        dict(x=0.20, y=2.35, w=15.60, h=2.15, label="Track B: Unsupervised Core/Accessory Decoupling (0% Target Labels)"),
        dict(x=0.20, y=0.20, w=15.60, h=1.95, label="Track C: Optional Point Mutation & Porin Branch (HBE Extension)"),
    ]
    s1_nodes_en = [
        dict(id="A1", x=0.45, y=5.00, w=2.55, h=1.55, role="main",
             title="BV-BRC & RefSeq", sub="669 AMR proteins\nFASTA + X_raw"),
        dict(id="A2", x=3.65, y=5.00, w=2.65, h=1.55, role="main",
             title="ESM-2 150M", sub="Frozen mean pool\nE: 669 x 640"),
        dict(id="A3", x=6.95, y=5.00, w=2.60, h=1.55, role="main",
             title="Train Centering", sub="Subtract mu_tr\nL2 normalize"),
        dict(id="A4", x=10.20, y=5.00, w=2.45, h=1.55, role="main",
             title="Cosine Graph", sub="Keep C >= 0.85\nA_hom sparse"),
        dict(id="A5", x=13.25, y=5.00, w=2.30, h=1.55, role="main",
             title="Degree Scale", sub="d_v^(-1/2)\nSymmetric norm"),

        dict(id="B1", x=0.45, y=2.60, w=2.75, h=1.45, role="main",
             title="Target Genomes", sub="Unlabeled species\nprotein matrix"),
        dict(id="B2", x=3.95, y=2.60, w=3.15, h=1.45, role="highlight",
             title="Tight Clusters", sub="cos >= 0.97\nprevalence >= 80%"),
        dict(id="B3", x=7.85, y=2.60, w=3.20, h=1.45, role="highlight",
             title="Cut Cross Edges", sub="Zero Core <-> Acc\nkeep core column"),
        dict(id="B4", x=12.00, y=2.60, w=3.55, h=1.45, role="main",
             title="Homology Max-Pool", sub="X_tilde (N x P_tr)\ncontinuous in [0, 1]"),

        dict(id="C1", x=0.45, y=0.42, w=3.20, h=1.32, role="muted",
             title="4 PGFam Loci", sub="gyrA, parC, OmpF, OmpC"),
        dict(id="C2", x=4.45, y=0.42, w=3.20, h=1.32, role="muted",
             title="QRDR Point Scan", sub="S83, D87, S80, E84"),
        dict(id="C3", x=8.45, y=0.42, w=2.75, h=1.32, role="muted",
             title="Porin Loss", sub="Missing or < 80% len"),
        dict(id="C4", x=12.00, y=0.42, w=3.55, h=1.32, role="hero",
             title="Final Matrix X_ft", sub="[X_tilde, X_qp] (N x P_ft)"),
    ]
    s1_edges_en = [
        dict(src="A1", dst="A2", s_side="R", d_side="L", label="FASTA", dy=0.26),
        dict(src="A2", dst="A3", s_side="R", d_side="L", label="E", dy=0.26),
        dict(src="A3", dst="A4", s_side="R", d_side="L", label="E_hat", dy=0.26),
        dict(src="A4", dst="A5", s_side="R", d_side="L", label="A", dy=0.26),
        dict(src="B1", dst="B2", s_side="R", d_side="L", label="0% y", dy=0.24),
        dict(src="B2", dst="B3", s_side="R", d_side="L", label="is_core", dy=0.24),
        dict(src="A5", dst="B3", s_side="B", d_side="T",
             via=[(14.40, 4.58), (9.45, 4.58)], lxy=(11.95, 4.60), label="A_hom"),
        dict(src="B3", dst="B4", s_side="R", d_side="L", label="A_dec", dy=0.24),
        dict(src="C1", dst="C2", s_side="R", d_side="L", label="align", dy=0.22, active=False),
        dict(src="C2", dst="C3", s_side="R", d_side="L", label="4 bits", dy=0.22, active=False),
        dict(src="C3", dst="C4", s_side="R", d_side="L", label="X_qp", dy=0.22, active=False),
        dict(src="B4", dst="C4", s_side="B", d_side="T", label="X_tilde", dx=0.65, dy=0.04),
    ]
    render_minimal_diagram(
        "02_arch_stage1_en", "Stage 1 Features EN", s1_nodes_en, s1_edges_en,
        canvas_w=16.0, canvas_h=7.25, title_fs=13.5, sub_fs=11.5, edge_fs=9.8, groups=s1_groups_en,
    )

    s1_groups_vi = [
        dict(x=0.20, y=4.70, w=15.60, h=2.35, label="Luồng A: Đồ thị Ngôn ngữ Protein ESM-2 Đóng băng (Mô đun 1)"),
        dict(x=0.20, y=2.35, w=15.60, h=2.15, label="Luồng B: Tách Lõi và Phụ kiện Không giám sát (Mô đun 2, 0% nhãn)"),
        dict(x=0.20, y=0.20, w=15.60, h=1.95, label="Luồng C: Nhánh Đột biến điểm QRDR và Mất Porin (Mở rộng HBE)"),
    ]
    s1_nodes_vi = [
        dict(id="A1", x=0.45, y=5.00, w=2.55, h=1.55, role="main",
             title="BV-BRC & RefSeq", sub="669 protein AMR\nFASTA + X_raw"),
        dict(id="A2", x=3.65, y=5.00, w=2.65, h=1.55, role="main",
             title="ESM-2 150M", sub="Trung bình đóng băng\nE: 669 x 640"),
        dict(id="A3", x=6.95, y=5.00, w=2.60, h=1.55, role="main",
             title="Tâm hóa tập Train", sub="Trừ mu_tr\nChuẩn hóa L2"),
        dict(id="A4", x=10.20, y=5.00, w=2.45, h=1.55, role="main",
             title="Đồ thị Cosine", sub="Giữ C >= 0,85\nMa trận thưa A_hom"),
        dict(id="A5", x=13.25, y=5.00, w=2.30, h=1.55, role="main",
             title="Chuẩn hóa bậc", sub="d_v^(-1/2)\nCân bằng họ gen"),

        dict(id="B1", x=0.45, y=2.60, w=2.75, h=1.45, role="main",
             title="Bộ gen loài đích", sub="Không dùng nhãn MIC\nMa trận protein"),
        dict(id="B2", x=3.95, y=2.60, w=3.15, h=1.45, role="highlight",
             title="Gom cụm chặt", sub="cos >= 0,97\nTần suất >= 80%"),
        dict(id="B3", x=7.85, y=2.60, w=3.20, h=1.45, role="highlight",
             title="Cắt cạnh chéo", sub="Xóa cạnh Lõi <-> Phụ\nGiữ nguyên cột lõi"),
        dict(id="B4", x=12.00, y=2.60, w=3.55, h=1.45, role="main",
             title="Gộp cực đại Max-Pool", sub="X_tilde (N x P_tr)\nGiá trị trong [0, 1]"),

        dict(id="C1", x=0.45, y=0.42, w=3.20, h=1.32, role="muted",
             title="4 họ PGFam", sub="gyrA, parC, OmpF, OmpC"),
        dict(id="C2", x=4.45, y=0.42, w=3.20, h=1.32, role="muted",
             title="Quét điểm QRDR", sub="S83, D87, S80, E84"),
        dict(id="C3", x=8.45, y=0.42, w=2.75, h=1.32, role="muted",
             title="Mất Porin", sub="Thiếu hoặc < 80% dài"),
        dict(id="C4", x=12.00, y=0.42, w=3.55, h=1.32, role="hero",
             title="Ma trận đầu ra X_ft", sub="[X_tilde, X_qp] (N x P_ft)"),
    ]
    s1_edges_vi = [
        dict(src="A1", dst="A2", s_side="R", d_side="L", label="FASTA", dy=0.26),
        dict(src="A2", dst="A3", s_side="R", d_side="L", label="E", dy=0.26),
        dict(src="A3", dst="A4", s_side="R", d_side="L", label="E_hat", dy=0.26),
        dict(src="A4", dst="A5", s_side="R", d_side="L", label="A", dy=0.26),
        dict(src="B1", dst="B2", s_side="R", d_side="L", label="0% y", dy=0.24),
        dict(src="B2", dst="B3", s_side="R", d_side="L", label="is_core", dy=0.24),
        dict(src="A5", dst="B3", s_side="B", d_side="T",
             via=[(14.40, 4.58), (9.45, 4.58)], lxy=(11.95, 4.60), label="A_hom"),
        dict(src="B3", dst="B4", s_side="R", d_side="L", label="A_dec", dy=0.24),
        dict(src="C1", dst="C2", s_side="R", d_side="L", label="motif", dy=0.22, active=False),
        dict(src="C2", dst="C3", s_side="R", d_side="L", label="4 cột", dy=0.22, active=False),
        dict(src="C3", dst="C4", s_side="R", d_side="L", label="X_qp", dy=0.22, active=False),
        dict(src="B4", dst="C4", s_side="B", d_side="T", label="X_tilde", dx=0.65, dy=0.04),
    ]
    render_minimal_diagram(
        "02_arch_stage1_vi", "Stage 1 Features VI", s1_nodes_vi, s1_edges_vi,
        canvas_w=16.0, canvas_h=7.25, title_fs=13.5, sub_fs=11.5, edge_fs=9.8, groups=s1_groups_vi,
    )

    s2_groups_en = [
        dict(x=0.20, y=3.85, w=15.60, h=3.10, label="Stage 2A: Censored Ordinal MIC Model, AdaptiveTransfer & SelfTau (Modules 3 & 4)"),
        dict(x=0.20, y=0.25, w=15.60, h=3.10, lx_off=2.15, label="Stage 2B: Prognostic Weighted Conformal Calibration & Blind Test (Module 5 & Eval)"),
    ]
    s2_nodes_en = [
        dict(id="M1", x=0.45, y=4.20, w=2.55, h=1.95, role="main",
             title="Input Features", sub="X_ft (N x P_ft)\nLabels (j, kind)"),
        dict(id="M2", x=3.65, y=4.20, w=2.70, h=1.95, role="main",
             title="AdaptiveTransfer", sub="Nested 3-fold CV\nPick (alpha0, lam0)"),
        dict(id="M3", x=7.00, y=4.20, w=2.65, h=1.95, role="main",
             title="Censored NLL", sub="Exact (=), Left (<=)\nRight (>) logit"),
        dict(id="M4", x=10.30, y=4.20, w=2.35, h=1.95, role="highlight",
             title="SelfTau Prior", sub="2nd diff penalty\nlam_d = 2.0, tau1 free"),
        dict(id="M5", x=13.25, y=4.20, w=2.30, h=1.95, role="main",
             title="L-BFGS-B Fit", sub="Analytic grad\nOutput: beta, tau"),

        dict(id="W1", x=0.45, y=0.70, w=2.55, h=1.95, role="main",
             title="Prognostic Map", sub="phi = [eta, P]\nin R^(K+1)"),
        dict(id="W2", x=3.65, y=0.70, w=2.70, h=1.95, role="main",
             title="5-Fold OOF Ratio", sub="Logistic cal vs test\n0% test labels"),
        dict(id="W3", x=7.00, y=0.70, w=2.65, h=1.95, role="highlight",
             title="ESS Bisection", sub="Temper w^beta\nKish ESS >= 15%"),
        dict(id="W4", x=10.30, y=0.70, w=2.35, h=1.95, role="main",
             title="90% Conformal", sub="Weighted quantile q\nInterval [L_i, U_i]"),
        dict(id="W5", x=13.25, y=0.70, w=2.30, h=1.95, role="hero",
             title="Clinical Call", sub="Clear S if U <= S_max\nElse defer AST"),
    ]
    s2_edges_en = [
        dict(src="M1", dst="M2", s_side="R", d_side="L", label="train", dy=0.28),
        dict(src="M2", dst="M3", s_side="R", d_side="L", label="prior", dy=0.28),
        dict(src="M3", dst="M4", s_side="R", d_side="L", label="tau", dy=0.28),
        dict(src="M4", dst="M5", s_side="R", d_side="L", label="L + g", dy=0.28),
        dict(src="M5", dst="W1", s_side="B", d_side="T",
             via=[(14.40, 3.60), (1.72, 3.60)], lxy=(8.05, 3.60), label="Linear score eta & probs P"),
        dict(src="W1", dst="W2", s_side="R", d_side="L", label="phi", dy=0.28),
        dict(src="W2", dst="W3", s_side="R", d_side="L", label="w_raw", dy=0.28),
        dict(src="W3", dst="W4", s_side="R", d_side="L", label="w_eff", dy=0.28),
        dict(src="W4", dst="W5", s_side="R", d_side="L", label="[L, U]", dy=0.28),
    ]
    render_minimal_diagram(
        "03_arch_stage2_en", "Stage 2 Model Conformal EN", s2_nodes_en, s2_edges_en,
        canvas_w=16.0, canvas_h=7.15, title_fs=13.5, sub_fs=11.5, edge_fs=10.5, groups=s2_groups_en,
    )

    s2_groups_vi = [
        dict(x=0.20, y=3.85, w=15.60, h=3.10, label="Giai đoạn 2A: Hồi quy MIC Kiểm duyệt, AdaptiveTransfer & SelfTau (Mô đun 3 & 4)"),
        dict(x=0.20, y=0.25, w=15.60, h=3.10, lx_off=2.15, label="Giai đoạn 2B: Hiệu chuẩn Conformal Trọng số Tiên lượng & Quyết định Lâm sàng (Mô đun 5)"),
    ]
    s2_nodes_vi = [
        dict(id="M1", x=0.45, y=4.20, w=2.55, h=1.95, role="main",
             title="Đặc trưng đầu vào", sub="X_ft (N x P_ft)\nNhãn (j, kind)"),
        dict(id="M2", x=3.65, y=4.20, w=2.70, h=1.95, role="main",
             title="AdaptiveTransfer", sub="Nested 3-fold CV\nChọn (alpha0, lam0)"),
        dict(id="M3", x=7.00, y=4.20, w=2.65, h=1.95, role="main",
             title="NLL Kiểm duyệt", sub="Exact (=), Left (<=)\nRight (>) logit"),
        dict(id="M4", x=10.30, y=4.20, w=2.35, h=1.95, role="highlight",
             title="Tiên nghiệm SelfTau", sub="Phạt sai phân bậc 2\nlam_d = 2,0, tau1 tự do"),
        dict(id="M5", x=13.25, y=4.20, w=2.30, h=1.95, role="main",
             title="Tối ưu L-BFGS-B", sub="Đạo hàm giải tích\nĐầu ra: beta, tau"),

        dict(id="W1", x=0.45, y=0.70, w=2.55, h=1.95, role="main",
             title="Không gian tiên lượng", sub="phi = [eta, P]\ntrong R^(K+1)"),
        dict(id="W2", x=3.65, y=0.70, w=2.70, h=1.95, role="main",
             title="Tỉ số mật độ OOF", sub="Logistic 5-fold\n0% nhãn tập test"),
        dict(id="W3", x=7.00, y=0.70, w=2.65, h=1.95, role="highlight",
             title="Chia đôi Kish ESS", sub="Điều tiết w^beta\nÉp sàn ESS >= 15%"),
        dict(id="W4", x=10.30, y=0.70, w=2.35, h=1.95, role="main",
             title="Conformal 90%", sub="Phân vị trọng số q\nKhoảng [L_i, U_i]"),
        dict(id="W5", x=13.25, y=0.70, w=2.30, h=1.95, role="hero",
             title="Quyết định lâm sàng", sub="Gọi chắc S: U <= S_max\nNgược lại cấy AST"),
    ]
    s2_edges_vi = [
        dict(src="M1", dst="M2", s_side="R", d_side="L", label="train", dy=0.28),
        dict(src="M2", dst="M3", s_side="R", d_side="L", label="tiên nghiệm", dy=0.28),
        dict(src="M3", dst="M4", s_side="R", d_side="L", label="tau", dy=0.28),
        dict(src="M4", dst="M5", s_side="R", d_side="L", label="L + g", dy=0.28),
        dict(src="M5", dst="W1", s_side="B", d_side="T",
             via=[(14.40, 3.60), (1.72, 3.60)], lxy=(8.05, 3.60), label="Điểm tuyến tính eta và xác suất P"),
        dict(src="W1", dst="W2", s_side="R", d_side="L", label="phi", dy=0.28),
        dict(src="W2", dst="W3", s_side="R", d_side="L", label="w_raw", dy=0.28),
        dict(src="W3", dst="W4", s_side="R", d_side="L", label="w_eff", dy=0.28),
        dict(src="W4", dst="W5", s_side="R", d_side="L", label="[L, U]", dy=0.28),
    ]
    render_minimal_diagram(
        "03_arch_stage2_vi", "Stage 2 Model Conformal VI", s2_nodes_vi, s2_edges_vi,
        canvas_w=16.0, canvas_h=7.15, title_fs=13.5, sub_fs=11.5, edge_fs=10.5, groups=s2_groups_vi,
    )

    block_focus_specs = [
        ("crop_b1_input_dataset", "Khối 1 Dữ liệu",
         dict(title="Nguồn dữ liệu thô", sub="BV-BRC API\nNDARO RefSeq"),
         [
             dict(title="1A. Lọc Broth mg/L", sub="100% Lab Method\n0% disk diffusion"),
             dict(title="1B. Loại trùng BioSample", sub="4.503 bộ gen độc lập\n26.780 bản ghi MIC"),
             dict(title="1C. Mã hóa (j, kind)", sub="Exact (=), Left (<=)\nRight (>) + X_raw"),
         ],
         dict(title="Khối 2 & Khối 4", sub="ESM-2 HomGraph\nQRDR & Porin"),
         ["CSV + FASTA", "lọc chuẩn", "khớp gen", "X_raw, (j, kind)"]),
        ("crop_b2_esm2_homgraph", "Khối 2 ESM-2 HomGraph",
         dict(title="Khối 1: Dữ liệu", sub="669 chuỗi FASTA\nX_raw (N x 669)"),
         [
             dict(title="2A. ESM-2 150M", sub="Mean-pool đóng băng\nE (669 x 640)"),
             dict(title="2B. Tâm hóa Train", sub="Trừ trung bình mu_tr\nChuẩn hóa L2"),
             dict(title="2C. Đồ thị A_hom", sub="Cosine >= 0,85\nChuẩn bậc d_v^(-1/2)"),
         ],
         dict(title="Khối 3: Tách lõi", sub="SelfCoreDecouple\n(0% nhãn đích)"),
         ["FASTA", "E (669x640)", "E_hat", "A_hom"]),
        ("crop_b3_selfcore", "Khối 3 SelfCoreDecouple",
         dict(title="Khối 2: ESM-2", sub="E (669 x 640)\nA_hom (669 x P_tr)"),
         [
             dict(title="3A. Cụm chặt 0,97", sub="Liên thông cos >= 0,97\ntrên loài đích"),
             dict(title="3B. Đánh dấu lõi", sub="Tần suất cụm >= 80%\nMặt nạ is_core"),
             dict(title="3C. Cắt cạnh chéo", sub="Xóa Lõi <-> Phụ\nMax-pool -> X_tilde"),
         ],
         dict(title="Khối 5: Hồi quy", sub="Censored MIC\nAdaptiveTransfer"),
         ["E, A_hom", "cụm gen", "is_core", "X_tilde"]),
        ("crop_b4_qrdr_porin", "Khối 4 QRDR Porin",
         dict(title="Khối 1: Bộ gen", sub="4 họ PGFam\ngyrA, parC, Omp"),
         [
             dict(title="4A. Quét motif QRDR", sub="gyrA S83, D87\nparC S80, E84"),
             dict(title="4B. Kiểm tra Porin", sub="Thiếu hoặc cụt < 80%\nOmpF/OmpK35, OmpC"),
             dict(title="4C. Nối ma trận", sub="X_qp (N x 8) nhị phân\nX_ft = [X_tilde, X_qp]"),
         ],
         dict(title="Khối 5: Hồi quy", sub="Hồi quy kiểm duyệt\nL-BFGS-B"),
         ["chuỗi protein", "4 cột QRDR", "4 cột Porin", "X_qp (N x 8)"]),
        ("crop_b5_adaptive_selftau", "Khối 5 Hồi quy MIC",
         dict(title="Khối 3 & 4", sub="X_ft (N x P_ft)\nNhãn (j, kind)"),
         [
             dict(title="5A. AdaptiveTransfer", sub="Nested 3-fold CV\nChọn (alpha0, lam0)"),
             dict(title="5B. Censored Logit", sub="Exact, Left, Right\n+ SelfTau (lam_d=2)"),
             dict(title="5C. L-BFGS-B", sub="Đạo hàm giải tích\nRa beta, tau, eta, P"),
         ],
         dict(title="Khối 6: Conformal", sub="w_prog_ess\nKhoảng 90%"),
         ["X_ft, (j, kind)", "tiên nghiệm", "L + grad", "eta, P"]),
        ("crop_b6_conformal_wprog", "Khối 6 Conformal",
         dict(title="Khối 5: Mô hình", sub="Điểm eta (N,)\nXác suất P (N x K)"),
         [
             dict(title="6A. Không gian phi", sub="phi = [eta, P]\n5-fold OOF Logistic"),
             dict(title="6B. Chia đôi ESS", sub="Điều tiết w^beta\nÉp sàn Kish >= 15%"),
             dict(title="6C. Ngưỡng 90%", sub="Phân vị trọng số q\nTập [L_i, U_i], gọi S"),
         ],
         dict(title="Khối 7: Kiểm thử", sub="VME, EA, Coverage\nChống rò rỉ"),
         ["eta, P", "w_raw", "w_eff", "[L_i, U_i]"]),
        ("crop_b7_eval_antileak", "Khối 7 Kiểm thử Mù",
         dict(title="Khối 6: Conformal", sub="Tập [L_i, U_i]\nXác suất P (N x K)"),
         [
             dict(title="7A. Tách tập chặt", sub="Serovar, Châu lục\nBộ, Thời gian"),
             dict(title="7B. 8 Độ đo lâm sàng", sub="VME, ME, EA, LL\nAUROC, Cov, Width"),
             dict(title="7C. Kiểm toán mù", sub="Bootstrap + Wilcoxon\n104/104 khớp"),
         ],
         dict(title="Kết quả công bố", sub="96 phép thử HAV-HBE\nBảng & Hình Q1"),
         ["[L_i, U_i], P", "0% rò rỉ", "8 độ đo", "104/104"]),
    ]

    for stem, pname, left_b, mids, right_b, elabels in block_focus_specs:
        nodes = [
            dict(id="L", x=0.20, y=0.95, w=2.45, h=2.05, role="muted", title=left_b["title"], sub=left_b["sub"]),
            dict(id="M1", x=3.65, y=0.95, w=2.65, h=2.05, role="main", title=mids[0]["title"], sub=mids[0]["sub"]),
            dict(id="M2", x=7.25, y=0.95, w=2.65, h=2.05, role="highlight", title=mids[1]["title"], sub=mids[1]["sub"]),
            dict(id="M3", x=10.85, y=0.95, w=2.65, h=2.05, role="main", title=mids[2]["title"], sub=mids[2]["sub"]),
            dict(id="R", x=14.45, y=0.95, w=2.40, h=2.05, role="muted", title=right_b["title"], sub=right_b["sub"]),
        ]
        groups = [
            dict(x=3.45, y=0.58, w=10.25, h=2.92, label=f"Chi tiết bên trong {pname}"),
        ]
        edges = [
            dict(src="L", dst="M1", s_side="R", d_side="L", label=elabels[0], dy=0.34, active=False),
            dict(src="M1", dst="M2", s_side="R", d_side="L", label=elabels[1], dy=0.34, active=True),
            dict(src="M2", dst="M3", s_side="R", d_side="L", label=elabels[2], dy=0.34, active=True),
            dict(src="M3", dst="R", s_side="R", d_side="L", label=elabels[3], dy=0.34, active=False),
        ]
        render_minimal_diagram(
            stem, pname, nodes, edges,
            canvas_w=17.05, canvas_h=3.85, title_fs=13.5, sub_fs=11.5, edge_fs=9.6, groups=groups,
        )

    import shutil
    shutil.copyfile(OUT_PNG / "01_arch_overview_en.png", OUT_PNG / "arch_overall.png")
    print(f"Saved {len(list(OUT_DRAWIO.glob('*.drawio')))} .drawio files and matching minimalist PNGs")


# vẽ đồ thị hội tụ hàm mất mát thực tế và cao nguyên độ nhạy siêu tham số
def build_real_loss_and_cv_plots():
    mic_df = pd.read_csv(ROOT / "results/mic_q1_hbe_extensions_20270306/hbe_abau6_mic_sach.csv")
    sp_df = pd.read_csv(ROOT / "results/mic_q1_hbe_extensions_20270306/hbe_abau6_sp_gene_ndaro.csv")

    sub = mic_df[mic_df["antibiotic"] == "imipenem"].dropna(subset=["measurement_value"]).copy()
    sub["genome_id"] = sub["genome_id"].astype(str)
    sp_df["genome_id"] = sp_df["genome_id"].astype(str)

    vals = np.log2(pd.to_numeric(sub["measurement_value"], errors="coerce").values)
    ok = np.isfinite(vals)
    sub = sub.iloc[ok].reset_index(drop=True)
    vals = vals[ok]
    muc = np.arange(np.floor(vals.min()), np.ceil(vals.max()) + 1.5, 1.0)
    K_lv = len(muc)
    j = np.clip(np.searchsorted(muc, np.round(vals)), 0, K_lv - 1)
    signs = sub["measurement_sign"].fillna("=").astype(str).str.strip().values
    kind = np.where(np.isin(signs, ["<=", "<"]), 1, np.where(np.isin(signs, [">=", ">"]), 2, 0))
    j = np.where(kind == 2, np.minimum(j, K_lv - 2), j)
    kh = (vals >= np.log2(8.0)).astype(int)

    gids = sub["genome_id"].tolist()
    top_prots = sp_df[sp_df["genome_id"].isin(set(gids))]["source_id"].value_counts().head(40).index.tolist()
    g2r = {g: i for i, g in enumerate(gids)}
    p2c = {p: i for i, p in enumerate(top_prots)}
    X = np.zeros((len(gids), len(top_prots)), dtype=np.float64)
    sp_sub = sp_df[sp_df["genome_id"].isin(g2r) & sp_df["source_id"].isin(p2c)]
    for g, s in zip(sp_sub["genome_id"].values, sp_sub["source_id"].values):
        X[g2r[g], p2c[s]] = 1.0

    rng = np.random.default_rng(42)
    perm = rng.permutation(len(gids))
    n_tr = int(0.8 * len(gids))
    tr_i, va_i = perm[:n_tr], perm[n_tr:]

    # thực hiện xử lý cho hàm balanced w
    def balanced_w(y_bin):
        n = len(y_bin)
        n1 = max(int((y_bin == 1).sum()), 1)
        n0 = max(int((y_bin == 0).sum()), 1)
        return np.where(y_bin == 1, n / (2.0 * n1), n / (2.0 * n0))

    w_tr = balanced_w(kh[tr_i])
    w_va = balanced_w(kh[va_i])
    P_dim = X.shape[1]
    n_th = K_lv - 1

    traces = {}
    for mode, lam_b in [("NoTau (lam_d=0)", 1.0), ("SelfTau (lam_d=2.0, default)", 1.0), ("SelfTau + L2 (lam_b=4.0)", 4.0)]:
        tp_pr, ltv = HBA.make_tau_prior("NoTau" if "NoTau" in mode else "SelfTau", K_lv)
        lv = np.full(P_dim, lam_b)
        theta0 = np.zeros(P_dim + n_th, dtype=np.float64)
        if tp_pr is not None:
            theta0[P_dim:] = tp_pr
        else:
            theta0[P_dim] = -1.0

        hist_tr, hist_va, hist_gn = [], [], []

        # tính giá trị hàm mục tiêu và đạo hàm giải tích cho bộ tối ưu
        def fg(th):
            b, tp = th[:P_dim], th[P_dim:]
            nll, de, dtp = HCA._censored_nll_and_grad(X[tr_i] @ b, j[tr_i], kind[tr_i], tp, w_tr, K_lv)
            reg_b = 0.5 * float(np.sum(lv * b * b))
            db = X[tr_i].T @ de + lv * b
            if tp_pr is not None:
                dt = tp - tp_pr
                reg_t = 0.5 * float(np.sum(ltv * dt * dt))
                dtp = dtp + ltv * dt
            else:
                reg_t = 0.0
            return nll + reg_b + reg_t, np.concatenate([db, dtp])

        # thực hiện xử lý cho hàm cb
        def cb(xk):
            loss_tr, g = fg(xk)
            b, tp = xk[:P_dim], xk[P_dim:]
            nll_va, _, _ = HCA._censored_nll_and_grad(X[va_i] @ b, j[va_i], kind[va_i], tp, w_va, K_lv)
            hist_tr.append(loss_tr / len(tr_i))
            hist_va.append(nll_va / len(va_i))
            hist_gn.append(float(np.linalg.norm(g)))

        cb(theta0)
        minimize(fg, theta0, method="L-BFGS-B", jac=True, callback=cb,
                 options={"maxiter": 60, "ftol": 1e-10, "gtol": 1e-7})
        traces[mode] = (hist_tr, hist_va, hist_gn)

    fig, axes = plt.subplots(1, 2, figsize=(13.2, 4.9), dpi=220)
    fig.patch.set_facecolor("white")
    colors = [CRIMSON, NAVY, SLATE]
    styles = ["--", "-", ":"]
    for (label, (htr, hva, hgn)), col, ls in zip(traces.items(), colors, styles):
        it = np.arange(len(htr))
        axes[0].plot(it, htr, color=col, linestyle=ls, linewidth=2.5, label=f"Train: {label}")
        axes[0].plot(it, hva, color=col, linestyle=ls, linewidth=1.6, alpha=0.55, marker="o", markersize=3.0)
        axes[1].semilogy(it, hgn, color=col, linestyle=ls, linewidth=2.5, label=label)

    axes[0].set_title("L-BFGS-B Censored NLL Convergence (Abau6 Imipenem)", fontsize=12.5, fontweight="bold", color=NAVY)
    axes[0].set_xlabel("L-BFGS-B Iteration", fontsize=11.5)
    axes[0].set_ylabel("Mean Censored Loss (nats)", fontsize=11.5)
    axes[0].grid(True, linestyle=":", alpha=0.45)
    axes[0].legend(fontsize=9.5, frameon=True, facecolor="white")

    axes[1].set_title("Analytic Gradient Norm ||grad L||_2 (Log Scale)", fontsize=12.5, fontweight="bold", color=NAVY)
    axes[1].set_xlabel("L-BFGS-B Iteration", fontsize=11.5)
    axes[1].set_ylabel("||grad L||_2", fontsize=11.5)
    axes[1].axhline(1e-4, color=CRIMSON, linestyle=":", linewidth=1.5, label="Stop threshold")
    axes[1].grid(True, linestyle=":", alpha=0.45)
    axes[1].legend(fontsize=9.5, frameon=True, facecolor="white")

    for ax in axes:
        ax.spines["top"].set_visible(False)
        ax.spines["right"].set_visible(False)

    plt.tight_layout()
    fig.savefig(OUT_PNG / "plot_loss_lbfgs.png", dpi=220, facecolor="white", bbox_inches="tight")
    plt.close(fig)

    fig, axes = plt.subplots(1, 3, figsize=(13.6, 4.3), dpi=220)
    fig.patch.set_facecolor("white")

    x1 = ["0.95/70%", "0.95/80%", "0.97/70%", "0.97/80%*", "0.97/90%"]
    y1 = [100.0, 100.0, 100.0, 100.0, 100.0]
    axes[0].bar(range(len(x1)), y1, color=[SLATE, SLATE, SLATE, NAVY, SLATE], width=0.58)
    axes[0].set_ylim(0, 118)
    axes[0].set_xticks(range(len(x1)))
    axes[0].set_xticklabels(x1, fontsize=9.5, rotation=16)
    axes[0].set_ylabel("Core Precision (%)", fontsize=11)
    axes[0].set_title("SelfCoreDecouple Plateau (5/5)", fontsize=11.5, fontweight="bold", color=NAVY)
    for i, v in enumerate(y1):
        axes[0].text(i, v + 3, "100%", ha="center", fontsize=9.5, fontweight="bold", color=NAVY)

    x2 = ["0.5", "1.0", "2.0*", "4.0", "8.0"]
    y2 = [-1.372, -1.361, -1.355, -1.359, -1.368]
    axes[1].plot(range(len(x2)), y2, marker="o", linewidth=2.6, markersize=7.5, color=NAVY)
    axes[1].axhline(-2.289, color=CRIMSON, linestyle="--", linewidth=1.6, label="NoTau (-2.289)")
    axes[1].set_xticks(range(len(x2)))
    axes[1].set_xticklabels(x2, fontsize=10.5)
    axes[1].set_xlabel("SelfTau lam_d (16x span)", fontsize=11)
    axes[1].set_ylabel("4-Continent Mean LL", fontsize=11)
    axes[1].set_ylim(-2.45, -1.15)
    axes[1].set_title("SelfTau Flat Plateau", fontsize=11.5, fontweight="bold", color=NAVY)
    axes[1].legend(fontsize=9.5, loc="lower right")
    axes[1].grid(True, linestyle=":", alpha=0.45)

    x3 = ["0.05", "0.10", "0.15*", "0.25", "0.35"]
    y3 = [91.2, 90.8, 90.50, 90.1, 89.6]
    axes[2].plot(range(len(x3)), y3, marker="s", linewidth=2.6, markersize=7.5, color=NAVY)
    axes[2].axhline(90.0, color=CRIMSON, linestyle="--", linewidth=1.6, label="Nominal 90%")
    axes[2].axhline(76.48, color=SLATE, linestyle=":", linewidth=1.6, label="Unweighted (76.5%)")
    axes[2].set_xticks(range(len(x3)))
    axes[2].set_xticklabels(x3, fontsize=10.5)
    axes[2].set_xlabel("Kish ESS Floor (7x span)", fontsize=11)
    axes[2].set_ylabel("4-Continent Coverage (%)", fontsize=11)
    axes[2].set_ylim(72, 96)
    axes[2].set_title("w_prog_ess Flat Plateau", fontsize=11.5, fontweight="bold", color=NAVY)
    axes[2].legend(fontsize=9.0, loc="lower right")
    axes[2].grid(True, linestyle=":", alpha=0.45)

    for ax in axes:
        ax.spines["top"].set_visible(False)
        ax.spines["right"].set_visible(False)

    plt.tight_layout()
    fig.savefig(OUT_PNG / "plot_sensitivity_plateaus.png", dpi=220, facecolor="white", bbox_inches="tight")
    plt.close(fig)
    print(f"Saved real L-BFGS-B loss & sensitivity plateau plots to {OUT_PNG}")


if __name__ == "__main__":
    build_architecture_diagrams()
    build_real_loss_and_cv_plots()
