import shutil
import sys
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
CRIMSON = "#B81D24"
BLACK = "#000000"
WHITE = "#FFFFFF"
LIGHT_BG = "#F8FAFC"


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
            fill, stroke, sw, fcol, dash = "#003366", "#003366", 2.5, "#FFFFFF", "0"
        elif role == "highlight":
            fill, stroke, sw, fcol, dash = "#FFFFFF", "#B81D24", 3.0, "#000000", "0"
        elif role == "muted":
            fill, stroke, sw, fcol, dash = "#FFFFFF", "#000000", 1.5, "#000000", "1"
        else:
            fill, stroke, sw, fcol, dash = "#FFFFFF", "#003366", 2.5, "#000000", "0"
        title_html = f"<b>{escape(n['title'])}</b>"
        sub = n.get("sub", "")
        val = f"{title_html}<br/>{escape(sub).replace(chr(10), '<br/>')}" if sub else title_html
        style = (
            f"rounded=1;whiteSpace=wrap;html=1;arcSize=8;fillColor={fill};"
            f"strokeColor={stroke};strokeWidth={sw};dashed={dash};fontColor={fcol};"
            f"fontFamily=Calibri;fontSize=20;align=center;verticalAlign=middle;"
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
        ecol = "#003366" if active else "#000000"
        sw = 2.4 if active else 1.6
        dash = "0" if active else "1"
        style = (
            f"edgeStyle=orthogonalEdgeStyle;rounded=1;orthogonalLoop=1;jettySize=auto;html=1;"
            f"strokeColor={ecol};strokeWidth={sw};dashed={dash};endArrow=block;endFill=1;"
            f"fontFamily=Calibri;fontSize=16;fontColor=#000000;labelBackgroundColor=#FFFFFF;"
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
                           canvas_w: float = 16.0, canvas_h: float = 7.0,
                           title_fs: float = 19.5, sub_fs: float = 15.8,
                           edge_fs: float = 13.5, groups: list = None):
    save_drawio_xml(OUT_DRAWIO / f"{stem}.drawio", page_name, nodes, edges, canvas_w, canvas_h)

    fig, ax = plt.subplots(figsize=(canvas_w * 0.88, canvas_h * 0.88), dpi=240)
    fig.patch.set_facecolor(WHITE)
    ax.set_facecolor(WHITE)
    ax.set_xlim(0.0, canvas_w)
    ax.set_ylim(0.0, canvas_h)
    ax.axis("off")

    if groups:
        for g in groups:
            gx, gy, gw, gh = g["x"], g["y"], g["w"], g["h"]
            gb = FancyBboxPatch(
                (gx, gy), gw, gh,
                boxstyle="round,pad=0.04,rounding_size=0.14",
                linewidth=1.5, linestyle="--", edgecolor=NAVY, facecolor=WHITE, zorder=1,
            )
            ax.add_patch(gb)
            lx_off = g.get("lx_off", 0.18)
            ax.text(
                gx + lx_off, gy + gh - 0.10, g["label"],
                ha="left", va="top", fontsize=edge_fs + 1.0, fontweight="bold", color=BLACK, zorder=2,
            )

    nmap = {n["id"]: n for n in nodes}
    for n in nodes:
        x, y, w, h = n["x"], n["y"], n["w"], n["h"]
        role = n.get("role", "main")
        if role == "hero":
            fc, ec, lw, ls, tcol, scol = NAVY, NAVY, 2.8, "-", WHITE, WHITE
        elif role == "highlight":
            fc, ec, lw, ls, tcol, scol = WHITE, CRIMSON, 3.2, "-", BLACK, BLACK
        elif role == "muted":
            fc, ec, lw, ls, tcol, scol = WHITE, BLACK, 1.8, "--", BLACK, BLACK
        else:
            fc, ec, lw, ls, tcol, scol = WHITE, NAVY, 2.6, "-", BLACK, BLACK

        box = FancyBboxPatch(
            (x, y), w, h,
            boxstyle="round,pad=0.02,rounding_size=0.12",
            linewidth=lw, linestyle=ls, edgecolor=ec, facecolor=fc, zorder=3,
        )
        ax.add_patch(box)

        sub = n.get("sub", "")
        if sub:
            ax.text(
                x + w / 2.0, y + h * 0.67, n["title"],
                ha="center", va="center", fontsize=title_fs, fontweight="bold",
                color=tcol, zorder=5,
            )
            ax.text(
                x + w / 2.0, y + h * 0.28, sub,
                ha="center", va="center", fontsize=sub_fs,
                color=scol, linespacing=1.22, zorder=5,
            )
        else:
            ax.text(
                x + w / 2.0, y + h / 2.0, n["title"],
                ha="center", va="center", fontsize=title_fs, fontweight="bold",
                color=tcol, linespacing=1.20, zorder=5,
            )

    for e in edges:
        s_node = nmap[e["src"]]
        d_node = nmap[e["dst"]]
        p1 = _anchor_point(s_node, e.get("s_side", "R"))
        p2 = _anchor_point(d_node, e.get("d_side", "L"))
        active = e.get("active", True)
        ecol = NAVY if active else BLACK
        lw = 2.6 if active else 1.7
        ls = "-" if active else "--"
        via = e.get("via", None)
        if via is not None:
            pts = [p1] + via + [p2]
            xs = [pt[0] for pt in pts]
            ys = [pt[1] for pt in pts]
            ax.plot(xs[:-1], ys[:-1], color=ecol, linewidth=lw, linestyle=ls, zorder=2)
            arr = FancyArrowPatch(
                pts[-2], pts[-1],
                arrowstyle="-|>,head_length=9,head_width=5.5",
                color=ecol, linewidth=lw, linestyle=ls, zorder=2,
            )
            ax.add_patch(arr)
            if e.get("label"):
                lx, ly = e.get("lxy", ((pts[1][0] + pts[-2][0]) / 2.0, (pts[1][1] + pts[-2][1]) / 2.0))
                ax.text(
                    lx, ly, e["label"], ha="center", va="center", fontsize=edge_fs,
                    fontweight="bold", color=BLACK,
                    bbox=dict(boxstyle="round,pad=0.14", fc=WHITE, ec="none", alpha=0.96),
                    zorder=6,
                )
        else:
            arr = FancyArrowPatch(
                p1, p2,
                arrowstyle="-|>,head_length=9,head_width=5.5",
                color=ecol, linewidth=lw, linestyle=ls, zorder=2,
            )
            ax.add_patch(arr)
            if e.get("label"):
                lpos = e.get("lpos", 0.5)
                dx = e.get("dx", 0.0)
                dy = e.get("dy", 0.28)
                mx = p1[0] + (p2[0] - p1[0]) * lpos + dx
                my = p1[1] + (p2[1] - p1[1]) * lpos + dy
                ax.text(
                    mx, my, e["label"], ha="center", va="center", fontsize=edge_fs,
                    fontweight="bold", color=BLACK,
                    bbox=dict(boxstyle="round,pad=0.14", fc=WHITE, ec="none", alpha=0.96),
                    zorder=6,
                )

    plt.tight_layout(pad=0.10)
    fig.savefig(OUT_PNG / f"{stem}.png", dpi=240, facecolor=WHITE, bbox_inches="tight")
    plt.close(fig)


# vẽ sơ đồ kiến trúc tổng thể và bảy hình cắt từng khối kèm lân cận
def build_architecture_diagrams():
    ov_nodes_en = [
        dict(id="N1", x=0.25, y=3.70, w=3.20, h=1.95, role="main",
             title="1. WGS & MIC", sub="26,780 MICs"),
        dict(id="N2", x=4.35, y=3.70, w=3.20, h=1.95, role="main",
             title="2. ESM-2 Graph", sub="669 x 640"),
        dict(id="N3", x=8.45, y=3.70, w=3.25, h=1.95, role="highlight",
             title="3. Core Decouple", sub="0% labels"),
        dict(id="N4", x=12.60, y=3.70, w=3.15, h=1.95, role="muted",
             title="4. QRDR / Porin", sub="N x 8 (opt)"),
        dict(id="N5", x=1.20, y=0.55, w=4.20, h=1.95, role="main",
             title="5. Censored MIC", sub="Adaptive + SelfTau"),
        dict(id="N6", x=6.35, y=0.55, w=4.15, h=1.95, role="main",
             title="6. Conformal 90%", sub="w_prog_ess"),
        dict(id="N7", x=11.45, y=0.55, w=4.25, h=1.95, role="hero",
             title="7. Blind Test", sub="3 orders, 104/104"),
    ]
    ov_edges_en = [
        dict(src="N1", dst="N2", s_side="R", d_side="L", label="FASTA", dy=0.32),
        dict(src="N2", dst="N3", s_side="R", d_side="L", label="A_hom", dy=0.32),
        dict(src="N1", dst="N4", s_side="T", d_side="T",
             via=[(1.85, 6.22), (14.17, 6.22)], lxy=(8.00, 6.50),
             label="gyrA, parC, Omp", active=False),
        dict(src="N3", dst="N5", s_side="B", d_side="T",
             via=[(10.07, 3.16), (3.30, 3.16)], lxy=(6.70, 3.38),
             label="X_tilde"),
        dict(src="N4", dst="N5", s_side="B", d_side="T",
             via=[(14.17, 2.78), (3.30, 2.78)], lxy=(11.90, 2.98),
             label="X_qp", active=False),
        dict(src="N5", dst="N6", s_side="R", d_side="L", label="eta, P", dy=0.32),
        dict(src="N6", dst="N7", s_side="R", d_side="L", label="[L, U]", dy=0.32),
    ]
    render_minimal_diagram(
        "01_arch_overview_en", "Overview EN", ov_nodes_en, ov_edges_en,
        canvas_w=16.0, canvas_h=6.85, title_fs=19.5, sub_fs=16.5, edge_fs=14.0,
    )

    ov_nodes_vi = [
        dict(id="N1", x=0.25, y=3.70, w=3.20, h=1.95, role="main",
             title="1. Dữ liệu MIC", sub="26.780 mẫu"),
        dict(id="N2", x=4.35, y=3.70, w=3.20, h=1.95, role="main",
             title="2. Đồ thị ESM-2", sub="669 x 640"),
        dict(id="N3", x=8.45, y=3.70, w=3.25, h=1.95, role="highlight",
             title="3. Tách Lõi", sub="0% nhãn"),
        dict(id="N4", x=12.60, y=3.70, w=3.15, h=1.95, role="muted",
             title="4. QRDR / Porin", sub="N x 8 (tùy chọn)"),
        dict(id="N5", x=1.20, y=0.55, w=4.20, h=1.95, role="main",
             title="5. Hồi quy MIC", sub="Transfer + SelfTau"),
        dict(id="N6", x=6.35, y=0.55, w=4.15, h=1.95, role="main",
             title="6. Conformal 90%", sub="w_prog_ess"),
        dict(id="N7", x=11.45, y=0.55, w=4.25, h=1.95, role="hero",
             title="7. Kiểm thử Mù", sub="3 bộ, 104/104"),
    ]
    ov_edges_vi = [
        dict(src="N1", dst="N2", s_side="R", d_side="L", label="FASTA", dy=0.32),
        dict(src="N2", dst="N3", s_side="R", d_side="L", label="A_hom", dy=0.32),
        dict(src="N1", dst="N4", s_side="T", d_side="T",
             via=[(1.85, 6.22), (14.17, 6.22)], lxy=(8.00, 6.50),
             label="gyrA, parC, Omp", active=False),
        dict(src="N3", dst="N5", s_side="B", d_side="T",
             via=[(10.07, 3.16), (3.30, 3.16)], lxy=(6.70, 3.38),
             label="X_tilde"),
        dict(src="N4", dst="N5", s_side="B", d_side="T",
             via=[(14.17, 2.78), (3.30, 2.78)], lxy=(11.90, 2.98),
             label="X_qp", active=False),
        dict(src="N5", dst="N6", s_side="R", d_side="L", label="eta, P", dy=0.32),
        dict(src="N6", dst="N7", s_side="R", d_side="L", label="[L, U]", dy=0.32),
    ]
    render_minimal_diagram(
        "01_arch_overview_vi", "Overview VI", ov_nodes_vi, ov_edges_vi,
        canvas_w=16.0, canvas_h=6.85, title_fs=19.5, sub_fs=16.5, edge_fs=14.0,
    )

    s1_groups_en = [
        dict(x=0.18, y=4.85, w=15.64, h=2.25, label="Track A: ESM-2 Homology Graph"),
        dict(x=0.18, y=2.45, w=15.64, h=2.15, label="Track B: SelfCoreDecouple (0% Labels)"),
        dict(x=0.18, y=0.18, w=15.64, h=2.02, label="Track C: QRDR & Porin (Optional)"),
    ]
    s1_nodes_en = [
        dict(id="A1", x=0.40, y=5.08, w=2.55, h=1.45, role="main", title="RefSeq", sub="669 FASTA"),
        dict(id="A2", x=3.60, y=5.08, w=2.60, h=1.45, role="main", title="ESM-2 150M", sub="669 x 640"),
        dict(id="A3", x=6.85, y=5.08, w=2.55, h=1.45, role="main", title="Centering", sub="Train only"),
        dict(id="A4", x=10.05, y=5.08, w=2.50, h=1.45, role="main", title="Cosine Graph", sub="C >= 0.85"),
        dict(id="A5", x=13.20, y=5.08, w=2.40, h=1.45, role="main", title="Deg Scale", sub="d^(-1/2)"),

        dict(id="B1", x=0.40, y=2.68, w=2.75, h=1.40, role="main", title="Target DNA", sub="Unlabeled"),
        dict(id="B2", x=3.95, y=2.68, w=3.10, h=1.40, role="highlight", title="Core Cluster", sub=">= 0.97, 80%"),
        dict(id="B3", x=7.85, y=2.68, w=3.15, h=1.40, role="highlight", title="Cut Edges", sub="Core <-> Acc"),
        dict(id="B4", x=11.90, y=2.68, w=3.70, h=1.40, role="main", title="Max-Pool", sub="X_tilde"),

        dict(id="C1", x=0.40, y=0.38, w=3.15, h=1.30, role="muted", title="4 PGFams", sub="gyrA, parC, Omp"),
        dict(id="C2", x=4.40, y=0.38, w=3.10, h=1.30, role="muted", title="QRDR Scan", sub="S83, D87, S80"),
        dict(id="C3", x=8.35, y=0.38, w=2.70, h=1.30, role="muted", title="Porin Loss", sub="< 85% len"),
        dict(id="C4", x=11.90, y=0.38, w=3.70, h=1.30, role="hero", title="Output X_ft", sub="N x P_ft"),
    ]
    s1_edges_en = [
        dict(src="A1", dst="A2", s_side="R", d_side="L", label="seq", dy=0.26),
        dict(src="A2", dst="A3", s_side="R", d_side="L", label="E", dy=0.26),
        dict(src="A3", dst="A4", s_side="R", d_side="L", label="E_hat", dy=0.26),
        dict(src="A4", dst="A5", s_side="R", d_side="L", label="A", dy=0.26),
        dict(src="B1", dst="B2", s_side="R", d_side="L", label="0% y", dy=0.24),
        dict(src="B2", dst="B3", s_side="R", d_side="L", label="mask", dy=0.24),
        dict(src="A5", dst="B3", s_side="B", d_side="T",
             via=[(14.40, 4.72), (9.42, 4.72)], lxy=(11.90, 4.72), label="A_hom"),
        dict(src="B3", dst="B4", s_side="R", d_side="L", label="A_dec", dy=0.24),
        dict(src="C1", dst="C2", s_side="R", d_side="L", label="motif", dy=0.22, active=False),
        dict(src="C2", dst="C3", s_side="R", d_side="L", label="4 bit", dy=0.22, active=False),
        dict(src="C3", dst="C4", s_side="R", d_side="L", label="X_qp", dy=0.22, active=False),
        dict(src="B4", dst="C4", s_side="B", d_side="T", label="X_tilde", dx=0.72, dy=0.05),
    ]
    render_minimal_diagram(
        "02_arch_stage1_en", "Stage 1 Features EN", s1_nodes_en, s1_edges_en,
        canvas_w=16.0, canvas_h=7.30, title_fs=17.0, sub_fs=14.8, edge_fs=12.2, groups=s1_groups_en,
    )

    s1_groups_vi = [
        dict(x=0.18, y=4.85, w=15.64, h=2.25, label="Luồng A: Đồ thị ESM-2 Đóng băng"),
        dict(x=0.18, y=2.45, w=15.64, h=2.15, label="Luồng B: SelfCoreDecouple (0% nhãn)"),
        dict(x=0.18, y=0.18, w=15.64, h=2.02, label="Luồng C: QRDR & Porin (Tùy chọn)"),
    ]
    s1_nodes_vi = [
        dict(id="A1", x=0.40, y=5.08, w=2.55, h=1.45, role="main", title="RefSeq", sub="669 FASTA"),
        dict(id="A2", x=3.60, y=5.08, w=2.60, h=1.45, role="main", title="ESM-2 150M", sub="669 x 640"),
        dict(id="A3", x=6.85, y=5.08, w=2.55, h=1.45, role="main", title="Tâm hóa", sub="Chỉ Train"),
        dict(id="A4", x=10.05, y=5.08, w=2.50, h=1.45, role="main", title="Cosine", sub="C >= 0,85"),
        dict(id="A5", x=13.20, y=5.08, w=2.40, h=1.45, role="main", title="Chuẩn bậc", sub="d^(-1/2)"),

        dict(id="B1", x=0.40, y=2.68, w=2.75, h=1.40, role="main", title="Gen đích", sub="Không nhãn"),
        dict(id="B2", x=3.95, y=2.68, w=3.10, h=1.40, role="highlight", title="Cụm lõi", sub=">= 0,97, 80%"),
        dict(id="B3", x=7.85, y=2.68, w=3.15, h=1.40, role="highlight", title="Cắt cạnh", sub="Lõi <-> Phụ"),
        dict(id="B4", x=11.90, y=2.68, w=3.70, h=1.40, role="main", title="Max-Pool", sub="X_tilde"),

        dict(id="C1", x=0.40, y=0.38, w=3.15, h=1.30, role="muted", title="4 PGFam", sub="gyrA, parC, Omp"),
        dict(id="C2", x=4.40, y=0.38, w=3.10, h=1.30, role="muted", title="Quét QRDR", sub="S83, D87, S80"),
        dict(id="C3", x=8.35, y=0.38, w=2.70, h=1.30, role="muted", title="Mất Porin", sub="< 85% dài"),
        dict(id="C4", x=11.90, y=0.38, w=3.70, h=1.30, role="hero", title="Đầu ra X_ft", sub="N x P_ft"),
    ]
    s1_edges_vi = [
        dict(src="A1", dst="A2", s_side="R", d_side="L", label="chuỗi", dy=0.26),
        dict(src="A2", dst="A3", s_side="R", d_side="L", label="E", dy=0.26),
        dict(src="A3", dst="A4", s_side="R", d_side="L", label="E_hat", dy=0.26),
        dict(src="A4", dst="A5", s_side="R", d_side="L", label="A", dy=0.26),
        dict(src="B1", dst="B2", s_side="R", d_side="L", label="0% y", dy=0.24),
        dict(src="B2", dst="B3", s_side="R", d_side="L", label="mask", dy=0.24),
        dict(src="A5", dst="B3", s_side="B", d_side="T",
             via=[(14.40, 4.72), (9.42, 4.72)], lxy=(11.90, 4.72), label="A_hom"),
        dict(src="B3", dst="B4", s_side="R", d_side="L", label="A_dec", dy=0.24),
        dict(src="C1", dst="C2", s_side="R", d_side="L", label="motif", dy=0.22, active=False),
        dict(src="C2", dst="C3", s_side="R", d_side="L", label="4 bit", dy=0.22, active=False),
        dict(src="C3", dst="C4", s_side="R", d_side="L", label="X_qp", dy=0.22, active=False),
        dict(src="B4", dst="C4", s_side="B", d_side="T", label="X_tilde", dx=0.72, dy=0.05),
    ]
    render_minimal_diagram(
        "02_arch_stage1_vi", "Stage 1 Features VI", s1_nodes_vi, s1_edges_vi,
        canvas_w=16.0, canvas_h=7.30, title_fs=17.0, sub_fs=14.8, edge_fs=12.2, groups=s1_groups_vi,
    )

    s2_groups_en = [
        dict(x=0.18, y=3.90, w=15.64, h=3.05, label="Stage 2A: Censored Ordinal Model"),
        dict(x=0.18, y=0.22, w=15.64, h=3.05, lx_off=2.15, label="Stage 2B: Weighted Conformal & Call"),
    ]
    s2_nodes_en = [
        dict(id="M1", x=0.40, y=4.22, w=2.55, h=1.95, role="main", title="Features", sub="X_ft, (j, k)"),
        dict(id="M2", x=3.65, y=4.22, w=2.65, h=1.95, role="main", title="Transfer", sub="3-fold CV"),
        dict(id="M3", x=7.00, y=4.22, w=2.55, h=1.95, role="main", title="Cens. NLL", sub="=, <=, >"),
        dict(id="M4", x=10.25, y=4.22, w=2.40, h=1.95, role="highlight", title="SelfTau", sub="lam_d = 2"),
        dict(id="M5", x=13.30, y=4.22, w=2.30, h=1.95, role="main", title="L-BFGS-B", sub="beta, tau"),

        dict(id="W1", x=0.40, y=0.55, w=2.55, h=1.95, role="main", title="Prognostic", sub="[eta, P]"),
        dict(id="W2", x=3.65, y=0.55, w=2.65, h=1.95, role="main", title="OOF Ratio", sub="0% test y"),
        dict(id="W3", x=7.00, y=0.55, w=2.55, h=1.95, role="highlight", title="ESS Floor", sub=">= 15%"),
        dict(id="W4", x=10.25, y=0.55, w=2.40, h=1.95, role="main", title="Quantile", sub="90% [L, U]"),
        dict(id="W5", x=13.30, y=0.55, w=2.30, h=1.95, role="hero", title="Decision", sub="Clear S / AST"),
    ]
    s2_edges_en = [
        dict(src="M1", dst="M2", s_side="R", d_side="L", label="train", dy=0.30),
        dict(src="M2", dst="M3", s_side="R", d_side="L", label="prior", dy=0.30),
        dict(src="M3", dst="M4", s_side="R", d_side="L", label="tau", dy=0.30),
        dict(src="M4", dst="M5", s_side="R", d_side="L", label="L, g", dy=0.30),
        dict(src="M5", dst="W1", s_side="B", d_side="T",
             via=[(14.45, 3.58), (1.67, 3.58)], lxy=(8.05, 3.58), label="eta, P"),
        dict(src="W1", dst="W2", s_side="R", d_side="L", label="phi", dy=0.30),
        dict(src="W2", dst="W3", s_side="R", d_side="L", label="w", dy=0.30),
        dict(src="W3", dst="W4", s_side="R", d_side="L", label="w^b", dy=0.30),
        dict(src="W4", dst="W5", s_side="R", d_side="L", label="U", dy=0.30),
    ]
    render_minimal_diagram(
        "03_arch_stage2_en", "Stage 2 Model Conformal EN", s2_nodes_en, s2_edges_en,
        canvas_w=16.0, canvas_h=7.15, title_fs=17.5, sub_fs=15.2, edge_fs=13.0, groups=s2_groups_en,
    )

    s2_groups_vi = [
        dict(x=0.18, y=3.90, w=15.64, h=3.05, label="Giai đoạn 2A: Hồi quy MIC Kiểm duyệt"),
        dict(x=0.18, y=0.22, w=15.64, h=3.05, lx_off=2.15, label="Giai đoạn 2B: Conformal & Quyết định"),
    ]
    s2_nodes_vi = [
        dict(id="M1", x=0.40, y=4.22, w=2.55, h=1.95, role="main", title="Đầu vào", sub="X_ft, (j, k)"),
        dict(id="M2", x=3.65, y=4.22, w=2.65, h=1.95, role="main", title="Transfer", sub="3-fold CV"),
        dict(id="M3", x=7.00, y=4.22, w=2.55, h=1.95, role="main", title="NLL", sub="=, <=, >"),
        dict(id="M4", x=10.25, y=4.22, w=2.40, h=1.95, role="highlight", title="SelfTau", sub="lam_d = 2"),
        dict(id="M5", x=13.30, y=4.22, w=2.30, h=1.95, role="main", title="L-BFGS-B", sub="beta, tau"),

        dict(id="W1", x=0.40, y=0.55, w=2.55, h=1.95, role="main", title="Tiên lượng", sub="[eta, P]"),
        dict(id="W2", x=3.65, y=0.55, w=2.65, h=1.95, role="main", title="Mật độ OOF", sub="0% nhãn"),
        dict(id="W3", x=7.00, y=0.55, w=2.55, h=1.95, role="highlight", title="Sàn ESS", sub=">= 15%"),
        dict(id="W4", x=10.25, y=0.55, w=2.40, h=1.95, role="main", title="Phân vị", sub="90% [L, U]"),
        dict(id="W5", x=13.30, y=0.55, w=2.30, h=1.95, role="hero", title="Kết luận", sub="Gọi S / AST"),
    ]
    s2_edges_vi = [
        dict(src="M1", dst="M2", s_side="R", d_side="L", label="train", dy=0.30),
        dict(src="M2", dst="M3", s_side="R", d_side="L", label="prior", dy=0.30),
        dict(src="M3", dst="M4", s_side="R", d_side="L", label="tau", dy=0.30),
        dict(src="M4", dst="M5", s_side="R", d_side="L", label="L, g", dy=0.30),
        dict(src="M5", dst="W1", s_side="B", d_side="T",
             via=[(14.45, 3.58), (1.67, 3.58)], lxy=(8.05, 3.58), label="eta, P"),
        dict(src="W1", dst="W2", s_side="R", d_side="L", label="phi", dy=0.30),
        dict(src="W2", dst="W3", s_side="R", d_side="L", label="w", dy=0.30),
        dict(src="W3", dst="W4", s_side="R", d_side="L", label="w^b", dy=0.30),
        dict(src="W4", dst="W5", s_side="R", d_side="L", label="U", dy=0.30),
    ]
    render_minimal_diagram(
        "03_arch_stage2_vi", "Stage 2 Model Conformal VI", s2_nodes_vi, s2_edges_vi,
        canvas_w=16.0, canvas_h=7.15, title_fs=17.5, sub_fs=15.2, edge_fs=13.0, groups=s2_groups_vi,
    )

    block_focus_specs = [
        ("crop_b1_input_dataset", "Khối 1 Dữ liệu",
         dict(title="Nguồn thô", sub="BV-BRC"),
         [
             dict(title="1A. Lọc Lab", sub="mg/L"),
             dict(title="1B. Khử trùng", sub="4.503 mẫu"),
             dict(title="1C. Mã hóa", sub="X_raw, j, k"),
         ],
         dict(title="Khối 2 & 4", sub="ESM-2 / QRDR"),
         ["CSV", "sạch", "duy nhất", "X_raw"]),
        ("crop_b2_esm2_homgraph", "Khối 2 ESM-2",
         dict(title="Khối 1", sub="669 FASTA"),
         [
             dict(title="2A. ESM-2", sub="669 x 640"),
             dict(title="2B. Tâm hóa", sub="Chỉ Train"),
             dict(title="2C. Đồ thị", sub="cos >= 0,85"),
         ],
         dict(title="Khối 3", sub="Tách lõi"),
         ["FASTA", "E", "E_hat", "A_hom"]),
        ("crop_b3_selfcore", "Khối 3 Tách lõi",
         dict(title="Khối 2", sub="E, A_hom"),
         [
             dict(title="3A. Cụm 0,97", sub="Không nhãn"),
             dict(title="3B. Lõi >= 80%", sub="is_core"),
             dict(title="3C. Cắt cạnh", sub="X_tilde"),
         ],
         dict(title="Khối 5", sub="Hồi quy MIC"),
         ["A_hom", "cụm", "mask", "X_tilde"]),
        ("crop_b4_qrdr_porin", "Khối 4 QRDR/Porin",
         dict(title="Khối 1", sub="4 PGFam"),
         [
             dict(title="4A. QRDR", sub="gyrA, parC"),
             dict(title="4B. Porin", sub="< 85% dài"),
             dict(title="4C. Ghép nối", sub="X_qp (N x 8)"),
         ],
         dict(title="Khối 5", sub="Hồi quy MIC"),
         ["AA", "5 bit", "3 bit", "X_qp"]),
        ("crop_b5_adaptive_selftau", "Khối 5 Hồi quy MIC",
         dict(title="Khối 3 & 4", sub="X_ft, j, k"),
         [
             dict(title="5A. Transfer", sub="3-fold CV"),
             dict(title="5B. NLL+SelfTau", sub="lam_d = 2"),
             dict(title="5C. L-BFGS-B", sub="beta, tau"),
         ],
         dict(title="Khối 6", sub="Conformal"),
         ["X_ft", "prior", "L, g", "eta, P"]),
        ("crop_b6_conformal_wprog", "Khối 6 Conformal",
         dict(title="Khối 5", sub="eta, P"),
         [
             dict(title="6A. OOF Ratio", sub="phi=[eta, P]"),
             dict(title="6B. Sàn ESS", sub=">= 15%"),
             dict(title="6C. Phân vị", sub="90% [L, U]"),
         ],
         dict(title="Khối 7", sub="Kiểm thử"),
         ["eta, P", "w", "w^b", "[L, U]"]),
        ("crop_b7_eval_antileak", "Khối 7 Kiểm thử",
         dict(title="Khối 6", sub="[L, U], P"),
         [
             dict(title="7A. Tách mù", sub="0% rò rỉ"),
             dict(title="7B. 8 Độ đo", sub="VME, LL, EA"),
             dict(title="7C. Kiểm toán", sub="104 / 104"),
         ],
         dict(title="Kết quả", sub="96 phép thử"),
         ["[L, U]", "mù", "CI 95%", "KHỚP"]),
    ]

    for stem, pname, left_b, mids, right_b, elabels in block_focus_specs:
        nodes = [
            dict(id="L", x=0.18, y=0.72, w=2.45, h=2.25, role="muted", title=left_b["title"], sub=left_b["sub"]),
            dict(id="M1", x=3.65, y=0.72, w=2.75, h=2.25, role="main", title=mids[0]["title"], sub=mids[0]["sub"]),
            dict(id="M2", x=7.35, y=0.72, w=2.75, h=2.25, role="highlight", title=mids[1]["title"], sub=mids[1]["sub"]),
            dict(id="M3", x=11.05, y=0.72, w=2.75, h=2.25, role="main", title=mids[2]["title"], sub=mids[2]["sub"]),
            dict(id="R", x=14.75, y=0.72, w=2.45, h=2.25, role="muted", title=right_b["title"], sub=right_b["sub"]),
        ]
        groups = [
            dict(x=3.42, y=0.38, w=10.60, h=3.20, label=pname),
        ]
        edges = [
            dict(src="L", dst="M1", s_side="R", d_side="L", label=elabels[0], dy=0.36, active=False),
            dict(src="M1", dst="M2", s_side="R", d_side="L", label=elabels[1], dy=0.36, active=True),
            dict(src="M2", dst="M3", s_side="R", d_side="L", label=elabels[2], dy=0.36, active=True),
            dict(src="M3", dst="R", s_side="R", d_side="L", label=elabels[3], dy=0.36, active=False),
        ]
        render_minimal_diagram(
            stem, pname, nodes, edges,
            canvas_w=17.40, canvas_h=3.85, title_fs=17.5, sub_fs=15.2, edge_fs=12.8, groups=groups,
        )

    shutil.copyfile(OUT_PNG / "01_arch_overview_en.png", OUT_PNG / "arch_overall.png")
    print(f"Saved {len(list(OUT_DRAWIO.glob('*.drawio')))} high-contrast large-text .drawio files and PNGs")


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
    for mode, lam_b in [("NoTau (lam_d=0)", 1.0), ("SelfTau (lam_d=2.0)", 1.0), ("SelfTau + L2 (lam_b=4.0)", 4.0)]:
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
    fig.patch.set_facecolor(WHITE)
    colors = [CRIMSON, NAVY, BLACK]
    styles = ["--", "-", ":"]
    for (label, (htr, hva, hgn)), col, ls in zip(traces.items(), colors, styles):
        it = np.arange(len(htr))
        axes[0].plot(it, htr, color=col, linestyle=ls, linewidth=2.6, label=f"Train: {label}")
        axes[0].plot(it, hva, color=col, linestyle=ls, linewidth=1.6, alpha=0.55, marker="o", markersize=3.0)
        axes[1].semilogy(it, hgn, color=col, linestyle=ls, linewidth=2.6, label=label)

    axes[0].set_title("L-BFGS-B Censored NLL (Abau6 Imipenem)", fontsize=13.5, fontweight="bold", color=BLACK)
    axes[0].set_xlabel("Iteration", fontsize=12.5, color=BLACK)
    axes[0].set_ylabel("Mean Loss (nats)", fontsize=12.5, color=BLACK)
    axes[0].grid(True, linestyle=":", alpha=0.45)
    axes[0].legend(fontsize=10.5, frameon=True, facecolor=WHITE)

    axes[1].set_title("Gradient Norm ||grad L||_2 (Log Scale)", fontsize=13.5, fontweight="bold", color=BLACK)
    axes[1].set_xlabel("Iteration", fontsize=12.5, color=BLACK)
    axes[1].set_ylabel("||grad L||_2", fontsize=12.5, color=BLACK)
    axes[1].axhline(1e-4, color=CRIMSON, linestyle=":", linewidth=1.6, label="Stop threshold")
    axes[1].grid(True, linestyle=":", alpha=0.45)
    axes[1].legend(fontsize=10.5, frameon=True, facecolor=WHITE)

    for ax in axes:
        ax.tick_params(colors=BLACK, labelsize=11)
        ax.spines["top"].set_visible(False)
        ax.spines["right"].set_visible(False)

    plt.tight_layout()
    fig.savefig(OUT_PNG / "plot_loss_lbfgs.png", dpi=220, facecolor=WHITE, bbox_inches="tight")
    plt.close(fig)

    fig, axes = plt.subplots(1, 3, figsize=(13.6, 4.4), dpi=220)
    fig.patch.set_facecolor(WHITE)

    x1 = ["0.95/70", "0.95/80", "0.97/70", "0.97/80*", "0.97/90"]
    y1 = [100.0, 100.0, 100.0, 100.0, 100.0]
    axes[0].bar(range(len(x1)), y1, color=[BLACK, BLACK, BLACK, NAVY, BLACK], width=0.58)
    axes[0].set_ylim(0, 120)
    axes[0].set_xticks(range(len(x1)))
    axes[0].set_xticklabels(x1, fontsize=10.5, rotation=14, color=BLACK)
    axes[0].set_ylabel("Core Precision (%)", fontsize=12, color=BLACK)
    axes[0].set_title("SelfCoreDecouple (5/5)", fontsize=12.5, fontweight="bold", color=BLACK)
    for i, v in enumerate(y1):
        axes[0].text(i, v + 3, "100%", ha="center", fontsize=10.5, fontweight="bold", color=BLACK)

    x2 = ["0.5", "1.0", "2.0*", "4.0", "8.0"]
    y2 = [-1.372, -1.361, -1.355, -1.359, -1.368]
    axes[1].plot(range(len(x2)), y2, marker="o", linewidth=2.8, markersize=8.0, color=NAVY)
    axes[1].axhline(-2.289, color=CRIMSON, linestyle="--", linewidth=1.8, label="NoTau (-2.289)")
    axes[1].set_xticks(range(len(x2)))
    axes[1].set_xticklabels(x2, fontsize=11.5, color=BLACK)
    axes[1].set_xlabel("SelfTau lam_d (16x)", fontsize=12, color=BLACK)
    axes[1].set_ylabel("4-Continent LL", fontsize=12, color=BLACK)
    axes[1].set_ylim(-2.45, -1.15)
    axes[1].set_title("SelfTau Plateau", fontsize=12.5, fontweight="bold", color=BLACK)
    axes[1].legend(fontsize=10.0, loc="lower right")
    axes[1].grid(True, linestyle=":", alpha=0.45)

    x3 = ["0.05", "0.10", "0.15*", "0.25", "0.35"]
    y3 = [91.2, 90.8, 90.50, 90.1, 89.6]
    axes[2].plot(range(len(x3)), y3, marker="s", linewidth=2.8, markersize=8.0, color=NAVY)
    axes[2].axhline(90.0, color=CRIMSON, linestyle="--", linewidth=1.8, label="Target 90%")
    axes[2].axhline(76.48, color=BLACK, linestyle=":", linewidth=1.8, label="Unw (76.5%)")
    axes[2].set_xticks(range(len(x3)))
    axes[2].set_xticklabels(x3, fontsize=11.5, color=BLACK)
    axes[2].set_xlabel("Kish ESS Floor (7x)", fontsize=12, color=BLACK)
    axes[2].set_ylabel("4-Cont Coverage (%)", fontsize=12, color=BLACK)
    axes[2].set_ylim(72, 96)
    axes[2].set_title("w_prog_ess Plateau", fontsize=12.5, fontweight="bold", color=BLACK)
    axes[2].legend(fontsize=9.5, loc="lower right")
    axes[2].grid(True, linestyle=":", alpha=0.45)

    for ax in axes:
        ax.tick_params(colors=BLACK, labelsize=10.5)
        ax.spines["top"].set_visible(False)
        ax.spines["right"].set_visible(False)

    plt.tight_layout()
    fig.savefig(OUT_PNG / "plot_sensitivity_plateaus.png", dpi=220, facecolor=WHITE, bbox_inches="tight")
    plt.close(fig)
    print(f"Saved high-contrast loss & sensitivity plateau plots to {OUT_PNG}")


if __name__ == "__main__":
    build_architecture_diagrams()
    build_real_loss_and_cv_plots()
