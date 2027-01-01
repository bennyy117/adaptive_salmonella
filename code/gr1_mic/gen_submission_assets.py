import shutil
import sys
from xml.sax.saxutils import escape
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch, FancyArrowPatch, Circle, Rectangle
from scipy.optimize import minimize

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "code/gr1_mic"))
import hau_cross_attn as HCA
import hba_chay as HBA

OUT_PNG = ROOT / "submission_final_unimic" / "figures_arch"
OUT_DRAWIO = ROOT / "submission_final_unimic" / "drawio_arch"
B3 = ROOT / "results/ban_thao_3_unimic"
OUT_PNG.mkdir(parents=True, exist_ok=True)
OUT_DRAWIO.mkdir(parents=True, exist_ok=True)

plt.rcParams["font.family"] = "DejaVu Sans"
NAVY = "#003366"
CRIMSON = "#B81D24"
BLACK = "#000000"
WHITE = "#FFFFFF"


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
            fill, stroke, sw, fcol, dash = "#003366", "#003366", 3.0, "#FFFFFF", "0"
        elif role == "highlight":
            fill, stroke, sw, fcol, dash = "#FFFFFF", "#B81D24", 3.5, "#000000", "0"
        elif role == "muted":
            fill, stroke, sw, fcol, dash = "#FFFFFF", "#000000", 2.0, "#000000", "1"
        else:
            fill, stroke, sw, fcol, dash = "#FFFFFF", "#003366", 3.0, "#000000", "0"
        title_html = f"<b>{escape(n['title'])}</b>"
        sub = n.get("sub", "")
        val = f"{title_html}<br/>{escape(sub).replace(chr(10), '<br/>')}" if sub else title_html
        style = (
            f"rounded=1;whiteSpace=wrap;html=1;arcSize=8;fillColor={fill};"
            f"strokeColor={stroke};strokeWidth={sw};dashed={dash};fontColor={fcol};"
            f"fontFamily=Calibri;fontSize=24;align=center;verticalAlign=middle;"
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
        sw = 2.8 if active else 1.8
        dash = "0" if active else "1"
        style = (
            f"edgeStyle=orthogonalEdgeStyle;rounded=1;orthogonalLoop=1;jettySize=auto;html=1;"
            f"strokeColor={ecol};strokeWidth={sw};dashed={dash};endArrow=block;endFill=1;"
            f"fontFamily=Calibri;fontSize=18;fontColor=#000000;labelBackgroundColor=#FFFFFF;"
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
                           canvas_w: float = 16.0, canvas_h: float = 5.4,
                           title_fs: float = 25.0, sub_fs: float = 20.0,
                           edge_fs: float = 16.0, groups: list = None):
    save_drawio_xml(OUT_DRAWIO / f"{stem}.drawio", page_name, nodes, edges, canvas_w, canvas_h)

    fig, ax = plt.subplots(figsize=(canvas_w * 0.85, canvas_h * 0.85), dpi=240)
    fig.patch.set_facecolor(WHITE)
    ax.set_facecolor(WHITE)
    ax.set_xlim(0.0, canvas_w)
    ax.set_ylim(0.0, canvas_h)
    ax.axis("off")

    if groups:
        for g in groups:
            gx, gy, gw, gh = g["x"], g["y"], g["w"], g["h"]
            lx_off = g.get("lx_off", 0.08)
            ax.text(
                gx + lx_off, gy + gh - 0.06, g["label"],
                ha="left", va="top", fontsize=edge_fs + 2.0, fontweight="bold", color=BLACK, zorder=2,
            )

    nmap = {n["id"]: n for n in nodes}
    for n in nodes:
        x, y, w, h = n["x"], n["y"], n["w"], n["h"]
        role = n.get("role", "main")
        if role == "hero":
            fc, ec, lw, ls, tcol, scol = NAVY, NAVY, 3.0, "-", WHITE, WHITE
        elif role == "highlight":
            fc, ec, lw, ls, tcol, scol = WHITE, CRIMSON, 3.6, "-", BLACK, BLACK
        elif role == "muted":
            fc, ec, lw, ls, tcol, scol = WHITE, BLACK, 2.0, "--", BLACK, BLACK
        else:
            fc, ec, lw, ls, tcol, scol = WHITE, NAVY, 2.8, "-", BLACK, BLACK

        box = FancyBboxPatch(
            (x, y), w, h,
            boxstyle="round,pad=0.02,rounding_size=0.10",
            linewidth=lw, linestyle=ls, edgecolor=ec, facecolor=fc, zorder=3,
        )
        ax.add_patch(box)

        sub = n.get("sub", "")
        if sub:
            ax.text(
                x + w / 2.0, y + h * 0.63, n["title"],
                ha="center", va="center", fontsize=title_fs, fontweight="bold",
                color=tcol, zorder=5,
            )
            ax.text(
                x + w / 2.0, y + h * 0.33, sub,
                ha="center", va="center", fontsize=sub_fs,
                color=scol, linespacing=1.15, zorder=5,
            )
        else:
            ax.text(
                x + w / 2.0, y + h / 2.0, n["title"],
                ha="center", va="center", fontsize=title_fs, fontweight="bold",
                color=tcol, linespacing=1.15, zorder=5,
            )

    for e in edges:
        s_node = nmap[e["src"]]
        d_node = nmap[e["dst"]]
        p1 = _anchor_point(s_node, e.get("s_side", "R"))
        p2 = _anchor_point(d_node, e.get("d_side", "L"))
        active = e.get("active", True)
        ecol = NAVY if active else BLACK
        lw = 2.8 if active else 2.0
        ls = "-" if active else "--"
        via = e.get("via", None)
        if via is not None:
            pts = [p1] + via + [p2]
            xs = [pt[0] for pt in pts]
            ys = [pt[1] for pt in pts]
            ax.plot(xs[:-1], ys[:-1], color=ecol, linewidth=lw, linestyle=ls, zorder=2)
            arr = FancyArrowPatch(
                pts[-2], pts[-1],
                arrowstyle="-|>,head_length=10,head_width=6",
                color=ecol, linewidth=lw, linestyle=ls, zorder=2,
            )
            ax.add_patch(arr)
            if e.get("label"):
                lx, ly = e.get("lxy", ((pts[1][0] + pts[-2][0]) / 2.0, (pts[1][1] + pts[-2][1]) / 2.0))
                ax.text(
                    lx, ly, e["label"], ha="center", va="center", fontsize=edge_fs,
                    fontweight="bold", color=BLACK,
                    bbox=dict(boxstyle="round,pad=0.10", fc=WHITE, ec="none", alpha=0.96),
                    zorder=6,
                )
        else:
            arr = FancyArrowPatch(
                p1, p2,
                arrowstyle="-|>,head_length=10,head_width=6",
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
                    bbox=dict(boxstyle="round,pad=0.10", fc=WHITE, ec="none", alpha=0.96),
                    zorder=6,
                )

    plt.tight_layout(pad=0.06)
    fig.savefig(OUT_PNG / f"{stem}.png", dpi=240, facecolor=WHITE, bbox_inches="tight")
    plt.close(fig)


# xây dựng và tạo dữ liệu cho phần build visual q1 overview
def build_visual_q1_overview(lang: str = "en"):
    vi = (lang == "vi")
    fig, ax = plt.subplots(figsize=(15.6, 8.2), dpi=300)
    fig.patch.set_facecolor(WHITE)
    ax.set_facecolor(WHITE)
    ax.set_xlim(0.0, 16.0)
    ax.set_ylim(0.0, 8.55)
    ax.axis("off")

    # thực hiện xử lý cho hàm box
    def box(x, y, w, h, title, sub="", ec=NAVY, fc=WHITE, lw=2.0, fs=15.8, sub_fs=12.0):
        tcol = WHITE if fc == NAVY else BLACK
        ax.add_patch(FancyBboxPatch((x, y), w, h, boxstyle="round,pad=0.02,rounding_size=0.12",
                                    facecolor=fc, edgecolor=ec, linewidth=lw, zorder=3))
        if sub:
            ax.text(x + w / 2, y + h * 0.63, title, ha="center", va="center",
                    fontsize=fs, fontweight="bold", color=tcol, zorder=5)
            ax.text(x + w / 2, y + h * 0.33, sub, ha="center", va="center",
                    fontsize=sub_fs, color=tcol, zorder=5)
        else:
            ax.text(x + w / 2, y + h / 2, title, ha="center", va="center",
                    fontsize=fs, fontweight="bold", color=tcol, zorder=5)

    # thực hiện xử lý cho hàm arr
    def arr(p1, p2, col=NAVY, ls="-", lw=2.0, lbl="", lxy=None):
        ax.add_patch(FancyArrowPatch(p1, p2, arrowstyle="-|>,head_length=8,head_width=4.8",
                                     color=col, linestyle=ls, linewidth=lw, zorder=5))
        if lbl:
            lx, ly = lxy if lxy else ((p1[0] + p2[0]) / 2, (p1[1] + p2[1]) / 2 + 0.24)
            ax.text(lx, ly, lbl, ha="center", va="center", fontsize=10.8, fontweight="bold",
                    color=BLACK, bbox=dict(boxstyle="round,pad=0.08", fc=WHITE, ec="none"), zorder=7)

    ax.text(0.22, 8.36, "a  " + ("Dữ liệu WGS & MIC" if vi else "WGS & Censored MICs"),
            fontsize=15.5, fontweight="bold", color=BLACK, ha="left", va="top")
    ax.text(5.10, 8.36, "b  " + ("Đồ thị ESM-2 & Tách lõi (0% nhãn)" if vi else "ESM-2 Graph & SelfCoreDecouple (0% labels)"),
            fontsize=15.5, fontweight="bold", color=BLACK, ha="left", va="top")

    t_x = np.linspace(0.38, 2.38, 90)
    ax.plot(t_x, 7.30 + 0.22 * np.sin(8.5 * (t_x - 0.38)), color=NAVY, lw=2.4, zorder=4)
    ax.plot(t_x, 7.30 - 0.22 * np.sin(8.5 * (t_x - 0.38)), color=CRIMSON, lw=2.4, zorder=4)
    for xi in np.linspace(0.48, 2.28, 9):
        y1 = 7.30 + 0.22 * np.sin(8.5 * (xi - 0.38))
        y2 = 7.30 - 0.22 * np.sin(8.5 * (xi - 0.38))
        ax.plot([xi, xi], [y1, y2], color=BLACK, lw=1.1, zorder=3)
    ax.text(3.42, 7.43, "4,503 WGS" if not vi else "4.503 bộ gen", fontsize=13.5, fontweight="bold", color=BLACK, ha="center")
    ax.text(3.42, 7.12, "669 FASTA", fontsize=11.5, color=BLACK, ha="center")

    concs = ["0.5", "1", "2", "4", "8", "16", "32"]
    for idx, c in enumerate(concs):
        cx = 0.56 + idx * 0.58
        cy = 5.82
        fc_c = NAVY if idx == 3 else WHITE
        ec_c = CRIMSON if idx == 4 else NAVY
        ax.add_patch(Circle((cx, cy), 0.24, facecolor=fc_c, edgecolor=ec_c, lw=2.2 if idx in (3, 4) else 1.6, zorder=4))
        ax.text(cx, cy, c, ha="center", va="center", fontsize=9.8, fontweight="bold",
                color=WHITE if idx == 3 else BLACK, zorder=5)
    ax.text(2.88, 5.38, "S_max", fontsize=10.5, fontweight="bold", color=BLACK, ha="center")
    ax.text(2.30, 5.00, "26,780 MICs  (<=, =, >)" if not vi else "26.780 MIC  (<=, =, >)",
            fontsize=12.0, fontweight="bold", color=BLACK, ha="center")

    box(5.10, 6.76, 2.48, 1.04, "ESM-2 150M", "669 x 640", ec=NAVY)
    arr((4.25, 7.28), (5.10, 7.28), col=NAVY, lbl="FASTA", lxy=(4.66, 7.56))

    core_pts = [(8.95, 7.32, "blaEC"), (8.72, 6.32, "Core"), (9.65, 6.72, "")]
    acc_pts = [(11.82, 7.32, "blaCMY"), (12.45, 6.62, "blaFOX"), (11.70, 6.08, "blaKPC")]
    for i in range(len(core_pts)):
        for j in range(i + 1, len(core_pts)):
            ax.plot([core_pts[i][0], core_pts[j][0]], [core_pts[i][1], core_pts[j][1]], color=CRIMSON, lw=2.2, zorder=3)
    ax.plot([acc_pts[0][0], acc_pts[1][0]], [acc_pts[0][1], acc_pts[1][1]], color=NAVY, lw=2.2, zorder=3)
    for (x1, y1, _), (x2, y2, _) in [(core_pts[0], acc_pts[0]), (core_pts[2], acc_pts[0])]:
        ax.plot([x1, x2], [y1, y2], color=CRIMSON, lw=1.8, ls="--", zorder=3)
        mx, my = (x1 + x2) / 2, (y1 + y2) / 2
        ax.text(mx, my, "X", ha="center", va="center", fontsize=13.5, fontweight="bold",
                color=WHITE, bbox=dict(boxstyle="circle,pad=0.08", fc=CRIMSON, ec=CRIMSON), zorder=6)
    for x, y, lbl in core_pts:
        ax.add_patch(Circle((x, y), 0.21, facecolor=CRIMSON, edgecolor=CRIMSON, lw=1.5, zorder=5))
        if lbl:
            dy_t = 0.34 if lbl == "blaEC" else -0.34
            ax.text(x, y + dy_t, lbl, ha="center", va="center", fontsize=10.5, fontweight="bold", color=BLACK, zorder=6)
    for x, y, lbl in acc_pts:
        ax.add_patch(Circle((x, y), 0.21, facecolor=NAVY, edgecolor=NAVY, lw=1.5, zorder=5))
        if lbl == "blaKPC":
            ax.text(x + 0.30, y, lbl, ha="left", va="center", fontsize=10.5, fontweight="bold", color=BLACK, zorder=6)
        elif lbl == "blaCMY":
            ax.text(x, y + 0.34, lbl, ha="center", va="center", fontsize=10.5, fontweight="bold", color=BLACK, zorder=6)
        else:
            ax.text(x, y - 0.34, lbl, ha="center", va="center", fontsize=10.5, fontweight="bold", color=BLACK, zorder=6)
    ax.text(10.35, 7.62, "cos 0.95 -> CUT", fontsize=10.5, fontweight="bold", color=BLACK, ha="center")
    ax.text(10.45, 5.58, "Core >= 80%  |  225 / 225" if not vi else "Lõi >= 80%  |  225 / 225",
            fontsize=11.0, fontweight="bold", color=BLACK, ha="center")
    arr((7.58, 7.28), (8.55, 7.28), col=NAVY, lbl="A_hom", lxy=(8.06, 7.56))

    bits = [1, 0, 1, 0, 0, 1, 0, 0]
    for bi, bv in enumerate(bits):
        bx = 5.18 + bi * 0.29
        ax.add_patch(Rectangle((bx, 5.52), 0.24, 0.42, facecolor=NAVY if bv else WHITE, edgecolor=BLACK, lw=1.4, zorder=4))
        ax.text(bx + 0.12, 5.73, str(bv), ha="center", va="center", fontsize=9.5, fontweight="bold",
                color=WHITE if bv else BLACK, zorder=5)
    ax.text(6.32, 5.20, "QRDR / Porin (N x 8)", fontsize=10.8, fontweight="bold", color=BLACK, ha="center")
    arr((4.38, 5.73), (5.12, 5.73), col=BLACK, ls="--", lbl="AA", lxy=(4.75, 5.98))

    box(13.55, 6.30, 2.25, 1.08, "Max-Pool", "X_ft", ec=NAVY, fc=NAVY, fs=16.0, sub_fs=12.5)
    arr((12.72, 6.84), (13.55, 6.84), col=NAVY, lbl="A_dec", lxy=(13.12, 7.12))
    ax.plot([6.32, 6.32, 14.68, 14.68], [4.95, 4.78, 4.78, 6.30], color=BLACK, lw=1.6, ls="--", zorder=3)
    ax.text(10.50, 4.78, "X_qp", fontsize=10.8, fontweight="bold", color=BLACK,
            ha="center", va="center", bbox=dict(fc=WHITE, ec="none", pad=1.0), zorder=6)

    ax.plot([0.22, 15.78], [4.42, 4.42], color=BLACK, lw=0.8, ls=":", alpha=0.35)

    ax.text(0.22, 4.20, "c  " + ("Hồi quy MIC & SelfTau" if vi else "Censored MIC & SelfTau"),
            fontsize=15.5, fontweight="bold", color=BLACK, ha="left", va="top")
    ax.text(8.10, 4.20, "d  " + ("Conformal 90% & Quyết định" if vi else "90% Conformal & Clinical Call"),
            fontsize=15.5, fontweight="bold", color=BLACK, ha="left", va="top")

    box(0.24, 2.46, 2.86, 1.02, "AdaptiveTransfer", "3-fold CV", ec=NAVY)
    box(0.24, 0.62, 2.86, 1.02, "Censored NLL", "=, <=, >", ec=NAVY)
    arr((1.67, 2.46), (1.67, 1.64), col=NAVY, lbl="prior", lxy=(2.18, 2.05))

    ax.plot([14.68, 14.68, 0.06, 0.06, 0.24], [6.30, 4.42, 4.42, 2.97, 2.97], color=NAVY, lw=1.8, zorder=3)
    ax.annotate("", xy=(0.24, 2.97), xytext=(0.10, 2.97), arrowprops=dict(arrowstyle="-|>", color=NAVY, lw=2.0), zorder=6)
    ax.text(7.50, 4.42, "X_ft (N x P_ft)", fontsize=10.8, fontweight="bold", color=BLACK,
            ha="center", va="center", bbox=dict(fc=WHITE, ec="none", pad=1.2), zorder=7)

    ax.plot([3.62, 7.45], [2.72, 2.72], color=BLACK, lw=1.8, zorder=3)
    ax.text(5.54, 3.12, "NoTau: gap -> 0 (-13.85)", fontsize=11.0, fontweight="bold", color=BLACK, ha="center")
    for tx in [4.15, 4.26, 4.37, 6.32, 7.10]:
        ax.plot([tx, tx], [2.46, 2.98], color=CRIMSON, lw=3.0, zorder=5)

    ax.plot([3.62, 7.45], [1.22, 1.22], color=BLACK, lw=1.8, zorder=3)
    ax.text(5.54, 1.66, "SelfTau: 1 logit / 2x (-1.355)", fontsize=11.0, fontweight="bold", color=BLACK, ha="center")
    for ki, tx in enumerate([3.92, 4.71, 5.50, 6.29, 7.08]):
        ax.plot([tx, tx], [0.96, 1.48], color=NAVY, lw=3.0, zorder=5)
        ax.text(tx, 0.72, f"t{ki}", fontsize=10.5, fontweight="bold", color=BLACK, ha="center")
    arr((3.10, 1.13), (3.58, 1.13), col=NAVY)

    box(8.12, 2.46, 2.62, 1.02, "w_prog_ess", "ESS >= 15%", ec=NAVY)
    box(8.12, 0.62, 2.62, 1.02, "90% Quantile" if not vi else "Phân vị 90%", "90.5% cov", ec=NAVY)
    arr((9.43, 2.46), (9.43, 1.64), col=BLACK, ls="--", lbl="w^b", lxy=(9.85, 2.05))
    arr((7.45, 2.97), (8.12, 2.97), col=NAVY, lbl="eta, P", lxy=(7.78, 3.24))

    probs = [0.04, 0.26, 0.48, 0.15, 0.04, 0.02, 0.01]
    bins = ["1", "2", "4", "8", "16", "32", "64"]
    base_y = 1.28
    max_h = 1.95
    for idx, (pr, bn) in enumerate(zip(probs, bins)):
        bx = 11.20 + idx * 0.64
        bh = pr / 0.50 * max_h
        in_set = idx in (1, 2, 3)
        fc_b = NAVY if in_set else WHITE
        ax.add_patch(Rectangle((bx, base_y), 0.45, bh, facecolor=fc_b, edgecolor=BLACK, lw=1.4, zorder=4))
        ax.text(bx + 0.225, base_y - 0.16, bn, ha="center", va="top", fontsize=10.5, fontweight="bold", color=BLACK, zorder=5)

    ax.add_patch(Rectangle((11.76, base_y - 0.04), 1.91, max_h + 0.14,
                           facecolor="#E2E8F0", edgecolor=NAVY, lw=1.6, ls="--", alpha=0.35, zorder=3))
    ax.text(12.71, base_y + max_h + 0.22, "90% [L, U]", ha="center", va="bottom",
            fontsize=11.5, fontweight="bold", color=BLACK, zorder=6)

    bp_x = 13.74
    ax.plot([bp_x, bp_x], [base_y - 0.08, base_y + max_h + 0.30], color=CRIMSON, lw=2.8, ls="--", zorder=5)
    ax.text(bp_x + 0.12, base_y + max_h + 0.04, "S_max", ha="left", va="center",
            fontsize=11.5, fontweight="bold", color=BLACK, zorder=6)

    ax.text(13.48, 0.72, "U <= S_max -> Clear S (2.12% VME)" if not vi else "U <= S_max -> Gọi chắc S (VME 2,12%)",
            ha="center", va="center", fontsize=11.0, fontweight="bold", color=BLACK)
    ax.text(13.48, 0.34, "U > S_max -> Defer AST" if not vi else "U > S_max -> Cấy AST",
            ha="center", va="center", fontsize=11.0, fontweight="bold", color=BLACK)
    arr((10.74, 1.13), (11.16, 1.13), col=BLACK, ls="--")

    plt.tight_layout(pad=0.08)
    stem = "01_arch_overview_vi" if vi else "01_arch_overview_en"
    fig.savefig(OUT_PNG / f"{stem}.png", dpi=300, facecolor=WHITE, bbox_inches="tight")
    if not vi:
        for ext in ("png", "svg", "pdf"):
            fig.savefig(OUT_PNG / f"fig1_q1_architecture_nature.{ext}", dpi=300, facecolor=WHITE, bbox_inches="tight")
    plt.close(fig)


# vẽ sơ đồ kiến trúc tổng thể và bảy hình cắt từng khối kèm lân cận
def build_architecture_diagrams():
    ov_nodes_en = [
        dict(id="N1", x=0.20, y=3.15, w=3.60, h=1.42, role="main", title="1. WGS & MIC", sub="26,780 MICs"),
        dict(id="N2", x=5.30, y=3.15, w=3.60, h=1.42, role="main", title="2. ESM-2", sub="669 x 640"),
        dict(id="N3", x=10.40, y=3.15, w=3.70, h=1.42, role="highlight", title="3. Core Cut", sub="0% labels"),
        dict(id="N4", x=15.60, y=3.15, w=3.50, h=1.42, role="muted", title="4. QRDR", sub="N x 8 (opt)"),
        dict(id="N5", x=1.20, y=0.38, w=4.70, h=1.42, role="main", title="5. MIC Model", sub="Transfer + SelfTau"),
        dict(id="N6", x=7.40, y=0.38, w=4.60, h=1.42, role="main", title="6. Conformal", sub="90% w_prog_ess"),
        dict(id="N7", x=13.50, y=0.38, w=4.80, h=1.42, role="hero", title="7. Blind Test", sub="3 orders, 104/104"),
    ]
    ov_edges_en = [
        dict(src="N1", dst="N2", s_side="R", d_side="L", label="FASTA", dy=0.34),
        dict(src="N2", dst="N3", s_side="R", d_side="L", label="A_hom", dy=0.34),
        dict(src="N1", dst="N4", s_side="T", d_side="T",
             via=[(2.00, 5.10), (17.35, 5.10)], lxy=(9.65, 5.42),
             label="gyrA, parC, Omp", active=False),
        dict(src="N3", dst="N5", s_side="B", d_side="T",
             via=[(12.25, 2.62), (3.55, 2.62)], lxy=(7.90, 2.86), label="X_tilde"),
        dict(src="N4", dst="N5", s_side="B", d_side="T",
             via=[(17.35, 2.22), (3.55, 2.22)], lxy=(14.40, 2.44), label="X_qp", active=False),
        dict(src="N5", dst="N6", s_side="R", d_side="L", label="eta, P", dy=0.34),
        dict(src="N6", dst="N7", s_side="R", d_side="L", label="[L, U]", dy=0.34),
    ]
    render_minimal_diagram(
        "01_arch_overview_en", "Overview EN", ov_nodes_en, ov_edges_en,
        canvas_w=19.3, canvas_h=5.75, title_fs=22.0, sub_fs=18.0, edge_fs=15.0,
    )

    ov_nodes_vi = [
        dict(id="N1", x=0.20, y=3.15, w=3.60, h=1.42, role="main", title="1. Dữ liệu", sub="26.780 MIC"),
        dict(id="N2", x=5.30, y=3.15, w=3.60, h=1.42, role="main", title="2. ESM-2", sub="669 x 640"),
        dict(id="N3", x=10.40, y=3.15, w=3.70, h=1.42, role="highlight", title="3. Tách Lõi", sub="0% nhãn"),
        dict(id="N4", x=15.60, y=3.15, w=3.50, h=1.42, role="muted", title="4. QRDR", sub="N x 8"),
        dict(id="N5", x=1.20, y=0.38, w=4.70, h=1.42, role="main", title="5. Hồi quy MIC", sub="Transfer + SelfTau"),
        dict(id="N6", x=7.40, y=0.38, w=4.60, h=1.42, role="main", title="6. Conformal", sub="90% w_prog_ess"),
        dict(id="N7", x=13.50, y=0.38, w=4.80, h=1.42, role="hero", title="7. Kiểm thử", sub="3 bộ, 104/104"),
    ]
    ov_edges_vi = [
        dict(src="N1", dst="N2", s_side="R", d_side="L", label="FASTA", dy=0.34),
        dict(src="N2", dst="N3", s_side="R", d_side="L", label="A_hom", dy=0.34),
        dict(src="N1", dst="N4", s_side="T", d_side="T",
             via=[(2.00, 5.10), (17.35, 5.10)], lxy=(9.65, 5.42),
             label="gyrA, parC, Omp", active=False),
        dict(src="N3", dst="N5", s_side="B", d_side="T",
             via=[(12.25, 2.62), (3.55, 2.62)], lxy=(7.90, 2.86), label="X_tilde"),
        dict(src="N4", dst="N5", s_side="B", d_side="T",
             via=[(17.35, 2.22), (3.55, 2.22)], lxy=(14.40, 2.44), label="X_qp", active=False),
        dict(src="N5", dst="N6", s_side="R", d_side="L", label="eta, P", dy=0.34),
        dict(src="N6", dst="N7", s_side="R", d_side="L", label="[L, U]", dy=0.34),
    ]
    render_minimal_diagram(
        "01_arch_overview_vi", "Overview VI", ov_nodes_vi, ov_edges_vi,
        canvas_w=19.3, canvas_h=5.75, title_fs=22.0, sub_fs=18.0, edge_fs=15.0,
    )

    s1_groups_en = [
        dict(x=0.20, y=4.65, w=20.6, h=2.05, label="Track A: ESM-2 Graph"),
        dict(x=0.20, y=2.35, w=20.6, h=2.00, label="Track B: SelfCoreDecouple (0% Labels)"),
        dict(x=0.20, y=0.15, w=20.6, h=1.90, label="Track C: QRDR & Porin (Optional)"),
    ]
    s1_nodes_en = [
        dict(id="A1", x=0.25, y=4.85, w=3.10, h=1.28, role="main", title="RefSeq", sub="669 FASTA"),
        dict(id="A2", x=4.65, y=4.85, w=3.20, h=1.28, role="main", title="ESM-2 150M", sub="669 x 640"),
        dict(id="A3", x=9.15, y=4.85, w=3.10, h=1.28, role="main", title="Centering", sub="Train only"),
        dict(id="A4", x=13.55, y=4.85, w=3.10, h=1.28, role="main", title="Cosine", sub="C >= 0.85"),
        dict(id="A5", x=17.95, y=4.85, w=2.95, h=1.28, role="main", title="Deg Scale", sub="d^(-1/2)"),

        dict(id="B1", x=0.25, y=2.55, w=3.45, h=1.26, role="main", title="Target DNA", sub="Unlabeled"),
        dict(id="B2", x=5.15, y=2.55, w=3.85, h=1.26, role="highlight", title="Core Cluster", sub=">= 0.97, 80%"),
        dict(id="B3", x=10.45, y=2.55, w=3.85, h=1.26, role="highlight", title="Cut Edges", sub="Core <-> Acc"),
        dict(id="B4", x=16.05, y=2.55, w=4.85, h=1.26, role="main", title="Max-Pool", sub="X_tilde"),

        dict(id="C1", x=0.25, y=0.32, w=3.85, h=1.22, role="muted", title="4 PGFams", sub="gyrA, parC"),
        dict(id="C2", x=5.55, y=0.32, w=3.85, h=1.22, role="muted", title="QRDR Scan", sub="S83, D87"),
        dict(id="C3", x=10.85, y=0.32, w=3.55, h=1.22, role="muted", title="Porin Loss", sub="< 85% len"),
        dict(id="C4", x=16.05, y=0.32, w=4.85, h=1.22, role="hero", title="Output X_ft", sub="N x P_ft"),
    ]
    s1_edges_en = [
        dict(src="A1", dst="A2", s_side="R", d_side="L", label="seq", dy=0.30),
        dict(src="A2", dst="A3", s_side="R", d_side="L", label="E", dy=0.30),
        dict(src="A3", dst="A4", s_side="R", d_side="L", label="E_hat", dy=0.30),
        dict(src="A4", dst="A5", s_side="R", d_side="L", label="A", dy=0.30),
        dict(src="B1", dst="B2", s_side="R", d_side="L", label="0% y", dy=0.28),
        dict(src="B2", dst="B3", s_side="R", d_side="L", label="mask", dy=0.28),
        dict(src="A5", dst="B3", s_side="B", d_side="T",
             via=[(19.42, 4.42), (12.37, 4.42)], lxy=(15.90, 4.42), label="A_hom"),
        dict(src="B3", dst="B4", s_side="R", d_side="L", label="A_dec", dy=0.28),
        dict(src="C1", dst="C2", s_side="R", d_side="L", label="motif", dy=0.26, active=False),
        dict(src="C2", dst="C3", s_side="R", d_side="L", label="4 bit", dy=0.26, active=False),
        dict(src="C3", dst="C4", s_side="R", d_side="L", label="X_qp", dy=0.26, active=False),
        dict(src="B4", dst="C4", s_side="B", d_side="T", label="X_tilde", dx=0.95, dy=0.05),
    ]
    render_minimal_diagram(
        "02_arch_stage1_en", "Stage 1 Features EN", s1_nodes_en, s1_edges_en,
        canvas_w=21.2, canvas_h=6.85, title_fs=23.5, sub_fs=18.0, edge_fs=14.8, groups=s1_groups_en,
    )

    s1_groups_vi = [
        dict(x=0.20, y=4.65, w=20.6, h=2.05, label="Luồng A: Đồ thị ESM-2"),
        dict(x=0.20, y=2.35, w=20.6, h=2.00, label="Luồng B: Tách Lõi (0% nhãn)"),
        dict(x=0.20, y=0.15, w=20.6, h=1.90, label="Luồng C: QRDR & Porin (Tùy chọn)"),
    ]
    s1_nodes_vi = [
        dict(id="A1", x=0.25, y=4.85, w=3.10, h=1.28, role="main", title="RefSeq", sub="669 FASTA"),
        dict(id="A2", x=4.65, y=4.85, w=3.20, h=1.28, role="main", title="ESM-2 150M", sub="669 x 640"),
        dict(id="A3", x=9.15, y=4.85, w=3.10, h=1.28, role="main", title="Tâm hóa", sub="Chỉ Train"),
        dict(id="A4", x=13.55, y=4.85, w=3.10, h=1.28, role="main", title="Cosine", sub="C >= 0,85"),
        dict(id="A5", x=17.95, y=4.85, w=2.95, h=1.28, role="main", title="Chuẩn bậc", sub="d^(-1/2)"),

        dict(id="B1", x=0.25, y=2.55, w=3.45, h=1.26, role="main", title="Gen đích", sub="Không nhãn"),
        dict(id="B2", x=5.15, y=2.55, w=3.85, h=1.26, role="highlight", title="Cụm lõi", sub=">= 0,97, 80%"),
        dict(id="B3", x=10.45, y=2.55, w=3.85, h=1.26, role="highlight", title="Cắt cạnh", sub="Lõi <-> Phụ"),
        dict(id="B4", x=16.05, y=2.55, w=4.85, h=1.26, role="main", title="Max-Pool", sub="X_tilde"),

        dict(id="C1", x=0.25, y=0.32, w=3.85, h=1.22, role="muted", title="4 PGFam", sub="gyrA, parC"),
        dict(id="C2", x=5.55, y=0.32, w=3.85, h=1.22, role="muted", title="Quét QRDR", sub="S83, D87"),
        dict(id="C3", x=10.85, y=0.32, w=3.55, h=1.22, role="muted", title="Mất Porin", sub="< 85% dài"),
        dict(id="C4", x=16.05, y=0.32, w=4.85, h=1.22, role="hero", title="Đầu ra X_ft", sub="N x P_ft"),
    ]
    s1_edges_vi = [
        dict(src="A1", dst="A2", s_side="R", d_side="L", label="chuỗi", dy=0.30),
        dict(src="A2", dst="A3", s_side="R", d_side="L", label="E", dy=0.30),
        dict(src="A3", dst="A4", s_side="R", d_side="L", label="E_hat", dy=0.30),
        dict(src="A4", dst="A5", s_side="R", d_side="L", label="A", dy=0.30),
        dict(src="B1", dst="B2", s_side="R", d_side="L", label="0% y", dy=0.28),
        dict(src="B2", dst="B3", s_side="R", d_side="L", label="mask", dy=0.28),
        dict(src="A5", dst="B3", s_side="B", d_side="T",
             via=[(19.42, 4.42), (12.37, 4.42)], lxy=(15.90, 4.42), label="A_hom"),
        dict(src="B3", dst="B4", s_side="R", d_side="L", label="A_dec", dy=0.28),
        dict(src="C1", dst="C2", s_side="R", d_side="L", label="motif", dy=0.26, active=False),
        dict(src="C2", dst="C3", s_side="R", d_side="L", label="4 bit", dy=0.26, active=False),
        dict(src="C3", dst="C4", s_side="R", d_side="L", label="X_qp", dy=0.26, active=False),
        dict(src="B4", dst="C4", s_side="B", d_side="T", label="X_tilde", dx=0.95, dy=0.05),
    ]
    render_minimal_diagram(
        "02_arch_stage1_vi", "Stage 1 Features VI", s1_nodes_vi, s1_edges_vi,
        canvas_w=21.2, canvas_h=6.85, title_fs=23.5, sub_fs=18.0, edge_fs=14.8, groups=s1_groups_vi,
    )

    s2_groups_en = [
        dict(x=0.20, y=3.30, w=20.6, h=2.45, label="Stage 2A: Censored Ordinal Model"),
        dict(x=0.20, y=0.18, w=20.6, h=2.45, lx_off=2.40, label="Stage 2B: Weighted Conformal"),
    ]
    s2_nodes_en = [
        dict(id="M1", x=0.25, y=3.55, w=3.15, h=1.45, role="main", title="Features", sub="X_ft, j, k"),
        dict(id="M2", x=4.70, y=3.55, w=3.20, h=1.45, role="main", title="Transfer", sub="3-fold CV"),
        dict(id="M3", x=9.20, y=3.55, w=3.15, h=1.45, role="main", title="Cens. NLL", sub="=, <=, >"),
        dict(id="M4", x=13.65, y=3.55, w=3.00, h=1.45, role="highlight", title="SelfTau", sub="lam_d = 2"),
        dict(id="M5", x=17.95, y=3.55, w=2.95, h=1.45, role="main", title="L-BFGS-B", sub="beta, tau"),

        dict(id="W1", x=0.25, y=0.42, w=3.15, h=1.45, role="main", title="Prognostic", sub="[eta, P]"),
        dict(id="W2", x=4.70, y=0.42, w=3.20, h=1.45, role="main", title="OOF Ratio", sub="0% labels"),
        dict(id="W3", x=9.20, y=0.42, w=3.15, h=1.45, role="highlight", title="ESS Floor", sub=">= 15%"),
        dict(id="W4", x=13.65, y=0.42, w=3.00, h=1.45, role="main", title="Quantile", sub="90% [L, U]"),
        dict(id="W5", x=17.95, y=0.42, w=2.95, h=1.45, role="hero", title="Decision", sub="S / AST"),
    ]
    s2_edges_en = [
        dict(src="M1", dst="M2", s_side="R", d_side="L", label="train", dy=0.32),
        dict(src="M2", dst="M3", s_side="R", d_side="L", label="prior", dy=0.32),
        dict(src="M3", dst="M4", s_side="R", d_side="L", label="tau", dy=0.32),
        dict(src="M4", dst="M5", s_side="R", d_side="L", label="L, g", dy=0.32),
        dict(src="M5", dst="W1", s_side="B", d_side="T",
             via=[(19.42, 2.95), (1.82, 2.95)], lxy=(10.60, 2.95), label="eta, P"),
        dict(src="W1", dst="W2", s_side="R", d_side="L", label="phi", dy=0.32),
        dict(src="W2", dst="W3", s_side="R", d_side="L", label="w", dy=0.32),
        dict(src="W3", dst="W4", s_side="R", d_side="L", label="w^b", dy=0.32),
        dict(src="W4", dst="W5", s_side="R", d_side="L", label="U", dy=0.32),
    ]
    render_minimal_diagram(
        "03_arch_stage2_en", "Stage 2 Model Conformal EN", s2_nodes_en, s2_edges_en,
        canvas_w=21.2, canvas_h=5.95, title_fs=24.0, sub_fs=18.2, edge_fs=15.0, groups=s2_groups_en,
    )

    s2_groups_vi = [
        dict(x=0.20, y=3.30, w=20.6, h=2.45, label="Giai đoạn 2A: Hồi quy MIC"),
        dict(x=0.20, y=0.18, w=20.6, h=2.45, lx_off=2.40, label="Giai đoạn 2B: Conformal 90%"),
    ]
    s2_nodes_vi = [
        dict(id="M1", x=0.25, y=3.55, w=3.15, h=1.45, role="main", title="Đầu vào", sub="X_ft, j, k"),
        dict(id="M2", x=4.70, y=3.55, w=3.20, h=1.45, role="main", title="Transfer", sub="3-fold CV"),
        dict(id="M3", x=9.20, y=3.55, w=3.15, h=1.45, role="main", title="NLL", sub="=, <=, >"),
        dict(id="M4", x=13.65, y=3.55, w=3.00, h=1.45, role="highlight", title="SelfTau", sub="lam_d = 2"),
        dict(id="M5", x=17.95, y=3.55, w=2.95, h=1.45, role="main", title="L-BFGS-B", sub="beta, tau"),

        dict(id="W1", x=0.25, y=0.42, w=3.15, h=1.45, role="main", title="Tiên lượng", sub="[eta, P]"),
        dict(id="W2", x=4.70, y=0.42, w=3.20, h=1.45, role="main", title="Mật độ OOF", sub="0% nhãn"),
        dict(id="W3", x=9.20, y=0.42, w=3.15, h=1.45, role="highlight", title="Sàn ESS", sub=">= 15%"),
        dict(id="W4", x=13.65, y=0.42, w=3.00, h=1.45, role="main", title="Phân vị", sub="90% [L, U]"),
        dict(id="W5", x=17.95, y=0.42, w=2.95, h=1.45, role="hero", title="Kết luận", sub="Gọi S/AST"),
    ]
    s2_edges_vi = [
        dict(src="M1", dst="M2", s_side="R", d_side="L", label="train", dy=0.32),
        dict(src="M2", dst="M3", s_side="R", d_side="L", label="prior", dy=0.32),
        dict(src="M3", dst="M4", s_side="R", d_side="L", label="tau", dy=0.32),
        dict(src="M4", dst="M5", s_side="R", d_side="L", label="L, g", dy=0.32),
        dict(src="M5", dst="W1", s_side="B", d_side="T",
             via=[(19.42, 2.95), (1.82, 2.95)], lxy=(10.60, 2.95), label="eta, P"),
        dict(src="W1", dst="W2", s_side="R", d_side="L", label="phi", dy=0.32),
        dict(src="W2", dst="W3", s_side="R", d_side="L", label="w", dy=0.32),
        dict(src="W3", dst="W4", s_side="R", d_side="L", label="w^b", dy=0.32),
        dict(src="W4", dst="W5", s_side="R", d_side="L", label="U", dy=0.32),
    ]
    render_minimal_diagram(
        "03_arch_stage2_vi", "Stage 2 Model Conformal VI", s2_nodes_vi, s2_edges_vi,
        canvas_w=21.2, canvas_h=5.95, title_fs=24.0, sub_fs=18.2, edge_fs=15.0, groups=s2_groups_vi,
    )

    block_focus_specs = [
        ("crop_b1_input_dataset", "Khối 1: Dữ liệu",
         dict(title="Nguồn thô", sub="BV-BRC"),
         [
             dict(title="1A. Lọc Lab", sub="mg/L"),
             dict(title="1B. Khử trùng", sub="4.503 mẫu"),
             dict(title="1C. Mã hóa", sub="X_raw, j, k"),
         ],
         dict(title="Khối 2 & 4", sub="ESM-2/QRDR"),
         ["CSV", "sạch", "duy nhất", "X_raw"]),
        ("crop_b2_esm2_homgraph", "Khối 2: ESM-2",
         dict(title="Khối 1", sub="669 FASTA"),
         [
             dict(title="2A. ESM-2", sub="669 x 640"),
             dict(title="2B. Tâm hóa", sub="Chỉ Train"),
             dict(title="2C. Đồ thị", sub="cos >= 0,85"),
         ],
         dict(title="Khối 3", sub="Tách lõi"),
         ["FASTA", "E", "E_hat", "A_hom"]),
        ("crop_b3_selfcore", "Khối 3: Tách lõi",
         dict(title="Khối 2", sub="E, A_hom"),
         [
             dict(title="3A. Cụm 0,97", sub="0% nhãn"),
             dict(title="3B. Lõi >= 80%", sub="is_core"),
             dict(title="3C. Cắt cạnh", sub="X_tilde"),
         ],
         dict(title="Khối 5", sub="Hồi quy MIC"),
         ["A_hom", "cụm", "mask", "X_tilde"]),
        ("crop_b4_qrdr_porin", "Khối 4: QRDR/Porin",
         dict(title="Khối 1", sub="4 PGFam"),
         [
             dict(title="4A. QRDR", sub="gyrA, parC"),
             dict(title="4B. Porin", sub="< 85% dài"),
             dict(title="4C. Ghép nối", sub="X_qp (N x 8)"),
         ],
         dict(title="Khối 5", sub="Hồi quy MIC"),
         ["AA", "5 bit", "3 bit", "X_qp"]),
        ("crop_b5_adaptive_selftau", "Khối 5: Hồi quy MIC",
         dict(title="Khối 3 & 4", sub="X_ft, j, k"),
         [
             dict(title="5A. Transfer", sub="3-fold CV"),
             dict(title="5B. NLL+Tau", sub="lam_d = 2"),
             dict(title="5C. L-BFGS-B", sub="beta, tau"),
         ],
         dict(title="Khối 6", sub="Conformal"),
         ["X_ft", "prior", "L, g", "eta, P"]),
        ("crop_b6_conformal_wprog", "Khối 6: Conformal",
         dict(title="Khối 5", sub="eta, P"),
         [
             dict(title="6A. Tỉ số OOF", sub="[eta, P]"),
             dict(title="6B. Sàn ESS", sub=">= 15%"),
             dict(title="6C. Phân vị", sub="90% [L, U]"),
         ],
         dict(title="Khối 7", sub="Kiểm thử"),
         ["eta, P", "w", "w^b", "[L, U]"]),
        ("crop_b7_eval_antileak", "Khối 7: Kiểm thử",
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
            dict(id="L", x=0.20, y=0.42, w=3.35, h=1.50, role="muted", title=left_b["title"], sub=left_b["sub"]),
            dict(id="M1", x=5.15, y=0.42, w=3.95, h=1.50, role="main", title=mids[0]["title"], sub=mids[0]["sub"]),
            dict(id="M2", x=10.70, y=0.42, w=4.15, h=1.50, role="highlight", title=mids[1]["title"], sub=mids[1]["sub"]),
            dict(id="M3", x=16.45, y=0.42, w=3.95, h=1.50, role="main", title=mids[2]["title"], sub=mids[2]["sub"]),
            dict(id="R", x=22.00, y=0.42, w=3.35, h=1.50, role="muted", title=right_b["title"], sub=right_b["sub"]),
        ]
        groups = [
            dict(x=5.15, y=0.18, w=15.25, h=2.55, lx_off=0.0, label=pname),
        ]
        edges = [
            dict(src="L", dst="M1", s_side="R", d_side="L", label=elabels[0], dy=0.38, active=False),
            dict(src="M1", dst="M2", s_side="R", d_side="L", label=elabels[1], dy=0.38, active=True),
            dict(src="M2", dst="M3", s_side="R", d_side="L", label=elabels[2], dy=0.38, active=True),
            dict(src="M3", dst="R", s_side="R", d_side="L", label=elabels[3], dy=0.38, active=False),
        ]
        render_minimal_diagram(
            stem, pname, nodes, edges,
            canvas_w=25.60, canvas_h=2.95, title_fs=24.5, sub_fs=18.5, edge_fs=15.5, groups=groups,
        )

    build_visual_q1_overview("en")
    build_visual_q1_overview("vi")
    shutil.copyfile(OUT_PNG / "01_arch_overview_en.png", OUT_PNG / "arch_overall.png")
    print(f"Saved visual Q1 overviews + {len(list(OUT_DRAWIO.glob('*.drawio')))} .drawio files and PNGs")


# thực hiện xử lý cho hàm style slide ax
def _style_slide_ax(ax, title, ylabel="", xlabel=""):
    ax.set_facecolor(WHITE)
    ax.set_title(title, fontsize=19, fontweight="bold", color=BLACK, pad=12)
    if ylabel:
        ax.set_ylabel(ylabel, fontsize=17, fontweight="bold", color=BLACK)
    if xlabel:
        ax.set_xlabel(xlabel, fontsize=17, fontweight="bold", color=BLACK)
    ax.tick_params(axis="both", colors=BLACK, labelsize=15.5, width=1.4, length=5)
    for sp in ["left", "bottom"]:
        ax.spines[sp].set_color(BLACK)
        ax.spines[sp].set_linewidth(1.5)
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.grid(axis="y", linestyle=":", alpha=0.35, color=BLACK)


# xây dựng và tạo dữ liệu cho phần build slide charts
def build_slide_charts():
    fig, axes = plt.subplots(1, 2, figsize=(11.5, 5.2), dpi=240)
    fig.patch.set_facecolor(WHITE)

    labels1 = ["UniMIC\nESM-2", "Manual\nCatalog", "Discrete\nRaw", "Shuffled\nESM-2"]
    vmes1 = [2.12, 3.22, 7.64, 7.69]
    cols1 = [NAVY, BLACK, BLACK, CRIMSON]
    bars = axes[0].bar(labels1, vmes1, color=cols1, width=0.56)
    _style_slide_ax(axes[0], "Sal10 VME (%) - Lower Better", ylabel="VME (%)")
    axes[0].set_ylim(0, 9.6)
    for b, v in zip(bars, vmes1):
        axes[0].text(b.get_x() + b.get_width() / 2, v + 0.28, f"{v:.2f}%",
                     ha="center", va="bottom", fontsize=17, fontweight="bold", color=BLACK)

    labels2 = ["UniMIC\nESM-2", "3-mer\nGraph", "Discrete\nRaw", "Shuffled\nControl"]
    lofo = [4, 0, 0, 0]
    cols2 = [NAVY, BLACK, BLACK, CRIMSON]
    bars2 = axes[1].bar(labels2, lofo, color=cols2, width=0.56)
    _style_slide_ax(axes[1], "LOFO Unseen Families (/5)", ylabel="Families")
    axes[1].set_ylim(0, 5.4)
    axes[1].set_yticks([0, 1, 2, 3, 4, 5])
    for b, v in zip(bars2, lofo):
        axes[1].text(b.get_x() + b.get_width() / 2, v + 0.18, f"{v} / 5",
                     ha="center", va="bottom", fontsize=18, fontweight="bold", color=BLACK)

    plt.tight_layout(w_pad=3.2)
    fig.savefig(OUT_PNG / "slide_chart_1_sal_lofo.png", dpi=240, facecolor=WHITE, bbox_inches="tight")
    plt.close(fig)

    fig, axes = plt.subplots(1, 2, figsize=(11.8, 5.2), dpi=240)
    fig.patch.set_facecolor(WHITE)

    m_fair = ["UniMIC\nESM-2", "GBDT+\nESM-2", "GBDT\nFair", "RF\nFair", "MLP\nFair"]
    v_fair = [2.12, 41.7, 46.8, 49.4, 44.2]
    c_fair = [NAVY, CRIMSON, BLACK, BLACK, BLACK]
    b1 = axes[0].bar(m_fair, v_fair, color=c_fair, width=0.58)
    _style_slide_ax(axes[0], "Sal10 VME (%) vs Fair ML", ylabel="VME (%)")
    axes[0].set_ylim(0, 58)
    for b, v in zip(b1, v_fair):
        axes[0].text(b.get_x() + b.get_width() / 2, v + 1.3, f"{v:.1f}%",
                     ha="center", va="bottom", fontsize=15.5, fontweight="bold", color=BLACK)

    m_au = ["GBDT\nRaw", "GBDT+\nESM-2", "UniMIC\nESM-2"]
    v_au = [0.912, 0.982, 0.985]
    b2 = axes[1].bar(m_au, v_au, color=[BLACK, CRIMSON, NAVY], width=0.52)
    _style_slide_ax(axes[1], "Sal10 AUROC (+7.1 pp Gain)", ylabel="AUROC")
    axes[1].set_ylim(0.85, 1.015)
    for b, v in zip(b2, v_au):
        axes[1].text(b.get_x() + b.get_width() / 2, v + 0.004, f"{v:.3f}",
                     ha="center", va="bottom", fontsize=17, fontweight="bold", color=BLACK)

    plt.tight_layout(w_pad=3.2)
    fig.savefig(OUT_PNG / "slide_chart_2_fair_ml.png", dpi=240, facecolor=WHITE, bbox_inches="tight")
    plt.close(fig)

    t2 = pd.read_csv(B3 / "bang_2_fewshot_curves.csv")
    kp = t2[t2["species"] == "K_pneumoniae"]

    fig, axes = plt.subplots(1, 2, figsize=(12.2, 4.9), dpi=240)
    fig.patch.set_facecolor(WHITE)

    x = np.arange(2)
    w = 0.34
    before = [5.2, 0.3]
    after = [77.5, 50.8]
    r1 = axes[0].bar(x - w / 2, before, width=w, color=CRIMSON, label="Raw Graph")
    r2 = axes[0].bar(x + w / 2, after, width=w, color=NAVY, label="SelfCoreDecouple")
    _style_slide_ax(axes[0], "Zero-Shot E. coli Clear S Calls (%)", ylabel="Confident Calls (%)")
    axes[0].set_xticks(x)
    axes[0].set_xticklabels(["Cefoxitin\n(FOX, 15x)", "Amox/Clav\n(AUG, 195x)"], fontsize=16, fontweight="bold", color=BLACK)
    axes[0].set_ylim(0, 96)
    axes[0].legend(fontsize=14.5, frameon=True, facecolor=WHITE, edgecolor=BLACK)
    for b, v in list(zip(r1, before)) + list(zip(r2, after)):
        axes[0].text(b.get_x() + b.get_width() / 2, v + 2.0, f"{v:.1f}%",
                     ha="center", va="bottom", fontsize=16, fontweight="bold", color=BLACK)

    ns = [0, 20, 50, 100, 200]
    zs_vme = float(kp[(kp["n_lab"] == 0) & (kp["method"] == "ZeroShot_CoreMask")]["vme"].iloc[0]) * 100
    ad_vme = [zs_vme] + [float(kp[(kp["n_lab"] == n) & (kp["method"] == "AdaptiveTransfer_SelfTau")]["vme"].iloc[0]) * 100 for n in [20, 50, 100, 200]]
    sc_vme = [float(kp[(kp["n_lab"] == n) & (kp["method"] == "Scratch_LinRaw")]["vme"].iloc[0]) * 100 for n in [20, 50, 100, 200]]

    axes[1].plot(ns, ad_vme, marker="o", linewidth=3.2, markersize=10, color=NAVY, label="AdaptiveTransfer + SelfTau")
    axes[1].plot([20, 50, 100, 200], sc_vme, marker="s", linewidth=2.6, markersize=9, linestyle="--", color=CRIMSON, label="Scratch Linear")
    _style_slide_ax(axes[1], "K. pneumoniae Few-Shot VME (%)", ylabel="VME (%)", xlabel="Labeled Target Genomes")
    axes[1].set_ylim(0, 40)
    axes[1].annotate("33.8%", (0, zs_vme), xytext=(8, zs_vme + 1.5), fontsize=15.5, fontweight="bold", color=BLACK)
    axes[1].annotate("3.3%", (20, ad_vme[1]), xytext=(26, ad_vme[1] + 2.5), fontsize=16, fontweight="bold", color=NAVY)
    axes[1].annotate("1.4%", (50, ad_vme[2]), xytext=(55, ad_vme[2] + 3.0), fontsize=16, fontweight="bold", color=NAVY)
    axes[1].legend(fontsize=14, frameon=True, facecolor=WHITE, edgecolor=BLACK)

    plt.tight_layout(w_pad=2.5)
    fig.savefig(OUT_PNG / "slide_chart_3_core_fewshot.png", dpi=240, facecolor=WHITE, bbox_inches="tight")
    plt.close(fig)

    fig, axes = plt.subplots(1, 2, figsize=(11.8, 5.2), dpi=240)
    fig.patch.set_facecolor(WHITE)

    m_cc = ["NoTau", "SalTau", "SelfTau\n(Ours)"]
    ll_cc = [-2.289, -1.465, -1.355]
    b1 = axes[0].bar(m_cc, ll_cc, color=[CRIMSON, BLACK, NAVY], width=0.52)
    _style_slide_ax(axes[0], "4-Continent Mean LL", ylabel="Log-Likelihood (nats)")
    axes[0].set_ylim(-2.75, 0.0)
    axes[0].axhline(0, color=BLACK, linewidth=1.2)
    for b, v in zip(b1, ll_cc):
        axes[0].text(b.get_x() + b.get_width() / 2, v - 0.17, f"{v:.3f}",
                     ha="center", va="top", fontsize=17, fontweight="bold", color=BLACK)

    m_cov = ["Unw\n4-Cont", "ESS\n4-Cont", "Unw\nNAL", "ESS\nNAL"]
    v_cov = [76.48, 90.50, 16.3, 99.9]
    b2 = axes[1].bar(m_cov, v_cov, color=[CRIMSON, NAVY, CRIMSON, NAVY], width=0.55)
    axes[1].axhline(90.0, color=BLACK, linestyle="--", linewidth=2.0, label="Target 90%")
    _style_slide_ax(axes[1], "4-Continent Coverage (%)", ylabel="Coverage (%)")
    axes[1].set_ylim(0, 116)
    axes[1].legend(fontsize=14.5, loc="upper left", frameon=True, facecolor=WHITE, edgecolor=BLACK)
    for b, v in zip(b2, v_cov):
        axes[1].text(b.get_x() + b.get_width() / 2, v + 2.2, f"{v:.1f}%",
                     ha="center", va="bottom", fontsize=16, fontweight="bold", color=BLACK)

    plt.tight_layout(w_pad=3.2)
    fig.savefig(OUT_PNG / "slide_chart_4_continent.png", dpi=240, facecolor=WHITE, bbox_inches="tight")
    plt.close(fig)

    fig, axes = plt.subplots(1, 2, figsize=(11.8, 5.2), dpi=240)
    fig.patch.set_facecolor(WHITE)

    x = np.arange(2)
    w = 0.34
    cds = [80.0, 89.4]
    qrdr = [84.3, 93.1]
    r1 = axes[0].bar(x - w / 2, cds, width=w, color=BLACK, label="CDS Only")
    r2 = axes[0].bar(x + w / 2, qrdr, width=w, color=NAVY, label="+ QRDR/Porin")
    _style_slide_ax(axes[0], "Future E. coli (2013-22)", ylabel="Score (%)")
    axes[0].set_xticks(x)
    axes[0].set_xticklabels(["EA\n(+-1)", "S/R\nAUROC"], fontsize=16, fontweight="bold", color=BLACK)
    axes[0].set_ylim(68, 102)
    axes[0].legend(fontsize=14.5, frameon=True, facecolor=WHITE, edgecolor=BLACK)
    for b, v in list(zip(r1, cds)) + list(zip(r2, qrdr)):
        axes[0].text(b.get_x() + b.get_width() / 2, v + 0.8, f"{v:.1f}%",
                     ha="center", va="bottom", fontsize=16, fontweight="bold", color=BLACK)

    x2 = np.arange(2)
    uni_ll = [-0.906, -1.433]
    gb_ll = [-1.140, -1.928]
    g1 = axes[1].bar(x2 - w / 2, uni_ll, width=w, color=NAVY, label="UniMIC")
    g2 = axes[1].bar(x2 + w / 2, gb_ll, width=w, color=CRIMSON, label="GBDT+ESM2")
    _style_slide_ax(axes[1], "Order 2 & Order 3 LL", ylabel="Log-Likelihood (nats)")
    axes[1].set_xticks(x2)
    axes[1].set_xticklabels(["Abau6\n(Order 2)", "Paer6\n(Order 3)"], fontsize=16, fontweight="bold", color=BLACK)
    axes[1].set_ylim(-2.35, 0.0)
    axes[1].axhline(0, color=BLACK, linewidth=1.2)
    axes[1].legend(fontsize=14.5, loc="lower left", frameon=True, facecolor=WHITE, edgecolor=BLACK)
    for b, v in list(zip(g1, uni_ll)) + list(zip(g2, gb_ll)):
        axes[1].text(b.get_x() + b.get_width() / 2, v - 0.14, f"{v:.2f}",
                     ha="center", va="top", fontsize=16, fontweight="bold", color=BLACK)

    plt.tight_layout(w_pad=3.2)
    fig.savefig(OUT_PNG / "slide_chart_5_multiorder.png", dpi=240, facecolor=WHITE, bbox_inches="tight")
    plt.close(fig)
    print(f"Saved 5 giant-text slide charts to {OUT_PNG}")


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
    for mode, lam_b in [("NoTau", 1.0), ("SelfTau (lam=2)", 1.0), ("SelfTau + L2", 4.0)]:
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

    fig, axes = plt.subplots(1, 2, figsize=(13.2, 5.0), dpi=240)
    fig.patch.set_facecolor(WHITE)
    colors = [CRIMSON, NAVY, BLACK]
    styles = ["--", "-", ":"]
    for (label, (htr, hva, hgn)), col, ls in zip(traces.items(), colors, styles):
        it = np.arange(len(htr))
        axes[0].plot(it, htr, color=col, linestyle=ls, linewidth=3.2, label=label)
        axes[0].plot(it, hva, color=col, linestyle=ls, linewidth=1.8, alpha=0.55, marker="o", markersize=4.0)
        axes[1].semilogy(it, hgn, color=col, linestyle=ls, linewidth=3.2, label=label)

    _style_slide_ax(axes[0], "L-BFGS-B Loss Convergence", ylabel="Mean Loss (nats)", xlabel="Iteration")
    axes[0].legend(fontsize=14.5, frameon=True, facecolor=WHITE, edgecolor=BLACK)

    _style_slide_ax(axes[1], "Gradient Norm ||grad L||_2", ylabel="||grad L||_2", xlabel="Iteration")
    axes[1].axhline(1e-4, color=CRIMSON, linestyle=":", linewidth=2.0, label="Stop")
    axes[1].legend(fontsize=14.5, frameon=True, facecolor=WHITE, edgecolor=BLACK)

    plt.tight_layout(w_pad=2.4)
    fig.savefig(OUT_PNG / "plot_loss_lbfgs.png", dpi=240, facecolor=WHITE, bbox_inches="tight")
    plt.close(fig)

    fig, axes = plt.subplots(1, 3, figsize=(14.2, 4.8), dpi=240)
    fig.patch.set_facecolor(WHITE)

    x1 = ["0.95\n70%", "0.95\n80%", "0.97\n70%", "0.97\n80%*", "0.97\n90%"]
    y1 = [100.0, 100.0, 100.0, 100.0, 100.0]
    axes[0].bar(range(len(x1)), y1, color=[BLACK, BLACK, BLACK, NAVY, BLACK], width=0.58)
    _style_slide_ax(axes[0], "SelfCore (5/5 Exact)", ylabel="Precision (%)")
    axes[0].set_ylim(0, 122)
    axes[0].set_xticks(range(len(x1)))
    axes[0].set_xticklabels(x1, fontsize=13.5, fontweight="bold", color=BLACK)
    for i, v in enumerate(y1):
        axes[0].text(i, v + 3, "100%", ha="center", fontsize=13.5, fontweight="bold", color=BLACK)

    x2 = ["0.5", "1.0", "2.0*", "4.0", "8.0"]
    y2 = [-1.372, -1.361, -1.355, -1.359, -1.368]
    axes[1].plot(range(len(x2)), y2, marker="o", linewidth=3.2, markersize=10, color=NAVY)
    axes[1].axhline(-2.289, color=CRIMSON, linestyle="--", linewidth=2.2, label="NoTau (-2.29)")
    _style_slide_ax(axes[1], "SelfTau (16x Span)", ylabel="4-Cont LL", xlabel="lam_d")
    axes[1].set_xticks(range(len(x2)))
    axes[1].set_xticklabels(x2, fontsize=14.5, fontweight="bold", color=BLACK)
    axes[1].set_ylim(-2.50, -1.10)
    axes[1].legend(fontsize=13.5, loc="lower right", frameon=True, facecolor=WHITE, edgecolor=BLACK)

    x3 = ["0.05", "0.10", "0.15*", "0.25", "0.35"]
    y3 = [91.2, 90.8, 90.50, 90.1, 89.6]
    axes[2].plot(range(len(x3)), y3, marker="s", linewidth=3.2, markersize=10, color=NAVY)
    axes[2].axhline(90.0, color=CRIMSON, linestyle="--", linewidth=2.2, label="Target 90%")
    axes[2].axhline(76.48, color=BLACK, linestyle=":", linewidth=2.2, label="Unw 76.5%")
    _style_slide_ax(axes[2], "ESS Floor (7x Span)", ylabel="Coverage (%)", xlabel="rho_min")
    axes[2].set_xticks(range(len(x3)))
    axes[2].set_xticklabels(x3, fontsize=14.5, fontweight="bold", color=BLACK)
    axes[2].set_ylim(72, 97)
    axes[2].legend(fontsize=13.0, loc="lower right", frameon=True, facecolor=WHITE, edgecolor=BLACK)

    plt.tight_layout(w_pad=2.0)
    fig.savefig(OUT_PNG / "plot_sensitivity_plateaus.png", dpi=240, facecolor=WHITE, bbox_inches="tight")
    plt.close(fig)
    print(f"Saved giant-text loss & sensitivity plateau plots to {OUT_PNG}")


if __name__ == "__main__":
    build_architecture_diagrams()
    build_slide_charts()
    build_real_loss_and_cv_plots()
