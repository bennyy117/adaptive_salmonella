import sys
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.patches as patches
from matplotlib.patches import FancyBboxPatch, FancyArrowPatch
from scipy.optimize import minimize

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "code/gr1_mic"))
import hau_cross_attn as HCA
import hba_chay as HBA

OUT = ROOT / "submission_final_unimic" / "figures_arch"
OUT.mkdir(parents=True, exist_ok=True)

plt.rcParams["font.family"] = "DejaVu Sans"
NAVY = "#003366"
CRIMSON = "#B81D24"
TEAL = "#007D74"
PURPLE = "#5B3B8C"
AMBER = "#B86B00"
SLATE = "#334155"
LIGHT_BG = "#F8FAFC"
MUTED_FILL = "#EDF2F7"
MUTED_EDGE = "#94A3B8"


# vẽ một khối chức năng trên sơ đồ kiến trúc
def _draw_box(ax, x, y, w, h, title, body, edge, fill, active=True, badge=None):
    alpha = 1.0 if active else 0.35
    lw = 2.6 if active else 1.2
    ec = edge if active else MUTED_EDGE
    fc = fill if active else MUTED_FILL
    box = FancyBboxPatch(
        (x, y), w, h,
        boxstyle="round,pad=0.06,rounding_size=0.14",
        linewidth=lw, edgecolor=ec, facecolor=fc, alpha=alpha, zorder=3,
    )
    ax.add_patch(box)
    if badge:
        bw = min(w * 0.62, 1.85)
        bh = 0.28
        b_patch = FancyBboxPatch(
            (x + 0.08, y + h - bh - 0.06), bw, bh,
            boxstyle="round,pad=0.02,rounding_size=0.08",
            linewidth=0, facecolor=ec, alpha=1.0 if active else 0.45, zorder=4,
        )
        ax.add_patch(b_patch)
        ax.text(
            x + 0.08 + bw / 2, y + h - bh / 2 - 0.06, badge,
            ha="center", va="center", fontsize=8.5, fontweight="bold",
            color="white", alpha=1.0 if active else 0.7, zorder=5, clip_on=True,
        )
    ax.text(
        x + w / 2, y + h - 0.56, title,
        ha="center", va="center", fontsize=10.5, fontweight="bold",
        color=NAVY if active else "#64748B", zorder=5, clip_on=True,
    )
    ax.text(
        x + w / 2, y + (h - 0.72) / 2, body,
        ha="center", va="center", fontsize=8.6,
        color="#1E293B" if active else "#64748B", linespacing=1.32, zorder=5, clip_on=True,
    )


# vẽ mũi tên liên kết có nhãn giữa hai khối kiến trúc
def _draw_arrow(ax, x1, y1, x2, y2, label="", active=True, rad=0.0, lpos=0.5, dy=0.14, dx=0.0):
    col = NAVY if active else "#94A3B8"
    lw = 2.0 if active else 1.1
    arr = FancyArrowPatch(
        (x1, y1), (x2, y2),
        arrowstyle="-|>,head_length=7,head_width=4.5",
        connectionstyle=f"arc3,rad={rad}",
        color=col, linewidth=lw, alpha=1.0 if active else 0.45, zorder=2,
    )
    ax.add_patch(arr)
    if label:
        mx = x1 + (x2 - x1) * lpos + dx
        my = y1 + (y2 - y1) * lpos + dy
        ax.text(
            mx, my, label, ha="center", va="center", fontsize=8.0,
            fontweight="bold" if active else "normal",
            color=CRIMSON if active else "#64748B",
            bbox=dict(boxstyle="round,pad=0.16", fc="white", ec="none", alpha=0.88),
            zorder=6, clip_on=True,
        )


# vẽ sơ đồ kiến trúc tổng thể và bảy hình cắt từng khối kèm lân cận
def build_architecture_diagrams():
    blocks = {
        "B1": dict(
            x=0.4, y=4.75, w=3.2, h=3.15,
            badge="KHỐI 1 • DỮ LIỆU",
            title="Thu thập & Tiền xử lý WGS/MIC",
            body="BV-BRC Broth Dilution (mg/L)\n4.503 BioSample • 26.780 MIC\n5 chi • 3 bộ vi khuẩn\nNDARO RefSeq (669 protein)\nOutput: X_raw (N×669), (j, kind)",
            edge=NAVY, fill="#EFF6FF",
        ),
        "B2": dict(
            x=4.35, y=4.75, w=3.35, h=3.15,
            badge="KHỐI 2 • MÔ-ĐUN 1",
            title="ESM-2 150M HomGraph",
            body="facebook/esm2_t30_150M_UR50D\nNhúng đóng băng E (669×640)\nCosine tâm hóa C ≥ 0,85\nToán tử A_hom (669×P_tr)\nMax-pool chuẩn bậc d_v^(-1/2)",
            edge=TEAL, fill="#F0FDFA",
        ),
        "B3": dict(
            x=8.45, y=4.75, w=3.35, h=3.15,
            badge="KHỐI 3 • MÔ-ĐUN 2",
            title="SelfCoreDecouple (0% nhãn)",
            body="Gom cụm chặt cos ≥ 0,97\nTần suất loài đích ≥ 80%\n→ Đánh dấu is_core (669,)\nCắt cạnh chéo Lõi ↔ Phụ kiện\nChính xác: 225/225 = 100%",
            edge=CRIMSON, fill="#FEF2F2",
        ),
        "B4": dict(
            x=12.5, y=4.75, w=3.1, h=3.15,
            badge="KHỐI 4 • MỞ RỘNG",
            title="QRDR & Porin (HBE)",
            body="4 họ PGFam không giám sát\ngyrA (S83, D87) • parC (S80, E84)\nOmpF/OmpK35 • OmpC/OmpK36\nOutput: X_qp (N×8) nhị phân\nNối tuyến tính vào X_ft",
            edge=AMBER, fill="#FFFBEB",
        ),
        "B5": dict(
            x=0.75, y=0.55, w=4.55, h=3.25,
            badge="KHỐI 5 • MÔ-ĐUN 3 & 4",
            title="Hồi quy MIC Kiểm duyệt + AdaptiveTransfer + SelfTau",
            body="Logit tích lũy 3 loại: Exact (=), Left (≤), Right (>)\nAdaptiveTransfer: Empirical Bayes + Nested 3-fold CV chọn (α0, λ0)\nSelfTau: Phạt giãn cách bậc 2× (λ_δ=2,0, τ_1 tự do)\nTối ưu L-BFGS-B đạo hàm giải tích (<10⁻⁶)\nOutput: η (N,), β (P_ft,), τ (K-1,), P (N×K)",
            edge=PURPLE, fill="#F5F3FF",
        ),
        "B6": dict(
            x=6.15, y=0.55, w=4.35, h=3.25,
            badge="KHỐI 6 • MÔ-ĐUN 5",
            title="Conformal Có Trọng Số (w_prog_ess)",
            body="Không gian tiên lượng φ = [η, P] ∈ R^(K+1)\nƯớc lượng tỉ số mật độ 5-fold OOF Logistic\nChia đôi ép sàn Kish ESS ≥ 15% (w^β, 0% nhãn test)\nNgưỡng phân vị trọng số 1−α = 90%\nOutput: U_i (cận trên), tập [L_i, U_i], gọi chắc S",
            edge=TEAL, fill="#ECFEFF",
        ),
        "B7": dict(
            x=11.35, y=0.55, w=4.25, h=3.25,
            badge="KHỐI 7 • KIỂM ĐỊNH",
            title="Kiểm thử Mù & Chống Data Leakage",
            body="Chia tách chặt: 10 Serovar • 4 Châu lục • 3 Bộ • Thời gian\nĐộ đo: VME, ME, EA (±1), LL, AUROC, F1, Coverage, Width\nĐối chứng Fair ML + Bootstrap CI 95% + Wilcoxon\n10 đợt chốt trước (HAV–HBE: 96 phép thử)\nKiểm toán tự động soat_ban_thao_3.py: 104/104 KHỚP",
            edge=NAVY, fill="#F1F5F9",
        ),
    }

    arrows = [
        ("B1", "B2", (3.6, 6.32), (4.35, 6.32), "FASTA\nX_raw", 0.0, 0.5, 0.28, 0.0),
        ("B2", "B3", (7.7, 6.32), (8.45, 6.32), "E (669×640)\nA_hom", 0.0, 0.5, 0.28, 0.0),
        ("B1", "B4", (2.0, 7.90), (14.05, 7.90), "Chuỗi gyrA, parC, OmpF, OmpC (0% nhãn)", -0.055, 0.5, 0.30, 0.0),
        ("B3", "B5", (10.12, 4.75), (3.0, 3.80), "X_tilde (N×P_ft) đã tách lõi", 0.08, 0.50, 0.14, -0.3),
        ("B4", "B5", (14.05, 4.75), (4.7, 3.80), "X_qp (N×8) tùy chọn", 0.08, 0.55, -0.18, 0.4),
        ("B5", "B6", (5.30, 2.18), (6.15, 2.18), "η (N,)\nP (N×K)", 0.0, 0.5, 0.30, 0.0),
        ("B6", "B7", (10.50, 2.18), (11.35, 2.18), "[L_i, U_i]\nchac_i", 0.0, 0.5, 0.30, 0.0),
    ]

    # vẽ một bản sơ đồ kiến trúc với nhóm khối nổi bật và vùng cắt chỉ định
    def render_canvas(out_path, active_keys=None, xlim=(0.0, 16.0), ylim=(0.15, 8.55), title_text=None, figsize=(15.5, 8.2)):
        fig, ax = plt.subplots(figsize=figsize, dpi=220)
        fig.patch.set_facecolor("white")
        ax.set_facecolor("white")
        ax.set_xlim(*xlim)
        ax.set_ylim(*ylim)
        ax.axis("off")

        for k, b in blocks.items():
            is_act = (active_keys is None) or (k in active_keys)
            _draw_box(ax, b["x"], b["y"], b["w"], b["h"], b["title"], b["body"],
                      b["edge"], b["fill"], active=is_act, badge=b["badge"])
        for u, v, p1, p2, lbl, rad, lpos, dy, dx in arrows:
            is_act = (active_keys is None) or (u in active_keys and v in active_keys)
            _draw_arrow(ax, p1[0], p1[1], p2[0], p2[1], lbl, active=is_act, rad=rad, lpos=lpos, dy=dy, dx=dx)

        if title_text:
            ax.text(
                (xlim[0] + xlim[1]) / 2, ylim[1] - 0.14, title_text,
                ha="center", va="top", fontsize=13.0, fontweight="bold", color=NAVY,
            )
        plt.tight_layout(pad=0.2)
        fig.savefig(out_path, dpi=220, facecolor="white", bbox_inches="tight")
        plt.close(fig)

    render_canvas(
        OUT / "arch_overall.png",
        active_keys=None,
        xlim=(0.05, 15.95), ylim=(0.2, 9.15),
        title_text="KIẾN TRÚC TỔNG THỂ HỆ THỐNG UniMIC-ESM2 (7 KHỐI XỬ LÝ & KÍCH THƯỚC MA TRẬN)",
        figsize=(15.6, 8.6),
    )

    crops = [
        ("crop_b1_input_dataset.png", {"B1", "B2", "B4"}, (0.1, 8.3), (4.4, 8.95),
         "KHỐI 1: THU THẬP, LÀM SẠCH DỮ LIỆU WGS/MIC & CÁC KHỐI LÂN CẬN", (11.0, 5.5)),
        ("crop_b2_esm2_homgraph.png", {"B1", "B2", "B3"}, (0.1, 12.1), (4.4, 8.65),
         "KHỐI 2: MÔ HÌNH NGÔN NGỮ PROTEIN ESM-2 150M & ĐỒ THỊ TƯƠNG ĐỒNG", (13.2, 5.0)),
        ("crop_b3_selfcore.png", {"B2", "B3", "B5"}, (0.4, 12.2), (0.3, 8.65),
         "KHỐI 3: TÁCH LÕI–PHỤ KIỆN TỰ GIÁM SÁT SelfCoreDecouple (0% NHÃN)", (13.0, 7.6)),
        ("crop_b4_qrdr_porin.png", {"B1", "B4", "B5"}, (0.2, 15.9), (0.3, 9.15),
         "KHỐI 4: MÔ-ĐUN MỞ RỘNG ĐỘT BIẾN ĐIỂM QRDR (gyrA/parC) & MẤT PORIN", (14.8, 8.0)),
        ("crop_b5_adaptive_selftau.png", {"B3", "B4", "B5", "B6"}, (0.3, 15.9), (0.25, 8.55),
         "KHỐI 5: HỒI QUY MIC KIỂM DUYỆT + AdaptiveTransfer + SelfTau", (14.8, 7.6)),
        ("crop_b6_conformal_wprog.png", {"B5", "B6", "B7"}, (0.4, 15.9), (0.25, 4.45),
         "KHỐI 6: HIỆU CHUẨN CONFORMAL CÓ TRỌNG SỐ w_prog_ess (Kish ESS ≥ 15%)", (14.6, 4.5)),
        ("crop_b7_eval_antileak.png", {"B6", "B7"}, (5.8, 15.9), (0.25, 4.45),
         "KHỐI 7: KIỂM THỬ MÙ, ĐỘ ĐO LÂM SÀNG & CHỐNG RÒ RỈ DỮ LIỆU", (11.5, 4.6)),
    ]
    for fname, act, xl, yl, ttl, fsz in crops:
        render_canvas(OUT / fname, active_keys=act, xlim=xl, ylim=yl, title_text=ttl, figsize=fsz)
    print(f"Saved overall + {len(crops)} cropped architecture diagrams to {OUT}")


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
    for mode, lam_b in [("NoTau (λ_δ=0)", 1.0), ("SelfTau (λ_δ=2,0 • Mặc định)", 1.0), ("SelfTau + L2 mạnh (λ_β=4,0)", 4.0)]:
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

    fig, axes = plt.subplots(1, 2, figsize=(13.0, 4.8), dpi=220)
    fig.patch.set_facecolor("white")
    colors = {
        "NoTau (λ_δ=0)": CRIMSON,
        "SelfTau (λ_δ=2,0 • Mặc định)": TEAL,
        "SelfTau + L2 mạnh (λ_β=4,0)": NAVY,
    }
    ax1, ax2 = axes
    for mode, (htr, hva, hgn) in traces.items():
        it = np.arange(len(htr))
        c = colors[mode]
        ax1.plot(it, htr, color=c, lw=2.3, label=f"Train: {mode}")
        ax1.plot(it, hva, color=c, lw=1.8, ls="--", alpha=0.85, label=f"Val NLL: {mode}")
        ax2.semilogy(it, hgn, color=c, lw=2.3, label=mode)

    ax1.set_title("Hàm mất mát (Censored NLL + Reg) theo vòng lặp L-BFGS-B", fontsize=11.5, fontweight="bold", color=NAVY)
    ax1.set_xlabel("Vòng lặp tối ưu L-BFGS-B (Iteration)", fontsize=10.5)
    ax1.set_ylabel("Trung bình mất mát / mẫu (nats)", fontsize=10.5)
    ax1.grid(True, alpha=0.28)
    ax1.legend(fontsize=8.2, frameon=True, facecolor="white")

    ax2.set_title("Chuẩn Gradient ||∇L(θ)||₂ (Hội tụ bậc siêu tuyến tính)", fontsize=11.5, fontweight="bold", color=NAVY)
    ax2.set_xlabel("Vòng lặp tối ưu L-BFGS-B (Iteration)", fontsize=10.5)
    ax2.set_ylabel("||∇L(θ)||₂ (thang log)", fontsize=10.5)
    ax2.grid(True, which="both", alpha=0.25)
    ax2.axhline(1e-5, color="#64748B", ls=":", lw=1.2, label="Ngưỡng hội tụ gtol")
    ax2.legend(fontsize=8.6, frameon=True, facecolor="white")

    fig.suptitle("Quá trình huấn luyện thực tế trên A. baumannii Imipenem (dữ liệu HBE thực)", fontsize=12.5, fontweight="bold", color=NAVY, y=1.01)
    plt.tight_layout()
    fig.savefig(OUT / "plot_loss_lbfgs.png", dpi=220, facecolor="white", bbox_inches="tight")
    plt.close(fig)

    s2 = pd.read_csv(ROOT / "results/ban_thao_3_unimic/bang_s2_sens_selftau_cc.csv")
    s3 = pd.read_csv(ROOT / "results/ban_thao_3_unimic/bang_s3_sens_rho_ess.csv")
    fig, axes = plt.subplots(1, 2, figsize=(13.0, 4.6), dpi=220)
    fig.patch.set_facecolor("white")

    ax1 = axes[0]
    x2 = np.arange(len(s2))
    ax1.plot(x2, s2["ll"], marker="o", ms=8, lw=2.5, color=TEAL, label="LL 4 châu lục (SelfTau)")
    ax1.axhline(-2.2818, color=CRIMSON, ls="--", lw=1.8, label="Không có SelfTau (λ_δ=0: −2,282)")
    def_idx2 = int(np.argmin(np.abs(s2["lam_delta"].values - 2.0)))
    ax1.scatter([def_idx2], [s2["ll"].iloc[def_idx2]], s=170, color=AMBER, zorder=6, label="Mặc định khóa trước (λ_δ=2,0)")
    ax1.set_xticks(x2)
    ax1.set_xticklabels([f"{v:g}" for v in s2["lam_delta"]], fontsize=10)
    ax1.set_xlabel("Hệ số phạt khoảng cách ngưỡng λ_δ (dải rộng 16×)", fontsize=10.5)
    ax1.set_ylabel("Trung bình Log-Likelihood 4 châu lục (nats)", fontsize=10.5)
    ax1.set_title("Cao nguyên độ nhạy SelfTau (Bảng S2)", fontsize=11.5, fontweight="bold", color=NAVY)
    ax1.set_ylim(-2.45, -1.15)
    ax1.grid(True, alpha=0.28)
    ax1.legend(fontsize=8.6, loc="lower right")

    ax2 = axes[1]
    x3 = np.arange(len(s3))
    ax2.plot(x3, s3["cc_phu"] * 100, marker="s", ms=8, lw=2.5, color=NAVY, label="Độ phủ Conformal 4 châu lục (%)")
    ax2.axhline(90.0, color=TEAL, ls="--", lw=1.8, label="Mục tiêu Conformal 1−α = 90%")
    ax2.axhline(76.48, color=CRIMSON, ls=":", lw=1.8, label="Không trọng số (76,48%)")
    def_idx3 = int(np.argmin(np.abs(s3["rho_min"].values - 0.15)))
    ax2.scatter([def_idx3], [s3["cc_phu"].iloc[def_idx3] * 100], s=170, color=AMBER, zorder=6, label="Mặc định khóa trước (ρ_min=0,15)")
    ax2.set_xticks(x3)
    ax2.set_xticklabels([f"{v:.2f}" for v in s3["rho_min"]], fontsize=10)
    ax2.set_xlabel("Sàn cỡ mẫu hiệu dụng Kish ρ_min (dải rộng 7×)", fontsize=10.5)
    ax2.set_ylabel("Độ phủ Conformal 2 phía (%)", fontsize=10.5)
    ax2.set_title("Cao nguyên độ nhạy w_prog_ess (Bảng S3)", fontsize=11.5, fontweight="bold", color=NAVY)
    ax2.set_ylim(72, 95)
    ax2.grid(True, alpha=0.28)
    ax2.legend(fontsize=8.4, loc="lower right")

    fig.suptitle("Kiểm chứng siêu tham số nằm trên cao nguyên phẳng (không quá khớp)", fontsize=12.5, fontweight="bold", color=NAVY, y=1.01)
    plt.tight_layout()
    fig.savefig(OUT / "plot_sensitivity_plateaus.png", dpi=220, facecolor="white", bbox_inches="tight")
    plt.close(fig)
    print(f"Saved real L-BFGS-B loss & sensitivity plots to {OUT}")


if __name__ == "__main__":
    build_architecture_diagrams()
    build_real_loss_and_cv_plots()
