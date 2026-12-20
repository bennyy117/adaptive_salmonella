"""Hai hinh chinh cua ban thao thu hai (vong cung MIC). Moi hinh kem mot bang so lieu CSV cung ten.

  /c/Users/naryl/anaconda3/python.exe code/gr1_mic/hinh_bai2.py   (can matplotlib, chi co o Anaconda)

Hinh 1  bac thang: ti le ca khang bi goi la chac nhay, theo do pho bien cua khang thuoc.
Hinh 2  danh doi: bo sot so voi ti le dam quyet, bon cach chua.
"""
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt                          # noqa: E402
import numpy as np                                       # noqa: E402
import pandas as pd                                      # noqa: E402

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "code/gr1_mic"))
OUT = ROOT / "results/ban_thao_2_mic"
S1, S2, S3 = "#257de0", "#f47230", "#00b894"
INK, INK2, GRID = "#191919", "#666666", "#e3e3e3"
plt.rcParams.update({"font.family": "Arial", "font.size": 8, "text.color": INK,
                     "axes.labelcolor": INK, "xtick.color": INK2, "ytick.color": INK2,
                     "axes.edgecolor": GRID, "axes.linewidth": 0.6, "svg.fonttype": "none"})
VN = {"amoxicillin/clavulanic acid": "amox clav", "nalidixic acid": "nalidixic",
      "chloramphenicol": "chloramphenicol", "cefoxitin": "cefoxitin", "gentamicin": "gentamicin",
      "sulfisoxazole": "sulfisoxazole"}


def khung(ax, truc="y"):
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)
    ax.spines["left"].set_color(GRID)
    ax.spines["bottom"].set_color(GRID)
    ax.grid(axis=truc, color=GRID, linewidth=0.6, linestyle="-")
    ax.set_axisbelow(True)
    ax.tick_params(length=0)


def do_pho_bien():
    """Ti le bo gen KHANG tren tung thuoc, NHAN DUNG (chan phai "> R/2" la khang; dot HAH, HAM)."""
    import chay_hc as H
    from hah_kha_thi import nhan_khang
    lab, _, X, sv = H.load()
    lab = lab[lab.genome_id.isin(X.index)]
    o = {}
    for ab, (smax, rmin) in H.CLSI.items():
        g = lab[lab.antibiotic == ab].drop_duplicates("genome_id")
        if not len(g):
            continue
        k = np.where(np.isin(g.sign, ["<=", "<"]), 1, np.where(np.isin(g.sign, [">", ">="]), 2, 0))
        o[ab] = float(nhan_khang(g.t.values, k, rmin, "kiem_duyet").mean())
    return pd.Series(o)


def hinh_1():
    # nhan dung: dot HAM chay lai HO (results/mic_nhan_dung_20270222)
    H = pd.read_csv(ROOT / "results/mic_nhan_dung_20270222/ho_theo_thuoc.csv", index_col=0)
    pb = do_pho_bien()
    D = pd.DataFrame({"do_pho_bien": pb, "bo_sot": H.vme, "n_khang": H.n_khang}).dropna()
    D = D.sort_values("do_pho_bien")
    D.to_csv(OUT / "hinh_1_data.csv")
    fig, ax = plt.subplots(figsize=(3.4, 2.5), dpi=300)
    khung(ax)
    ax.plot(D.do_pho_bien * 100, D.bo_sot * 100, "-", color=GRID, linewidth=1.0, zorder=1)
    ax.scatter(D.do_pho_bien * 100, D.bo_sot * 100, s=26, color=S2, zorder=3,
               edgecolor="white", linewidth=0.6)
    # ba thuoc ben phai nam sat nhau nen nhan phai so le, khong thi chong len nhau
    lech = {"nalidixic acid": (6, 2), "chloramphenicol": (6, 2), "cefoxitin": (-4, 12),
            "amoxicillin/clavulanic acid": (-12, 26), "sulfisoxazole": (-14, 40),
            "gentamicin": (4, 9)}
    for ab, r in D.iterrows():
        dx, dy = lech.get(ab, (6, 5))
        ax.annotate(VN.get(ab, ab), (r.do_pho_bien * 100, r.bo_sot * 100),
                    textcoords="offset points", xytext=(dx, dy), fontsize=7, color=INK,
                    ha="left" if dx >= 0 else "center",
                    arrowprops=(dict(arrowstyle="-", color=GRID, linewidth=0.6,
                                     shrinkA=0, shrinkB=3) if dy > 8 else None))
    ax.set_xscale("log")
    ax.set_xlabel("Resistant among genomes tested, percent (log scale)")
    ax.set_ylabel("Resistant genomes called\nconfidently susceptible, percent")
    ax.set_ylim(-5, 108)
    ax.set_xlim(1.0, 22)
    ax.set_xticks([1, 2, 5, 10, 20])
    ax.set_xticklabels(["1", "2", "5", "10", "20"])
    fig.tight_layout()
    fig.savefig(OUT / "hinh_1.png", bbox_inches="tight", dpi=300, facecolor="white")
    fig.savefig(OUT / "hinh_1.pdf", bbox_inches="tight", facecolor="white")
    plt.close(fig)
    print("hinh_1 xong")
    print(D.round(4).to_string())


def hinh_2():
    p = ROOT / "results/mic_nhan_dung_20270222/hs_theo_thuoc.csv"            # nhan dung, dot HAM
    if not p.exists():
        print("hinh_2 BO QUA: chua co hs_theo_thuoc.csv")
        return
    S = pd.read_csv(p, index_col=0)
    S = S[S.bo_sot_A.notna()]
    ten = {"A": "no fix", "B": "class weighted\nlikelihood", "D": "decision layer\nguard",
           "E": "both"}
    mau = {"A": INK2, "B": S1, "D": S2, "E": S3}
    rows = []
    for n in ["A", "B", "D", "E"]:
        rows.append(dict(nhanh=ten[n].replace("\n", " "),
                         bo_sot=float(S[f"bo_sot_{n}"].mean()),
                         dam_quyet=float(S[f"chac_{n}"].mean())))
    D = pd.DataFrame(rows)
    D.to_csv(OUT / "hinh_2_data.csv", index=False)
    fig, ax = plt.subplots(figsize=(3.4, 2.5), dpi=300)
    khung(ax)
    for n in ["A", "B", "D", "E"]:
        x = float(S[f"chac_{n}"].mean()) * 100
        y = float(S[f"bo_sot_{n}"].mean()) * 100
        ax.scatter(x, y, s=34, color=mau[n], zorder=3, edgecolor="white", linewidth=0.6)
        dx, ha = ((-8, "right") if n in ("D", "E") else (7, "left"))
        ax.annotate(ten[n], (x, y), textcoords="offset points", xytext=(dx, 4),
                    fontsize=7, color=INK, ha=ha)
    ax.set_xlabel("Genomes given a confident call, percent")
    ax.set_ylabel("Resistant genomes called\nconfidently susceptible, percent")
    ax.invert_xaxis()
    fig.tight_layout()
    fig.savefig(OUT / "hinh_2.png", bbox_inches="tight", dpi=300, facecolor="white")
    fig.savefig(OUT / "hinh_2.pdf", bbox_inches="tight", facecolor="white")
    plt.close(fig)
    print("hinh_2 xong")
    print(D.round(4).to_string(index=False))


def hinh_3():
    """Hai o: do phu phang theo so dong, con ti le tap vo dung thi giam. Can ket qua dot HV.

    KHONG loc chan nghiem suy bien o day: chinh nhung o bi loai moi la cho cau chuyen nam.
    """
    p = ROOT / "results/mic_bao_nhieu_dong_20270210/hv_theo_o.csv"
    if not p.exists():
        print("hinh_3 BO QUA: chua co hv_theo_o.csv")
        return
    F = pd.read_csv(p)
    ten = {"A": "split conformal", "C": "pooled cross lineage", "D": "pooled plus weighted"}
    mau = {"A": INK2, "C": S2, "D": S1}

    def theo_k(c):
        g = F[F[c].notna()]
        return (g[c] * g.n_te).groupby(g.k).sum() / g.groupby("k").n_te.sum()

    fig, (a1, a2) = plt.subplots(1, 2, figsize=(6.6, 2.5), dpi=300)
    rows = []
    for ax, pre, nhan in [(a1, "phu_", "Coverage"), (a2, "vd_", "Share of sets covering\nthe whole grid")]:
        khung(ax)
        for n in ["A", "C", "D"]:
            c = f"{pre}{n}"
            if c not in F.columns:
                continue
            v = theo_k(c)
            ax.plot(v.index, v.values, "-o", color=mau[n], markersize=3.5, linewidth=1.2,
                    label=ten[n])
            for k, y in v.items():
                rows.append(dict(o=nhan.replace("\n", " "), nhanh=ten[n], k=int(k),
                                 gia_tri=float(y)))
        ax.set_xlabel("Training lineages available")
        ax.set_ylabel(nhan)
        ax.set_xticks(sorted(F.k.unique()))
    a1.axhline(0.90, color=INK2, linewidth=0.8, linestyle="--", zorder=1)
    a1.annotate("nominal 0.90", (a1.get_xlim()[0], 0.90), textcoords="offset points",
                xytext=(4, 4), fontsize=6.5, color=INK2, ha="left")
    a1.legend(frameon=False, fontsize=6.5, loc="lower right", bbox_to_anchor=(1.0, -0.02))
    pd.DataFrame(rows).to_csv(OUT / "hinh_3_data.csv", index=False)
    fig.tight_layout()
    fig.savefig(OUT / "hinh_3.png", bbox_inches="tight", dpi=300, facecolor="white")
    fig.savefig(OUT / "hinh_3.pdf", bbox_inches="tight", facecolor="white")
    plt.close(fig)
    print("hinh_3 xong")
    D = pd.DataFrame(rows)
    print(D[D.nhanh == ten["D"]].pivot(index="k", columns="o", values="gia_tri").round(4).to_string())


def hinh_4():
    """Giai thua hai nhan hai: do phu theo truc ngang, bo sot theo truc dung. Can ket qua dot HY."""
    p = ROOT / "results/mic_nhan_dung_20270222/hy_theo_thuoc.csv"            # nhan dung, dot HAM
    if not p.exists():
        print("hinh_4 BO QUA: chua co hy_theo_thuoc.csv")
        return
    Y = pd.read_csv(p, index_col=0)
    nh = ["00", "01", "10", "11"]
    mb = Y[[f"bo_sot_{n}" for n in nh]].notna().all(axis=1) & (Y.n_khang >= 20)
    mp = Y[[f"phu_{n}" for n in nh]].notna().all(axis=1)
    B, P = Y[mb], Y[mp]
    ten = {"00": "neither", "01": "objective\nonly", "10": "calibration\nonly", "11": "both"}
    mau = {"00": INK2, "01": S1, "10": S2, "11": S3}
    fig, ax = plt.subplots(figsize=(3.6, 2.7), dpi=300)
    khung(ax)
    rows = []
    for n in nh:
        x = float(P[f"phu_{n}"].mean()) * 100
        y = float(B[f"bo_sot_{n}"].mean()) * 100
        rows.append(dict(nhanh=ten[n].replace("\n", " "), do_phu=x / 100, bo_sot=y / 100,
                         dam_quyet=float(B[f"chac_{n}"].mean())))
        ax.scatter(x, y, s=38, color=mau[n], zorder=3, edgecolor="white", linewidth=0.6)
        dx, dy, ha = {"00": (8, 3, "left"), "01": (8, 3, "left"),
                      "10": (-9, 3, "right"), "11": (-9, 4, "right")}[n]
        ax.annotate(ten[n], (x, y), textcoords="offset points", xytext=(dx, dy),
                    fontsize=7, color=INK, ha=ha)
    # mui ten noi cap: doi hieu chuan (ngang), doi ham muc tieu (dung)
    for a, b in [("00", "10"), ("01", "11"), ("00", "01"), ("10", "11")]:
        ax.annotate("", xy=(float(P[f"phu_{b}"].mean()) * 100, float(B[f"bo_sot_{b}"].mean()) * 100),
                    xytext=(float(P[f"phu_{a}"].mean()) * 100,
                            float(B[f"bo_sot_{a}"].mean()) * 100),
                    arrowprops=dict(arrowstyle="->", color=GRID, linewidth=0.9, shrinkA=6,
                                    shrinkB=6), zorder=1)
    pd.DataFrame(rows).to_csv(OUT / "hinh_4_data.csv", index=False)
    ax.axvline(90, color=INK2, linewidth=0.8, linestyle="--", zorder=1)
    ax.annotate("nominal 90", (90, ax.get_ylim()[1]), textcoords="offset points",
                xytext=(3, -8), fontsize=6.5, color=INK2, ha="left")
    ax.set_xlabel("Coverage, percent")
    ax.set_ylabel("Resistant genomes called\nconfidently susceptible, percent")
    fig.tight_layout()
    fig.savefig(OUT / "hinh_4.png", bbox_inches="tight", dpi=300, facecolor="white")
    fig.savefig(OUT / "hinh_4.pdf", bbox_inches="tight", facecolor="white")
    plt.close(fig)
    print("hinh_4 xong")
    print(pd.DataFrame(rows).round(4).to_string(index=False))


if __name__ == "__main__":
    sys.stdout.reconfigure(encoding="utf-8")
    OUT.mkdir(parents=True, exist_ok=True)
    hinh_1()
    hinh_2()
    hinh_3()
    hinh_4()
