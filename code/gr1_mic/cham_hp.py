"""Cham sau du doan cua dot HP theo dung tien dang ky.

LUU Y mot cho em da lam sai lan dau khi tinh nhanh: lay trung binh co trong so cua AUC qua moi fold
thi tu so BO QUA fold khong co ca khang (AUC la NaN) con mau so thi KHONG, nen AUC bi pha loang
xuong duoi 0,5. Phai tinh tren fold CO ca khang.
"""
from pathlib import Path
import argparse
import sys

import numpy as np
import pandas as pd
from scipy.stats import spearmanr

ROOT = Path(__file__).resolve().parents[2]
BA_TOT = ["gentamicin", "amoxicillin/clavulanic acid", "cefoxitin"]


def main(args):
    sys.stdout.reconfigure(encoding="utf-8")
    out = Path(args.out)
    if not out.is_absolute():
        out = ROOT / out
    F = pd.read_csv(out / "hp_theo_o.csv")
    Q = pd.read_csv(out / "hp_tuong_quan.csv")
    HO = pd.read_csv(ROOT / "results/mic_can_tren_20270203/ho_theo_thuoc.csv", index_col=0)
    pd.set_option("display.width", 200)
    dem = F.groupby("thuoc").agg(o=("n_te", "size"), k=("n_khang", "sum"), n=("n_te", "sum"))
    ok = dem[(dem.o >= 5) & (dem.k >= 20) & (dem.n >= 200)].index
    F = F[F.thuoc.isin(ok)]
    G = F[F.n_khang > 0]                                # CHI fold co ca khang
    T = pd.DataFrame({
        "nhay95": (G.nhay95 * G.n_khang).groupby(G.thuoc).sum() / G.groupby("thuoc").n_khang.sum(),
        "auc": G.groupby("thuoc").auc.mean(),
        "so_fold_co_khang": G.groupby("thuoc").size(),
        "n_khang": F.groupby("thuoc").n_khang.sum(),
        "tq_max": Q.groupby("thuoc").r.apply(lambda s: s.abs().max()),
    })
    T["bo_sot_HO"] = HO.vme
    T["bat_duoc_HO"] = 1 - T.bo_sot_HO
    T = T.sort_values("n_khang")
    print("=== Bo phan loai nhi phan THANG so voi duong ong MIC (chi fold co ca khang) ===")
    print(T.round(4).to_string())
    T.to_csv(out / "hp_theo_thuoc.csv")
    n = len(T)
    print(f"\n=== CHAM DU DOAN ({n} thuoc dat) ===")
    b = [x for x in BA_TOT if x in T.index]
    a = int((T.loc[b, "nhay95"] >= 0.80).sum())
    print(f"HP1 ba thuoc HO lam tot, do nhay95 tu 0,80: {a} / {len(b)} -> "
          f"{'DAT' if a >= 3 else 'TRUOT'}")
    print(f"     { {x: round(float(T.loc[x, 'nhay95']), 3) for x in b} }")
    v = float(T.loc["nalidixic acid", "nhay95"])
    print(f"HP2 nalidixic, do nhay95 duoi 0,30: {v:.4f} -> {'DAT' if v < 0.30 else 'TRUOT'}")
    w = float(T.loc["chloramphenicol", "nhay95"])
    print(f"HP3 chloramphenicol, do nhay95 tu 0,60: {w:.4f} -> {'DAT' if w >= 0.60 else 'TRUOT'}"
          f"   <- CAU QUYET DINH  (AUC {float(T.loc['chloramphenicol', 'auc']):.4f})")
    m = T.dropna(subset=["bat_duoc_HO"])
    if len(m) >= 4:
        r = float(spearmanr(m.nhay95, m.bat_duoc_HO).statistic)
        print(f"HP4 tuong quan hang voi 'bat duoc' cua HO: {r:+.4f} tren {len(m)} thuoc -> "
              f"{'DAT' if r >= 0.7 else 'TRUOT'}")
    else:
        print("HP4 KHONG PHAI PHEP THU: duoi 4 thuoc")
    x = float(T.loc["nalidixic acid", "tq_max"])
    print(f"HP5 nalidixic, khong ho gene nao tuong quan vuot 0,30: max {x:.4f} -> "
          f"{'DAT' if x <= 0.30 else 'TRUOT'}")
    z = float(T.loc["chloramphenicol", "tq_max"])
    print(f"HP6 chloramphenicol, co ho gene tuong quan vuot 0,30: max {z:.4f} -> "
          f"{'DAT' if z > 0.30 else 'TRUOT'}")
    print()
    for ab in ["nalidixic acid", "chloramphenicol"]:
        q = Q[Q.thuoc == ab]
        top = q.reindex(q.r.abs().sort_values(ascending=False).index).head(3)
        print(f"  {ab}: " + ", ".join(f"{r.ho[:26]} {r.r:+.3f}" for _, r in top.iterrows()))


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", default="results/mic_tach_loi_20270204")
    main(ap.parse_args())
