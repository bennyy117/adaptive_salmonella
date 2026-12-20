"""Dot EM: luat noi gi ve 91 o trung gian ma du an vut di (dem thu hai muoi chin).

  /c/Python313/python.exe code/gr1_era/part_em.py > results/gr1_era_20261216/part_em_console.txt

Moi dinh nghia chep tu results/gr1_era_20261216/PREREGISTRATION_EM.md.
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "results/gr1_era_20261216"
sys.path.insert(0, str(ROOT / "code/gr1_catalog")); sys.path.insert(0, str(ROOT / "code/gr1_residual"))
import cat as K     # noqa: E402
import common as C  # noqa: E402

K.utf8()
pd.set_option("display.width", 250)
s, _, _ = C.load()
Xi, Yi, _, _ = K.load_internal()
Xe, Ye, _ = K.load_external()
CAT = K.revise(K.audit(Xe, Ye, K.CN.FAM_DRUG), K.CN.FAM_DRUG)

rows = []
for d in K.PRIMARY:
    cl = s[f"{d}_c"].loc[Xi.index]
    nhom = {"trung_gian": cl == "I", "khang": cl == "R", "khong_khang": cl == "S"}
    cols = [f for f in CAT[d] if f in Xi.columns]
    r = {"thuoc": d}
    for ten, m in nhom.items():
        ids = [k for k, f in zip(Xi.index, m) if f]
        if not ids:
            r[f"o_{ten}"] = 0; r[f"goi_khang_{ten}"] = np.nan; r[f"mang_gene_{ten}"] = np.nan
            continue
        lu = K.rule_pred(Xi.loc[ids], CAT, d)
        mg = (Xi.loc[ids][cols].to_numpy() > 0).any(axis=1) if cols else np.zeros(len(ids), bool)
        r[f"o_{ten}"] = len(ids); r[f"goi_khang_{ten}"] = float(lu.mean()); r[f"mang_gene_{ten}"] = float(mg.mean())
    rows.append(r)
T = pd.DataFrame(rows)
T.round(5).to_csv(OUT / "em_o_trung_gian.csv", index=False)
print(T.round(4).to_string(index=False))

co = T[T.o_trung_gian > 0]
def gop(ten, cot):
    n = co[f"o_{ten}"].sum()
    return float((co[f"{cot}_{ten}"] * co[f"o_{ten}"]).sum() / n), int(n)
gk_i, n_i = gop("trung_gian", "goi_khang"); gk_r, n_r = gop("khang", "goi_khang"); gk_s, n_s = gop("khong_khang", "goi_khang")
mg_i, _ = gop("trung_gian", "mang_gene"); mg_s, _ = gop("khong_khang", "mang_gene")
print(f"\ngop bon thuoc co o trung gian (AUG, CHL, FOX, TET):")
print(f"  o trung gian : {n_i} o, luat goi khang {gk_i:.4f}, mang gene lien quan {mg_i:.4f}")
print(f"  o khang      : {n_r} o, luat goi khang {gk_r:.4f}")
print(f"  o khong khang: {n_s} o, luat goi khang {gk_s:.4f}, mang gene lien quan {mg_s:.4f}")
aug = T[T.thuoc == "AUG"].iloc[0]
print(f"  rieng AUG: {int(aug.o_trung_gian)} o trung gian, luat goi khang {aug.goi_khang_trung_gian:.4f}")

print("=" * 30, "cham du doan")
P = [("EM1", gk_i < 0.5, f"luat goi khang {gk_i:.4f} so o trung gian, can duoi 0,50", 72),
     ("EM2", gk_s < gk_i < gk_r, f"khong khang {gk_s:.4f} < trung gian {gk_i:.4f} < khang {gk_r:.4f}", 78),
     ("EM3", aug.goi_khang_trung_gian < 0.25, f"AUG goi khang {aug.goi_khang_trung_gian:.4f}, can duoi 0,25", 60),
     ("EM4", mg_i >= 2 * mg_s, f"mang gene: trung gian {mg_i:.4f} so voi khong khang {mg_s:.4f}", 55)]
for n, ok, vi, tin in P:
    print(f"{n} (tin {tin}): {'DAT' if ok else 'TRUOT'} | {vi}")
