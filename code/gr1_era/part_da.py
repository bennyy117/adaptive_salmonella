"""Dot DA: mo hinh chi co nut ho gene co qua duoc serovar khac khong (dem thu hai muoi hai).

  /c/Python313/python.exe code/gr1_era/part_da.py > results/gr1_era_20261209/part_da_console.txt

Moi dinh nghia chep tu results/gr1_era_20261209/PREREGISTRATION_DA.md.
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from sklearn.metrics import roc_auc_score

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "results/gr1_era_20261209"
sys.path.insert(0, str(ROOT / "code/gr1_catalog"))
import cat as K  # noqa: E402

K.utf8()
Xe, Ye, sv = K.load_external()
CAT = K.revise(K.audit(Xe, Ye, K.CN.FAM_DRUG), K.CN.FAM_DRUG)
GD = ["AMP", "AUG", "AXO", "CHL", "FOX"]
GOP_I = {"AUG", "CHL", "FOX"}      # nhan noi bo gop trung gian vao khang o ba thuoc nay, nhan ngoai thi bo
NOI = pd.read_csv(OUT / "cx_ho_gene_ket_qua.csv").query("mo_hinh == 'CX hat 42'").set_index("thuoc")


def fn_q(p, t, k):
    n = len(p); k = int(min(max(k, 0), n))
    if k == 0:
        return float(t.sum())
    s_k = np.sort(p)[::-1][k - 1]
    above = p > s_k; tie = p == s_k
    return float(t.sum() - (t & above).sum() - (k - above.sum()) / tie.sum() * (t & tie).sum())


rows, sero = [], []
for d in GD:
    g = pd.read_csv(OUT / f"cx_ho_gene/{d}_external_predictions.csv", dtype={"key": str})
    g = g[g.y.notna()]
    y = (g.y.to_numpy() > 0); p = g.probability.to_numpy()
    lu = K.rule_pred(Xe.loc[g.key], CAT, d); k = int(lu.sum())
    rows.append(dict(thuoc=d, n=len(g), R=int(y.sum()), auc=roc_auc_score(y, p) if y.any() and (~y).any() else np.nan,
                     auc_noi_bo=float(NOI.at[d, "auc"]), ngan_sach=k, FN_luat=int((y & ~lu).sum()), FN_mo=fn_q(p, y, k),
                     lech_nhan=d in GOP_I))
    for s_ in sorted(g.serovar.unique()):
        m = (g.serovar == s_).to_numpy()
        if m.sum() >= 20 and y[m].any() and (~y[m]).any():
            sero.append(dict(thuoc=d, serovar=s_, n=int(m.sum()), R=int(y[m].sum()), auc=roc_auc_score(y[m], p[m])))
T = pd.DataFrame(rows); S = pd.DataFrame(sero)
T.round(4).to_csv(OUT / "da_ngoai_cohort.csv", index=False)
S.round(4).to_csv(OUT / "da_theo_serovar.csv", index=False)
pd.set_option("display.width", 220)
print(T.round(4).to_string(index=False))
print("\ntheo serovar (it nhat 20 bo gen co nhan, co ca hai lop):\n" + S.round(4).to_string(index=False))
print("\nban do serovar:\n" + S.pivot_table(index="serovar", columns="thuoc", values="auc").round(3).to_string())

m = float(T.auc.mean()); thap = int((T.auc < T.auc_noi_bo).sum())
bien = float(S.auc.max() - S.auc.min())
print(f"\ntrung binh nam thuoc ngoai cohort {m:.4f}, noi bo {T.auc_noi_bo.mean():.4f}")
print(f"gop ngan sach: luat bo sot {int(T.FN_luat.sum())}, mo hinh bo sot ky vong {T.FN_mo.sum():.2f}, tren {int(T.R.sum())} ca khang")
print("\n" + "=" * 30, "cham du doan")
print(f"DA1 du doan: trung binh nam thuoc it nhat 0,90 -> {m:.4f} -> {'dat' if m >= 0.90 else 'TRUOT'}")
fl, fm = int(T.FN_luat.sum()), T.FN_mo.sum()
print(f"DA2 du doan: luat bo sot it hon han mo hinh -> {fl} so {fm:.2f} -> {'dat' if fl < fm else 'TRUOT'}")
print(f"DA3 du doan: bien do dien tich ROC theo serovar it nhat 0,10 -> {bien:.4f} -> {'dat' if bien >= 0.10 else 'TRUOT'}")
print(f"DA4 du doan: thap hon noi bo o it nhat 4 tren 5 thuoc -> {thap}/5 -> {'dat' if thap >= 4 else 'TRUOT'}")
hai = T.set_index("thuoc").loc[["AMP", "AXO"], "auc"]
print(f"DA5 du doan: AMP va AXO deu it nhat 0,90 -> {hai.round(4).to_dict()} -> {'dat' if (hai >= 0.90).all() else 'TRUOT'}")
