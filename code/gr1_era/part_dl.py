"""Dot DL: bo ngau nhien ho gene khi huan luyen co chua duoc khong (dem thu hai muoi ba).

  /c/Python313/python.exe code/gr1_era/part_dl.py > results/gr1_era_20261210/part_dl_console.txt

Moi dinh nghia chep tu results/gr1_era_20261210/PREREGISTRATION_DL.md.
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from sklearn.metrics import roc_auc_score

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "results/gr1_era_20261210"
E9 = ROOT / "results/gr1_era_20261209"
sys.path.insert(0, str(ROOT / "code/gr1_catalog"))
import cat as K  # noqa: E402

K.utf8()
GD = ["AMP", "CHL"]
SERO = ["Anatum", "Enteritidis", "Heidelberg", "Infantis", "Kentucky", "Montevideo", "Newport", "Saintpaul"]
Xe, Ye, sv = K.load_external()
CAT = K.revise(K.audit(Xe, Ye, K.CN.FAM_DRUG), K.CN.FAM_DRUG)


def fn_q(p, t, k):
    n = len(p); k = int(min(max(k, 0), n))
    if k == 0:
        return float(t.sum())
    s_k = np.sort(p)[::-1][k - 1]
    above = p > s_k; tie = p == s_k
    return float(t.sum() - (t & above).sum() - (k - above.sum()) / tie.sum() * (t & tie).sum())


rows = []
for ten, thu in (("DI, khong bo", E9 / "di_loso"), ("DL, bo 0,3", OUT / "dl_drop")):
    for d in GD:
        for s_ in SERO:
            f = thu / f"{d}_{s_}_test_predictions.csv"
            if not f.exists():
                print("thieu", ten, d, s_); continue
            g = pd.read_csv(f, dtype={"key": str})
            y = g.y.to_numpy() > 0; p = g.probability.to_numpy()
            lu = K.rule_pred(Xe.loc[g.key], CAT, d); k = int(lu.sum())
            rows.append(dict(ban=ten, thuoc=d, serovar=s_, R=int(y.sum()),
                             auc=roc_auc_score(y, p) if y.any() and (~y).any() else np.nan,
                             FN_luat=int((y & ~lu).sum()), FN_mo=fn_q(p, y, k)))
T = pd.DataFrame(rows)
T.round(4).to_csv(OUT / "dl_bo_ngau_nhien.csv", index=False)
pd.set_option("display.width", 220)
print(T.pivot_table(index=["thuoc", "serovar"], columns="ban", values=["auc", "FN_mo"]).round(3).to_string())
G = T.pivot_table(index="thuoc", columns="ban", values="FN_mo", aggfunc="sum")
print("\nbo sot ky vong gop theo thuoc:\n" + G.round(2).to_string())
luat = int(T[T.ban == "DL, bo 0,3"].FN_luat.sum())
inf = T[(T.ban == "DL, bo 0,3") & (T.thuoc == "CHL") & (T.serovar == "Infantis")].auc.iloc[0]
print(f"\nluat bo sot gop hai thuoc: {luat}")
print(f"CHL o Infantis, dien tich ROC: DI 0,5787 -> DL {inf:.4f}")

print("\n" + "=" * 30, "cham du doan")
chl = G.at["CHL", "DL, bo 0,3"]; amp = G.at["AMP", "DL, bo 0,3"]
print(f"DL1 du doan: CHL duoi 26,0 -> {chl:.2f} -> {'dat' if chl < 26.0 else 'TRUOT'}")
print(f"DL2 du doan: CHL o Infantis cao hon 0,5787 -> {inf:.4f} -> {'dat' if inf > 0.5787 else 'TRUOT'}")
print(f"DL3 du doan: AMP trong vong 5 o cua 12,0 -> {amp:.2f} -> {'dat' if abs(amp - 12.0) <= 5 else 'TRUOT'}")
tong = chl + amp
print(f"DL4 du doan: van bo sot nhieu hon 13 cua luat -> {tong:.2f} -> {'dat' if tong > 13 else 'TRUOT'}")
