"""Dot DN: can bao nhieu bo gen cua chinh cohort ay de bang luat (dem thu hai muoi ba).

  /c/Python313/python.exe code/gr1_era/part_dn.py > results/gr1_era_20261210/part_dn_console.txt

Moi dinh nghia chep tu results/gr1_era_20261210/PREREGISTRATION_DN.md.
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
SERO = ["Anatum", "Enteritidis", "Heidelberg", "Infantis", "Kentucky", "Montevideo", "Newport", "Saintpaul"]
CO = [100, 250, 500, 1000, 0]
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
for n in CO:
    thu = (E9 / "di_loso") if n == 0 else (OUT / f"dn_n{n}")
    for s_ in SERO:
        f = thu / f"AMP_{s_}_test_predictions.csv"
        if not f.exists():
            print("thieu", n, s_); continue
        g = pd.read_csv(f, dtype={"key": str})
        y = g.y.to_numpy() > 0; p = g.probability.to_numpy()
        lu = K.rule_pred(Xe.loc[g.key], CAT, "AMP"); k = int(lu.sum())
        rows.append(dict(co=("du" if n == 0 else n), serovar=s_, R=int(y.sum()),
                         auc=roc_auc_score(y, p), FN_luat=int((y & ~lu).sum()), FN_mo=fn_q(p, y, k)))
T = pd.DataFrame(rows)
T.round(4).to_csv(OUT / "dn_duong_cong_ngoai.csv", index=False)
pd.set_option("display.width", 220)
print(T.pivot_table(index="serovar", columns="co", values="FN_mo").round(2).to_string())
G = T.groupby("co").agg(FN_mo=("FN_mo", "sum"), auc_tb=("auc", "mean"), FN_luat=("FN_luat", "sum"))
G = G.reindex([100, 250, 500, 1000, "du"])
print("\ngop tam serovar:\n" + G.round(3).to_string())
luat = int(T[T.co == "du"].FN_luat.sum())
print(f"\nluat bo sot {luat} tren {int(T[T.co == 'du'].R.sum())} ca khang, va khong can nhan nao")

print("\n" + "=" * 30, "cham du doan")
f500, f1000, f100, fdu = (float(G.at[k, "FN_mo"]) for k in (500, 1000, 100, "du"))
print(f"DN1 du doan: o 500 bo gen duoi 20 -> {f500:.2f} -> {'dat' if f500 < 20 else 'TRUOT'}")
print(f"DN2 du doan: o 1.000 trong vong 5 o cua ban du {fdu:.1f} -> {f1000:.2f} -> "
      f"{'dat' if abs(f1000 - fdu) <= 5 else 'TRUOT'}")
print(f"DN3 du doan: o 100 it nhat 40 -> {f100:.2f} -> {'dat' if f100 >= 40 else 'TRUOT'}")
thap = [k for k in G.index if float(G.at[k, "FN_mo"]) < luat]
print(f"DN4 du doan: khong co co nao thap hon {luat} cua luat -> {thap if thap else 'khong co'} -> "
      f"{'dat' if not thap else 'TRUOT'}")
