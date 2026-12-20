"""Dot DI: huan luyen tren cohort ngoai, bo mot serovar ra ngoai, co chua duoc cho cat khong (dem thu hai muoi hai).

  /c/Python313/python.exe code/gr1_era/part_di.py > results/gr1_era_20261209/part_di_console.txt

Moi dinh nghia chep tu results/gr1_era_20261209/PREREGISTRATION_DI.md. Ngan sach va danh muc chep tu part_da.py.
"""
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from sklearn.metrics import roc_auc_score

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "results/gr1_era_20261209"
DATA = ROOT / "data/gr1_gcn"
sys.path.insert(0, str(ROOT / "code/gr1_catalog"))
import cat as K  # noqa: E402

K.utf8()
GD = ["AMP", "CHL"]
SERO = ["Anatum", "Enteritidis", "Heidelberg", "Infantis", "Kentucky", "Montevideo", "Newport", "Saintpaul"]
Xe, Ye, sv = K.load_external()
Xi, _, _, _ = K.load_internal()
CAT = K.revise(K.audit(Xe, Ye, K.CN.FAM_DRUG), K.CN.FAM_DRUG)
HO = list(Xi.columns)
G = np.load(DATA / "graphs.npz", allow_pickle=False)
splits = json.loads((DATA / "splits.json").read_text())
DA = pd.read_csv(OUT / "da_ngoai_cohort.csv").set_index("thuoc")


def fn_q(p, t, k):
    n = len(p); k = int(min(max(k, 0), n))
    if k == 0:
        return float(t.sum())
    s_k = np.sort(p)[::-1][k - 1]
    above = p > s_k; tie = p == s_k
    return float(t.sum() - (t & above).sum() - (k - above.sum()) / tie.sum() * (t & tie).sum())


rows = []; thieu = []
for d in GD:
    for s_ in SERO:
        f = OUT / f"di_loso/{d}_{s_}_test_predictions.csv"
        if not f.exists():
            thieu.append(f"{d} {s_}"); continue
        g = pd.read_csv(f, dtype={"key": str})
        y = g.y.to_numpy() > 0; p = g.probability.to_numpy()
        lu = K.rule_pred(Xe.loc[g.key], CAT, d); k = int(lu.sum())
        rows.append(dict(thuoc=d, serovar=s_, n=len(g), R=int(y.sum()),
                         auc=roc_auc_score(y, p) if y.any() and (~y).any() else np.nan,
                         ngan_sach=k, FN_luat=int((y & ~lu).sum()), FN_mo=fn_q(p, y, k)))
if thieu:
    print("chua xong:", ", ".join(thieu))
if not rows:
    sys.exit("chua co ket qua nao")
T = pd.DataFrame(rows)
T.round(4).to_csv(OUT / "di_loso_ket_qua.csv", index=False)
pd.set_option("display.width", 220)
print(T.round(3).to_string(index=False))
G2 = T.groupby("thuoc").agg(n=("n", "sum"), R=("R", "sum"), FN_luat=("FN_luat", "sum"), FN_mo=("FN_mo", "sum"),
                            auc_tb=("auc", "mean"), so_o=("serovar", "size"))
print("\ngop theo thuoc:\n" + G2.round(3).to_string())
print(f"gop ca hai thuoc: n {int(T.n.sum())}, ca khang {int(T.R.sum())}, luat bo sot {int(T.FN_luat.sum())}, "
      f"mo hinh bo sot ky vong {T.FN_mo.sum():.2f}")
da_mo = float(DA.loc[GD, "FN_mo"].sum()); da_luat = int(DA.loc[GD, "FN_luat"].sum())
print(f"\nde doi chieu, dot DA (huan luyen noi bo) tren cung hai thuoc: luat bo sot {da_luat}, mo hinh {da_mo:.2f}")

# AMP: ho danh muc hiem
tr = G["genomes"][np.asarray(splits["AMP"]["train"], dtype=int)]
dem_tr = (Xi.reindex(tr).to_numpy() > 0).sum(axis=0)
hiem = [c for c in HO if c in CAT["AMP"] and dem_tr[HO.index(c)] <= 5]
n_hiem = n_thap = 0
if len(T[T.thuoc == "AMP"]) == 8:
    gs = pd.concat([pd.read_csv(OUT / f"di_loso/AMP_{s_}_test_predictions.csv", dtype={"key": str}) for s_ in SERO])
    y = gs.y.to_numpy() > 0; p = gs.probability.to_numpy(); X = Xe.loc[gs.key]
    lu = K.rule_pred(X, CAT, "AMP")
    co = (X[hiem].to_numpy() > 0).any(axis=1)
    n_hiem = int((y & lu & co).sum()); n_thap = int((y & lu & co & (p < .5)).sum())
    print(f"\nAMP, ho danh muc hiem {hiem}: ca khang mang ho hiem {n_hiem}, trong do diem duoi 0,5 {n_thap} "
          f"(dot DE: 50 va 43)")

print("\n" + "=" * 30, "cham du doan")
if len(T) < 16:
    print("chua du 16 o, chua cham"); sys.exit(0)
fm = float(T.FN_mo.sum()); fl = int(T.FN_luat.sum())
print(f"DI1 du doan: bo sot ky vong it hon {da_mo:.2f} cua dot DA -> {fm:.2f} -> {'dat' if fm < da_mo else 'TRUOT'}")
print(f"DI2 du doan: mo hinh van bo sot nhieu hon luat -> {fm:.2f} so {fl} -> {'dat' if fm > fl else 'TRUOT'}")
print(f"DI3 du doan: AMP, ca mang ho hiem diem duoi 0,5 duoi 20 -> {n_thap} -> {'dat' if n_thap < 20 else 'TRUOT'}")
a = float(T.auc.mean())
print(f"DI4 du doan: trung binh dien tich ROC qua muoi sau o it nhat 0,95 -> {a:.4f} -> {'dat' if a >= 0.95 else 'TRUOT'}")
