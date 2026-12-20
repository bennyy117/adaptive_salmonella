"""Doi chung cho W2 (chot truoc trong chinh tep nay, truoc khi chay).

  python code/gr1_era/part_w4.py > results/gr1_era_20261208/part_w4_console.txt

W2 cho thay ca kháng bi bo sot o thoi ky cu nam xa dam may khang cua thoi ky moi gap 1,95 lan ca
bat duoc. Nhung "xa tap huan luyen thi de sai" la chuyen chung cua moi mo hinh, khong rieng gi
thoi ky. Hai doi chung, chot truoc:

  X1. Lam dung phep do do theo chieu nguoc lai (huan luyen o thoi ky cu, kiem tren thoi ky moi).
      Neu ti so o chieu nay cung khoang 1,95 thi W2 chi la chuyen chung, khong giai thich duoc
      tinh bat doi xung. Du doan: ti so chieu nguoc **thap hon 1,5**.
  X2. Ca khang thoi ky cu co tu co lap khong, hay chi co lap so voi thoi ky moi: so khoang cach
      toi dam may khang CUNG thoi ky (bo chinh no) giua nhom bi bo sot va nhom bat duoc.
      Du doan: ti so nay **thap hon ti so cua W2**, tuc co lap la chuyen giua hai thoi ky.
"""
import sys
import warnings
from pathlib import Path
import numpy as np
import pandas as pd
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import pairwise_distances

warnings.filterwarnings("ignore")
ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "results/gr1_era_20261208"
sys.path.insert(0, str(ROOT / "code/gr1_catalog")); sys.path.insert(0, str(ROOT / "code/gr1_residual"))
import cat as K    # noqa: E402
import common as C  # noqa: E402

K.utf8()
s, Xacc, _ = C.load()
Xfam, Y, _, _ = K.load_internal()
Y = Y.reindex(s.index)
old = s.year.values <= 2016
band = C.band(Xacc)
D = pairwise_distances(Xacc[:, band].astype(bool), metric="jaccard")


def nn(rows, cols):
    cols = np.setdiff1d(cols, rows) if len(np.intersect1d(rows, cols)) else cols
    return D[np.ix_(rows, cols)].min(axis=1)


rows = []
for e_te, m_te in (("cu", old), ("moi", ~old)):
    for d in K.PRIMARY:
        yv = Y[d]; ok = yv.notna().to_numpy()
        y = np.where(ok, yv.to_numpy(), 0).astype(int)
        te = np.where(ok & m_te)[0]; tr = np.where(ok & ~m_te)[0]
        p = LogisticRegression(C=1.0, max_iter=3000).fit(Xacc[tr][:, band], y[tr]) \
            .predict_proba(Xacc[te][:, band])[:, 1]
        t = y[te] == 1
        miss = te[t & (p < 0.5)]; hit = te[t & (p >= 0.5)]
        if len(miss) < 3 or len(hit) < 3:
            continue
        r_tr = np.where(ok & ~m_te & (y == 1))[0]        # dam may khang cua thoi ky huan luyen
        r_same = np.where(ok & m_te & (y == 1))[0]       # dam may khang cua chinh thoi ky do
        rows.append(dict(
            thoi_ky_kiem=e_te, thuoc=d, n_bo_sot=len(miss), n_bat_duoc=len(hit),
            khac_tk_bo_sot=float(np.median(nn(miss, r_tr))),
            khac_tk_bat_duoc=float(np.median(nn(hit, r_tr))),
            cung_tk_bo_sot=float(np.median(nn(miss, r_same))),
            cung_tk_bat_duoc=float(np.median(nn(hit, r_same)))))
X = pd.DataFrame(rows)
X["ti_so_khac_tk"] = X.khac_tk_bo_sot / X.khac_tk_bat_duoc
X["ti_so_cung_tk"] = X.cung_tk_bo_sot / X.cung_tk_bat_duoc
print(X.round(4).to_string(index=False)); X.round(4).to_csv(OUT / "w4_controls.csv", index=False)
g = X.groupby("thoi_ky_kiem")[["ti_so_khac_tk", "ti_so_cung_tk"]].mean().round(3)
print()
print(g.to_string())
r_cu = float(g.at["cu", "ti_so_khac_tk"]); r_moi = float(g.at["moi", "ti_so_khac_tk"])
print(f"\nX1 du doan: ti so o chieu nguoc (kiem tren thoi ky moi) duoi 1,5 -> {r_moi:.3f} -> "
      f"{'dat' if r_moi < 1.5 else 'TRUOT'} | chieu xuoi (kiem tren thoi ky cu) la {r_cu:.3f}")
c_cu = float(g.at["cu", "ti_so_cung_tk"])
print(f"X2 du doan: ti so toi dam may khang CUNG thoi ky thap hon ti so cua W2 -> "
      f"{c_cu:.3f} so voi {r_cu:.3f} -> {'dat' if c_cu < r_cu else 'TRUOT'}")
