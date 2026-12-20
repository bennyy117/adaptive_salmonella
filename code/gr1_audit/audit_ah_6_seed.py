"""Kiem toan dot AH, phan 6: con so 99 va 61 cua L1 co phu thuoc hat giong / do hoi tu cua liblinear khong.

  /c/Python313/python.exe code/gr1_audit/audit_ah_6_seed.py > results/gr1_audit_20261208/ah_6_seed_console.txt

Ban goc chi chay random_state=0, tol mac dinh. O day: 5 hat giong, va mot lan tol chat hon.
"""
import sys
import warnings
from pathlib import Path

import numpy as np
import pandas as pd
from sklearn.linear_model import LogisticRegression

sys.path.insert(0, str(Path(__file__).resolve().parent))
import audit_ah_load as L  # noqa: E402

warnings.filterwarnings("ignore")
L.utf8()
g = L.nap_noi_bo()
X = L.nap_ho(g)
T = L.sau_lop(g)
CAT1 = L.danh_muc_sua()
Xacc, genes, _ = L.nap_accessory(g)
kt = set(T.index[T.nFN > 0])
la20 = np.array([k in kt for k in g.index])
freq = Xacc.mean(axis=0)
M = Xacc[:, (freq >= 0.01) & (freq <= 0.99)]
old = g.old.values


def mot_lan(seed, tol=1e-4, bo_train=False):
    tot = dict(R=0, luat=0, mh=0, R_s=0, luat_s=0, mh_s=0, mh34=0)
    for d in L.PRIMARY:
        c = g[f"{d}_c"].values
        ok = (c == "S") | (c == "R"); y = (c == "R").astype(int)
        r = L.luat(X, CAT1, d)
        for m_ in (old, ~old):
            te = np.where(ok & m_)[0]; tr = np.where(ok & ~m_)[0]
            if bo_train:
                tr = tr[~la20[tr]]
            p = LogisticRegression(penalty="l1", C=1.0, solver="liblinear", random_state=seed, tol=tol,
                                   max_iter=100 if tol >= 1e-4 else 5000).fit(M[tr], y[tr]).predict_proba(M[te])[:, 1]
            k = int(r[te].sum())
            mh = np.zeros(len(te), bool); mh[np.argsort(-p, kind="stable")[:k]] = True
            t = y[te] == 1; kg = la20[te]
            tot["R"] += int(t.sum()); tot["luat"] += int((t & ~r[te]).sum()); tot["mh"] += int((t & ~mh).sum())
            tot["R_s"] += int((t & ~kg).sum()); tot["luat_s"] += int((t & ~r[te] & ~kg).sum()); tot["mh_s"] += int((t & ~mh & ~kg).sum())
            tot["mh34"] += int((t & ~mh & kg & ~r[te]).sum())
    return tot


rows = []
for seed in range(5):
    rows.append(dict(cau_hinh=f"hat {seed}, tol 1e-4 (mac dinh)", **mot_lan(seed)))
rows.append(dict(cau_hinh="hat 0, tol 1e-7 (hoi tu chat)", **mot_lan(0, tol=1e-7)))
for seed in range(3):
    rows.append(dict(cau_hinh=f"hat {seed}, bo 20 bo gen khoi huan luyen", **mot_lan(seed, bo_train=True)))
R = pd.DataFrame(rows)
print("R = o khang; luat / mh = so o bo sot cua luat va cua L1 o ngan sach cua luat; _s = sau khi bo moi o cua 20 bo gen;")
print("mh34 = so o trong 34 o ma L1 cung bo sot. (o day pha hoa bang argsort on dinh, ban goc dung argsort mac dinh)")
print(R.to_string(index=False))
print(f"\nL1 tinh ca: tu {R.mh[:5].min()} toi {R.mh[:5].max()} qua 5 hat giong (ban goc 99); "
      f"sau khi bo 20 bo gen: tu {R.mh_s[:5].min()} toi {R.mh_s[:5].max()} (ban goc 61)")
