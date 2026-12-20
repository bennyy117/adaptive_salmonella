"""Dot W: co phai dot cu nam xa dam may cua dot moi hon la nguoc lai.

  python code/gr1_era/part_w.py > results/gr1_era_20261208/part_w_console.txt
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
rng = np.random.default_rng(20261208)
s, Xacc, _ = C.load()
Xfam, Y, _, _ = K.load_internal()
Xfam = Xfam.reindex(s.index); Y = Y.reindex(s.index)
old = s.year.values <= 2016
band = C.band(Xacc)
SPACES = {"accessory 4.073 cot": Xacc[:, band].astype(bool), "ho gene 30 cot": Xfam.to_numpy().astype(bool)}
i_cu = np.where(old)[0]; i_moi = np.where(~old)[0]
print(f"{int(old.sum())} bo gen cu, {int((~old).sum())} bo gen moi")


def nn_dist(D, rows, cols):
    """Khoang cach toi diem gan nhat trong cols, cho tung diem trong rows."""
    return D[np.ix_(rows, cols)].min(axis=1)


print("=" * 30, "W1 khoang cach toi lang gieng gan nhat o thoi ky kia")
rows = []
for sp, M in SPACES.items():
    for metric in ("jaccard", "cosine"):
        D = pairwise_distances(M, metric=metric)
        d_cu = nn_dist(D, i_cu, i_moi)          # bo gen cu -> dam may moi
        d_moi = nn_dist(D, i_moi, i_cu)         # bo gen moi -> dam may cu
        # doi chung cat co: lay 454 bo gen moi ngau nhien lam dam may
        ctrl = []
        for _ in range(20):
            sub = rng.choice(i_moi, size=len(i_cu), replace=False)
            ctrl.append(float(np.median(nn_dist(D, i_cu, sub))))
        rows.append(dict(khong_gian=sp, thuoc_do=metric,
                         tv_cu_toi_moi=float(np.median(d_cu)), tv_moi_toi_cu=float(np.median(d_moi)),
                         ti_so=float(np.median(d_cu) / max(np.median(d_moi), 1e-12)),
                         tv_cu_toi_moi_cat_co=float(np.mean(ctrl)),
                         ti_so_cat_co=float(np.mean(ctrl) / max(np.median(d_moi), 1e-12))))
W1 = pd.DataFrame(rows)
print(W1.round(4).to_string(index=False)); W1.round(4).to_csv(OUT / "w1_coverage.csv", index=False)
a = W1[(W1.khong_gian.str.startswith("accessory")) & (W1.thuoc_do == "jaccard")].iloc[0]
print(f"W1 du doan: cu toi moi lon hon moi toi cu tu 20 phan tram (accessory, jaccard) -> "
      f"ti so {a.ti_so:.3f}, cat co {a.ti_so_cat_co:.3f} -> "
      f"{'dat' if a.ti_so_cat_co >= 1.20 else 'TRUOT'}")
f = W1[(W1.khong_gian.str.startswith("ho gene")) & (W1.thuoc_do == "jaccard")].iloc[0]
print(f"W4 du doan: o 30 cot ho gene chenh duoi 20 phan tram -> ti so cat co {f.ti_so_cat_co:.3f} -> "
      f"{'dat' if f.ti_so_cat_co < 1.20 else 'TRUOT'}")

print("=" * 30, "W2 ca bi bo sot co xa hon ca bat duoc khong")
D = pairwise_distances(SPACES["accessory 4.073 cot"], metric="jaccard")
d_to_new = np.full(len(s), np.nan)
d_to_new[i_cu] = nn_dist(D, i_cu, i_moi)
rows = []
for d in K.PRIMARY:
    yv = Y[d]; ok = yv.notna().to_numpy()
    y = np.where(ok, yv.to_numpy(), 0).astype(int)
    te = np.where(ok & old)[0]; tr = np.where(ok & ~old)[0]
    p = LogisticRegression(C=1.0, max_iter=3000).fit(Xacc[tr][:, band], y[tr]) \
        .predict_proba(Xacc[te][:, band])[:, 1]
    t = y[te] == 1
    miss = te[t & (p < 0.5)]; hit = te[t & (p >= 0.5)]
    if len(miss) < 3 or len(hit) < 3:
        continue
    # khoang cach toi dam may KHANG cua thoi ky moi
    r_moi = np.where(ok & ~old & (y == 1))[0]
    dm = nn_dist(D, miss, r_moi); dh = nn_dist(D, hit, r_moi)
    rows.append(dict(thuoc=d, n_bo_sot=len(miss), n_bat_duoc=len(hit),
                     tv_bo_sot=float(np.median(dm)), tv_bat_duoc=float(np.median(dh)),
                     ti_so=float(np.median(dm) / max(np.median(dh), 1e-12))))
W2 = pd.DataFrame(rows)
print(W2.round(4).to_string(index=False)); W2.round(4).to_csv(OUT / "w2_missed_distance.csv", index=False)
m = float(W2.ti_so.mean())
print(f"W2 du doan: ca bi bo sot xa hon tu 20 phan tram -> ti so trung binh {m:.3f} -> "
      f"{'dat' if m >= 1.20 else 'TRUOT'}")

print("=" * 30, "W3 mot lang gieng gan nhat co cho cung hinh bat doi xung khong")
rows = []
for d in K.PRIMARY:
    yv = Y[d]; ok = yv.notna().to_numpy()
    y = np.where(ok, yv.to_numpy(), 0).astype(int)
    for e, m_ in (("cu", old), ("moi", ~old)):
        te = np.where(ok & m_)[0]; tr = np.where(ok & ~m_)[0]
        nn = np.asarray(tr)[D[np.ix_(te, tr)].argmin(axis=1)]
        pred = y[nn] == 1
        t = y[te] == 1
        rows.append(dict(thuoc=d, thoi_ky=e, R=int(t.sum()), FN=int((t & ~pred).sum()),
                         FP=int((~t & pred).sum()), TP=int((t & pred).sum())))
W3 = pd.DataFrame(rows)
g = W3.groupby("thoi_ky").agg(R=("R", "sum"), FN=("FN", "sum"), FP=("FP", "sum"), TP=("TP", "sum"))
g["bo_sot"] = (g.FN / g.R).round(4)
g["f1"] = (2 * g.TP / (2 * g.TP + g.FN + g.FP)).round(4)
print(g.to_string()); W3.to_csv(OUT / "w3_one_nn.csv", index=False)
print(f"W3 du doan: bo sot khi kiem tren thoi ky cu lon hon khi kiem tren thoi ky moi -> "
      f"{g.at['cu', 'bo_sot']:.4f} so voi {g.at['moi', 'bo_sot']:.4f} -> "
      f"{'dat' if g.at['cu', 'bo_sot'] > g.at['moi', 'bo_sot'] else 'TRUOT'}")
