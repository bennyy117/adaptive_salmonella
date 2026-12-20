"""Bo sung P6 (LAM SAU, khong chot truoc): mo hinh nhieu chieu bo sot nhung ca nao khi doi thoi ky.

  python code/gr1_era/part_p6.py > results/gr1_era_20261208/part_p6_console.txt
"""
import sys
import warnings
from pathlib import Path
import numpy as np
import pandas as pd
from sklearn.linear_model import LogisticRegression

warnings.filterwarnings("ignore")
ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "results/gr1_era_20261208"
sys.path.insert(0, str(ROOT / "code/gr1_catalog")); sys.path.insert(0, str(ROOT / "code/gr1_residual"))
import cat as K    # noqa: E402
import common as C  # noqa: E402

K.utf8()
s, Xacc, genes = C.load()
Xfam, Y, _, _ = K.load_internal()
Xfam = Xfam.reindex(s.index); Y = Y.reindex(s.index)
era = np.where(s.year.values <= 2016, "cu", "moi")
band = C.band(Xacc)
Xe, Ye, _ = K.load_external()
cat_sua = K.revise(K.audit(Xe, Ye, K.CN.FAM_DRUG), K.CN.FAM_DRUG)

print("P6 cac ca ma mo hinh accessory bo sot khi huan luyen o thoi ky kia, tap kiem 2015 toi 2016")
rows, detail = [], []
for d in K.PRIMARY:
    yv = Y[d]; ok = yv.notna().to_numpy()
    y = np.where(ok, yv.to_numpy(), 0).astype(int)
    te = np.where(ok & (era == "cu"))[0]; tr = np.where(ok & (era == "moi"))[0]
    if len(np.unique(y[tr])) < 2:
        continue
    p = LogisticRegression(C=1.0, max_iter=3000).fit(Xacc[tr][:, band], y[tr]).predict_proba(Xacc[te][:, band])[:, 1]
    rule = K.rule_pred(Xfam, cat_sua, d)[te]
    t = y[te] == 1
    miss = t & (p < 0.5)
    rows.append(dict(thuoc=d, R=int(t.sum()), mo_hinh_bo_sot=int(miss.sum()),
                     trong_do_luat_bat_duoc=int((miss & rule).sum()),
                     luat_bo_sot=int((t & ~rule).sum())))
    for i in np.where(miss)[0]:
        detail.append(dict(thuoc=d, genome_id=s.index[te[i]], nam=int(s.year.values[te[i]]),
                           diem=round(float(p[i]), 3), luat_goi_khang=bool(rule[i]),
                           so_ho_mang=int(Xfam.iloc[te[i]].sum())))
P6 = pd.DataFrame(rows)
P6.loc[len(P6)] = dict(thuoc="gop", R=P6.R.sum(), mo_hinh_bo_sot=P6.mo_hinh_bo_sot.sum(),
                       trong_do_luat_bat_duoc=P6.trong_do_luat_bat_duoc.sum(), luat_bo_sot=P6.luat_bo_sot.sum())
print(P6.to_string(index=False)); P6.to_csv(OUT / "p6_who_is_missed.csv", index=False)
D = pd.DataFrame(detail); D.to_csv(OUT / "p6_missed_genomes.csv", index=False)
n = len(D); k = int(D.luat_goi_khang.sum())
print(f"\n{n} o bi mo hinh bo sot; luat tra gene goi dung khang o {k} o, tuc {k / max(n, 1):.1%}")
print("diem cua mo hinh o cac o do:", D.diem.describe().round(3).to_dict())
print("so ho gene ma cac bo gen do mang:", D.so_ho_mang.value_counts().sort_index().to_dict())
print("nam phan lap:", D.nam.value_counts().sort_index().to_dict())

print("\nDoi chieu: cung mo hinh, cung tap kiem, nhung huan luyen ngau nhien")
rows = []
rng = np.random.default_rng(20261208)
for d in K.PRIMARY:
    yv = Y[d]; ok = yv.notna().to_numpy()
    y = np.where(ok, yv.to_numpy(), 0).astype(int)
    idx = np.where(ok)[0]; te = np.where(ok & (era == "cu"))[0]
    p = np.full(len(y), np.nan); perm = rng.permutation(idx)
    for f in range(5):
        tf = perm[f::5]; trf = np.setdiff1d(idx, tf)
        p[tf] = LogisticRegression(C=1.0, max_iter=3000).fit(Xacc[trf][:, band], y[trf]) \
            .predict_proba(Xacc[tf][:, band])[:, 1]
    t = y[te] == 1; miss = t & (p[te] < 0.5)
    rows.append(dict(thuoc=d, R=int(t.sum()), bo_sot=int(miss.sum())))
R = pd.DataFrame(rows)
print(R.to_string(index=False), "| gop", int(R.bo_sot.sum()), "tren", int(R.R.sum()))
