"""Dot AJ: biet truoc khi trien khai rang mo hinh se sup, ma khong can nhan nao.

  python code/gr1_era/part_aj.py > results/gr1_era_20261208/part_aj_console.txt

Dung lai phep chia cua dot AG (trong tung serovar, o trung vi nam cua chinh no), nhung ghi them
bon dau hieu chi doc TAP HUAN LUYEN. Moi dinh nghia chep tu PREREGISTRATION_AJ.md.
"""
import sys
import warnings
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.stats import spearmanr
from sklearn.linear_model import LogisticRegression

warnings.filterwarnings("ignore")
ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "results/gr1_era_20261208"
sys.path.insert(0, str(ROOT / "code/gr1_catalog"))
sys.path.insert(0, str(ROOT / "code/gr1_residual"))
import cat as K    # noqa: E402
import common as C  # noqa: E402

K.utf8()
N_MIN_NUA, N_MIN_R = 80, 10
KS = [5, 10, 20, 50]
K_CHOT = 10
PENS = {"L2": dict(penalty="l2", C=1.0, max_iter=3000, random_state=0),
        "L1": dict(penalty="l1", C=1.0, solver="liblinear", random_state=0)}

X, Y, serovar = K.load_external()
cat_sua = K.revise(K.audit(X, Y, K.CN.FAM_DRUG), K.CN.FAM_DRUG)
meta = pd.read_csv(ROOT / "results/seqgraph_data/external_meta.csv", dtype=str).set_index("Unnamed: 0")
year = pd.to_numeric(meta.year, errors="coerce").reindex(X.index)
print(f"{len(X)} bo gen ngoai | co nam {int(year.notna().sum())}")

halves = {}
for sv in sorted(serovar.dropna().unique()):
    ix = serovar.index[(serovar == sv) & year.notna()]
    if len(ix) < 2 * N_MIN_NUA:
        continue
    med = float(np.median(year[ix]))
    som, muon = ix[year[ix] <= med], ix[year[ix] > med]
    if min(len(som), len(muon)) >= N_MIN_NUA:
        halves[sv] = (som, muon)
print(f"{len(halves)} serovar du dieu kien: {list(halves)}")

rows = []
for pen, kw in PENS.items():
    for sv, (som, muon) in halves.items():
        for dirn, (tr_ix, te_ix) in (("huan muon kiem som", (muon, som)),
                                     ("huan som kiem muon", (som, muon))):
            for d in K.PRIMARY:
                y_all = Y[d].dropna()
                te = y_all.index.intersection(te_ix); tr = y_all.index.intersection(tr_ix)
                yte = y_all.loc[te].astype(int).to_numpy()
                ytr = y_all.loc[tr].astype(int).to_numpy()
                if yte.sum() < N_MIN_R or (1 - yte).sum() < N_MIN_R:
                    continue
                if len(np.unique(ytr)) < 2 or len(tr) < 50:
                    continue
                p = LogisticRegression(**kw).fit(X.loc[tr], ytr).predict_proba(X.loc[te])[:, 1]
                r = K.rule_pred(X.loc[te], cat_sua, d)
                t = yte == 1
                ynam = year.reindex(tr).dropna()
                dem = ynam.value_counts()
                rows.append(dict(phat=pen, serovar=sv, chieu=dirn, thuoc=d,
                                 n_tr=len(tr), n_te=len(te), R=int(t.sum()),
                                 n_duong=int(ytr.sum()),
                                 ti_le_huan=round(float(ytr.mean()), 4),
                                 so_nam=int(ynam.nunique()),
                                 phan_nam_lon=round(float(dem.max() / dem.sum()), 4),
                                 ti_le_kiem=round(float(t.mean()), 4),
                                 FN_mh=int((t & (p < .5)).sum()),
                                 FN_luat=int((t & ~r).sum()),
                                 FP_mh=int(((~t) & (p >= .5)).sum()),
                                 FP_luat=int(((~t) & r).sum())))
A = pd.DataFrame(rows)
A["bo_sot_mh"] = (A.FN_mh / A.R).round(4)
A["bo_sot_luat"] = (A.FN_luat / A.R).round(4)
A.to_csv(OUT / "aj_dau_hieu.csv", index=False)
L2 = A[A.phat == "L2"].reset_index(drop=True)
print(f"\n{len(L2)} o moi hinh phat")
print(L2[["serovar", "chieu", "thuoc", "n_tr", "n_duong", "ti_le_huan", "so_nam",
          "phan_nam_lon", "R", "ti_le_kiem", "bo_sot_mh", "bo_sot_luat"]].to_string(index=False))

# ---------------------------------------------------------------- AJ1
print("\n" + "=" * 30, "AJ1 so ca khang trong tap huan luyen co doc duoc khong")
rng = np.random.default_rng(20261208)
for col in ("n_duong", "ti_le_huan", "so_nam", "phan_nam_lon"):
    rho = float(spearmanr(L2[col], L2.bo_sot_mh).statistic)
    bs = []
    for _ in range(2000):
        i = rng.integers(0, len(L2), len(L2))
        if L2[col].to_numpy()[i].std() > 0:
            bs.append(float(spearmanr(L2[col].to_numpy()[i], L2.bo_sot_mh.to_numpy()[i]).statistic))
    bs = np.array(bs)
    print(f"  {col:14s} Spearman {rho:+.4f} [{np.percentile(bs, 2.5):+.4f}; "
          f"{np.percentile(bs, 97.5):+.4f}]")
rho1 = float(spearmanr(L2.n_duong, L2.bo_sot_mh).statistic)
print(f"AJ1 du doan: n_duong tuong quan nghich tu am 0,5 -> {rho1:+.4f} -> "
      f"{'dat' if rho1 <= -0.5 else 'TRUOT'}")

# ---------------------------------------------------------------- AJ2 AJ3
print("\n" + "=" * 30, "AJ2 AJ3 luat canh bao: n_duong duoi k thi dung luat")
res = []
for pen in PENS:
    sub = A[A.phat == pen]
    R = int(sub.R.sum())
    mh = int(sub.FN_mh.sum()); lu = int(sub.FN_luat.sum())
    row = dict(phat=pen, R=R, luon_mh=mh, luon_luat=lu,
               luon_mh_ti=round(mh / R, 4), luon_luat_ti=round(lu / R, 4))
    for k in KS:
        no = sub.n_duong < k
        fn = int(sub.FN_luat[no].sum() + sub.FN_mh[~no].sum())
        row[f"canh_bao_k{k}"] = fn
        row[f"canh_bao_k{k}_ti"] = round(fn / R, 4)
        row[f"no_k{k}"] = int(no.sum())
    res.append(row)
RS = pd.DataFrame(res)
RS.to_csv(OUT / "aj_canh_bao.csv", index=False)
print(RS.to_string(index=False))
r2 = RS[RS.phat == "L2"].iloc[0]
print(f"AJ2 du doan: canh bao k=10 bo sot it hon luon dung mo hinh -> "
      f"{int(r2[f'canh_bao_k{K_CHOT}'])} so voi {int(r2.luon_mh)} o -> "
      f"{'dat' if r2[f'canh_bao_k{K_CHOT}'] < r2.luon_mh else 'TRUOT'}")
print(f"AJ3 du doan: canh bao k=10 van bo sot nhieu hon luon dung luat -> "
      f"{int(r2[f'canh_bao_k{K_CHOT}'])} so voi {int(r2.luon_luat)} o -> "
      f"{'dat' if r2[f'canh_bao_k{K_CHOT}'] > r2.luon_luat else 'TRUOT'}")

# ---------------------------------------------------------------- AJ4
print("\n" + "=" * 30, "AJ4 phan_nam_lon co them gi ngoai n_duong khong")
Z = L2[["n_duong", "phan_nam_lon"]].to_numpy(float)
Z = (Z - Z.mean(0)) / Z.std(0)
yv = L2.bo_sot_mh.to_numpy()
Zd = np.column_stack([np.ones(len(Z)), Z])
beta = np.linalg.lstsq(Zd, yv, rcond=None)[0]
bs = []
for _ in range(2000):
    i = rng.integers(0, len(Z), len(Z))
    try:
        bs.append(np.linalg.lstsq(Zd[i], yv[i], rcond=None)[0])
    except np.linalg.LinAlgError:
        pass
B = np.array(bs)
for j, nm in enumerate(["hang so", "n_duong", "phan_nam_lon"]):
    print(f"  {nm:14s} {beta[j]:+.4f} [{np.percentile(B[:, j], 2.5):+.4f}; "
          f"{np.percentile(B[:, j], 97.5):+.4f}]")
lo, hi = np.percentile(B[:, 2], 2.5), np.percentile(B[:, 2], 97.5)
print(f"AJ4 du doan: he so cua phan_nam_lon chua so khong -> [{lo:+.4f}; {hi:+.4f}] -> "
      f"{'dat' if lo <= 0 <= hi else 'TRUOT'}")

# ---------------------------------------------------------------- AJ5
print("\n" + "=" * 30, "AJ5 noi bo, luat canh bao co no lan nao khong")
s, Xacc, _ = C.load()
Xfam, Yi, _, _ = K.load_internal()
Yi = Yi.reindex(s.index)
old = s.year.values <= 2016
ir = []
for d in K.PRIMARY:
    yv = Yi[d]; ok = yv.notna().to_numpy()
    y = np.where(ok, yv.to_numpy(), 0).astype(int)
    for e, m_ in (("cu", old), ("moi", ~old)):
        tr = np.where(ok & ~m_)[0]
        ir.append(dict(thuoc=d, thoi_ky_kiem=e, n_tr=len(tr), n_duong=int(y[tr].sum()),
                       ti_le_huan=round(float(y[tr].mean()), 4)))
I = pd.DataFrame(ir)
print(I.to_string(index=False))
nho = int((I.n_duong < K_CHOT).sum())
print(f"AJ5 du doan: khong o noi bo nao co n_duong duoi 10 -> {nho} o -> "
      f"{'dat' if nho == 0 else 'TRUOT'}")

# ---------------------------------------------------------------- AJ6
nhoe = int((L2.n_duong < K_CHOT).sum())
print(f"\nAJ6 du doan: tu 2 o ngoai cohort co n_duong duoi 10 -> {nhoe} o -> "
      f"{'dat' if nhoe >= 2 else 'TRUOT'}")
if nhoe:
    print(L2[L2.n_duong < K_CHOT][["serovar", "chieu", "thuoc", "n_tr", "n_duong", "R",
                                   "ti_le_kiem", "bo_sot_mh", "bo_sot_luat"]].to_string(index=False))
