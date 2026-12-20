"""Dot BR: muc phat thoi ky o cho cat bang nhau, tren ba cau hinh chua ai do theo cach ay (dem thu muoi bon).

  /c/Python313/python.exe code/gr1_era/part_br.py > results/gr1_era_20261208/part_br_console.txt

Moi dinh nghia chep tu results/gr1_era_20261208/PREREGISTRATION_BR.md. Mo hinh, C va phep chia chep tu
part_bn.py (noi bo) va part_bo.py (ngoai cohort). Diem tung bo gen va du doan CV trong thoi ky huan luyen
duoc luu vao br_diem.pkl cho dot BS.
"""
import sys
import time
import warnings
from pathlib import Path

import numpy as np
import pandas as pd
from sklearn.linear_model import LogisticRegression

warnings.filterwarnings("ignore")
ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "results/gr1_era_20261208"
sys.path.insert(0, str(ROOT / "code/gr1_catalog")); sys.path.insert(0, str(ROOT / "code/gr1_residual"))
import cat as K     # noqa: E402
import common as C  # noqa: E402

K.utf8()
T0 = time.time()
CS = [0.01, 0.03, 0.1, 0.3, 1.0, 3.0, 10.0]
HAT = [20261208, 1, 2]

# ---------------------------------------------------------------- du lieu
s, Xacc, _ = C.load()
Xfam, Yi, _, _ = K.load_internal()
Yi = Yi.reindex(s.index)
old_i = s.year.to_numpy() <= 2016
Mi = Xacc[:, C.band(Xacc)]
print(f"noi bo: {len(s)} bo gen, {Mi.shape[1]} cot | K.PRIMARY = {list(K.PRIMARY)}")

D9 = [d for d in K.DRUGS if d != "CIP"]
Xe, Ye, sv = K.load_external()
meta = pd.read_csv(ROOT / "results/seqgraph_data/external_meta.csv", dtype=str).set_index("Unnamed: 0")
yr = pd.to_numeric(meta.year.reindex(Xe.index), errors="coerce")
giu = yr.notna().to_numpy()
Xe_m = Xe[giu].to_numpy().astype(float); Ye_q = Ye[giu]
cut = float(np.median(yr[giu])); old_e = (yr[giu] <= cut).to_numpy()
print(f"ngoai: {int(giu.sum())} bo gen co nam, cat o {cut:g}: cu {int(old_e.sum())}, moi {int((~old_e).sum())} | thuoc {D9}")


def f1(t, p):
    tp = int((t & p).sum()); fn = int((t & ~p).sum()); fp = int((~t & p).sum())
    return 2 * tp / max(2 * tp + fn + fp, 1)


def fit(X, phat, c, tr, y):
    if len(np.unique(y[tr])) < 2:
        return None
    return LogisticRegression(max_iter=5000, solver="liblinear", penalty=phat, C=c,
                              random_state=0).fit(X[tr], y[tr])


def chon_C(X, phat, tr, y, hat=20261213):
    perm = np.random.default_rng(hat).permutation(tr)
    best, arg = -1.0, 1.0
    for c in CS:
        pr = np.full(len(y), np.nan)
        for f_ in range(5):
            te = perm[f_::5]
            m = fit(X, phat, c, np.setdiff1d(tr, te), y)
            pr[te] = m.predict_proba(X[te])[:, 1] if m else float(y[tr].mean())
        v = f1(y[tr] == 1, pr[tr] >= 0.5)
        if v > best + 1e-12:
            best, arg = v, c
    return arg


def cv_trong(X, phat, c, tr, y, hat=20261214):
    """du doan CV 5 phan BEN TRONG thoi ky huan luyen, cho Platt o dot BS"""
    perm = np.random.default_rng(hat).permutation(tr)
    pr = np.full(len(y), np.nan)
    for f_ in range(5):
        te = perm[f_::5]
        m = fit(X, phat, c, np.setdiff1d(tr, te), y)
        pr[te] = m.predict_proba(X[te])[:, 1] if m else float(y[tr].mean())
    return pr[tr]


def fn_ky_vong(p, t, k):
    """goi khang dung k diem cao nhat; nhom diem hoa vat qua cho cat duoc goi theo ti phan (pha hoa ngau nhien).
    Tra ve (bo sot ky vong, bao nham ky vong)."""
    n = len(p); k = int(min(max(k, 0), n))
    if k == 0:
        return float(t.sum()), 0.0
    srt = np.sort(p)[::-1]; s_k = srt[k - 1]
    above = p > s_k; tie = p == s_k
    frac = (k - int(above.sum())) / int(tie.sum())
    called_tp = (t & above).sum() + frac * (t & tie).sum()
    called_fp = (~t & above).sum() + frac * (~t & tie).sum()
    return float(t.sum() - called_tp), float(called_fp)


CAUHINH = [("noi bo, accessory, L1 chon C", Mi, Yi, old_i, list(K.PRIMARY), "l1"),
           ("ngoai, 30 cot, L2 C=1", Xe_m, Ye_q, old_e, D9, "l2"),
           ("ngoai, 30 cot, L1 chon C", Xe_m, Ye_q, old_e, D9, "l1")]
rows, luu = [], []
for ten, X, Yd, old, drugs, phat in CAUHINH:
    for d in drugs:
        yv = Yd[d]; ok = yv.notna().to_numpy()
        y = np.where(ok, yv.to_numpy(), 0).astype(int)
        idx = np.where(ok)[0]
        for e, m_ in (("cu", old), ("moi", ~old)):
            te = np.where(ok & m_)[0]; tr = np.where(ok & ~m_)[0]
            t = y[te] == 1; R = int(t.sum())
            c = 1.0 if (phat == "l2") else chon_C(X, "l1", tr, y)
            m = fit(X, phat, c, tr, y)
            pk = m.predict_proba(X[te])[:, 1] if m else np.full(len(te), float(y[tr].mean()))
            acc = []
            for h in HAT:
                perm = np.random.default_rng(h).permutation(idx)
                pr = np.full(len(y), np.nan)
                for f_ in range(5):
                    tef = perm[f_::5]
                    mm = fit(X, phat, c, np.setdiff1d(idx, tef), y)
                    pr[tef] = mm.predict_proba(X[tef])[:, 1] if mm else float(y[idx].mean())
                acc.append(pr[te])
            pn = np.mean(acc, axis=0)
            fnk_q, fpk_q = fn_ky_vong(pk, t, R)
            fnn_q, fpn_q = fn_ky_vong(pn, t, R)
            rows.append(dict(cau_hinh=ten, thuoc=d, thoi_ky=e, C=c, n=len(te), R=R,
                             FNk05=int((t & (pk < .5)).sum()), FPk05=int((~t & (pk >= .5)).sum()),
                             FNn05=int((t & (pn < .5)).sum()), FPn05=int((~t & (pn >= .5)).sum()),
                             FNk_q=fnk_q, FNn_q=fnn_q,
                             so_diem_khac_kt=int(len(np.unique(pk)))))
            luu.append(dict(cau_hinh=ten, thuoc=d, thoi_ky=e, C=c, phat=phat, y_te=y[te], pk=pk, pn=pn,
                            y_tr=y[tr], pcv=cv_trong(X, phat, c, tr, y)))
        print(f"   ... {ten} | {d} xong, {time.time()-T0:.0f}s", flush=True)
S = pd.DataFrame(rows)
S.to_csv(OUT / "br_cho_cat_bang_nhau.csv", index=False)
pd.to_pickle(luu, OUT / "br_diem.pkl")

# ---------------------------------------------------------------- kiem nhat quan voi BN va BO
print("\n" + "=" * 30, "kiem nhat quan o nguong 0,5 voi bang tren dia")
bn = pd.read_csv(OUT / "bn_bon_khong_gian.csv")
bn = bn[(bn.kg == "(a) accessory") & (bn.phat == "l1")].set_index(["thuoc", "thoi_ky"])
bo = pd.read_csv(ROOT / "results/gr1_catalog_20261208/bo_thoi_ky_ngoai.csv")
lech = 0
for _, r in S.iterrows():
    if r.cau_hinh.startswith("noi bo"):
        b = bn.loc[(r.thuoc, r.thoi_ky)]
        ok_ = (b.FN_kt == r.FNk05) and (b.FN_nn == r.FNn05) and (b.FP_kt == r.FPk05) and (b.C == r.C)
    else:
        moc = "mo hinh L2 C=1" if "L2" in r.cau_hinh else "mo hinh L1 chon C"
        q = bo[(bo.moc == moc) & (bo.thuoc == r.thuoc) & (bo.thoi_ky == r.thoi_ky)].set_index("nhanh")
        ok_ = (q.at["khac thoi ky", "FN"] == r.FNk05) and (q.at["khac thoi ky", "FP"] == r.FPk05) and \
              (q.at["ngau nhien", "FN"] == r.FNn05) and (q.at["ngau nhien", "FP"] == r.FPn05)
    if not ok_:
        lech += 1
        print("  LECH:", r.cau_hinh, r.thuoc, r.thoi_ky)
print(f"  so o lech: {lech} tren {len(S)}")

# ---------------------------------------------------------------- bang
print("\n" + "=" * 30, "sau o cau hinh nhan chieu")
G = S.groupby(["cau_hinh", "thoi_ky"]).sum(numeric_only=True)
G["phat05"] = (G.FNk05 - G.FNn05) / G.R
G["phat_q"] = (G.FNk_q - G.FNn_q) / G.R
G["tong_loi_05"] = (G.FNk05 + G.FPk05) - (G.FNn05 + G.FPn05)
print(G[["R", "FNk05", "FPk05", "FNn05", "FPn05", "FNk_q", "FNn_q", "phat05", "phat_q", "tong_loi_05"]].round(4).to_string())
G.round(4).to_csv(OUT / "br_sau_o.csv")

print("\n" + "=" * 30, "muc phat o cho cat bang nhau theo tung thuoc")
S["phat_q"] = (S.FNk_q - S.FNn_q) / S.R.clip(lower=1)
print(S.pivot_table(index=["cau_hinh", "thuoc"], columns="thoi_ky", values="phat_q").round(4).to_string())

# ---------------------------------------------------------------- cham
print("\n" + "=" * 30, "cham du doan")
L1i = "noi bo, accessory, L1 chon C"
a, b = float(G.loc[(L1i, "cu"), "phat_q"]), float(G.loc[(L1i, "moi"), "phat_q"])
print(f"BR1 du doan: L1 noi bo, hai chieu cach nhau duoi 0,03 o cho cat bang nhau -> cu {a:+.4f}, moi {b:+.4f}, "
      f"cach {abs(a-b):.4f} (o 0,5 cach {abs(G.loc[(L1i,'cu'),'phat05']-G.loc[(L1i,'moi'),'phat05']):.4f}) -> "
      f"{'dat' if abs(a-b) < 0.03 else 'TRUOT'}")
ext = G.loc[[i for i in G.index if i[0].startswith("ngoai")], "phat_q"]
print(f"BR2 du doan: ngoai, ca bon o trong 0..0,04 -> {ext.round(4).to_dict()} -> "
      f"{'dat' if ((ext >= 0) & (ext <= 0.04)).all() else 'TRUOT'}")
npos = int((G.phat_q > 0).sum())
print(f"BR3 du doan: duong o it nhat 5 tren 6 -> {npos} tren {len(G)} -> {'dat' if npos >= 5 else 'TRUOT'}")
print(f"\nxong, {time.time()-T0:.0f}s")
