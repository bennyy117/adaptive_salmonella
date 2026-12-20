"""Dot R: co phai mo hinh nhieu chieu chi dang nho dong khong.

  python code/gr1_era/part_r.py > results/gr1_era_20261208/part_r_console.txt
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
rng = np.random.default_rng(20261208)
s, Xacc, _ = C.load()
Xfam, Y, _, _ = K.load_internal()
Xfam = Xfam.reindex(s.index); Y = Y.reindex(s.index)
era = np.where(s.year.values <= 2016, "cu", "moi")
band = C.band(Xacc)
Xe, Ye, _ = K.load_external()
cat_sua = K.revise(K.audit(Xe, Ye, K.CN.FAM_DRUG), K.CN.FAM_DRUG)
NOSHIFT = ["AUG", "AXO", "CHL", "FOX"]

L150 = pd.get_dummies(s.k150).to_numpy().astype(np.uint8)
L300 = pd.get_dummies(s.k300).to_numpy().astype(np.uint8)
print(f"{len(s)} bo gen | {s.k150.nunique()} cum K150 | {s.k300.nunique()} cum K300 | {len(band)} cot accessory")
print("co cum K150:", s.k150.value_counts().describe()[["mean", "50%", "max"]].round(1).to_dict())


def fit_predict(Xm, tr, te, y):
    if len(np.unique(y[tr])) < 2:
        return np.full(len(te), float(y[tr].mean()))
    return LogisticRegression(C=1.0, max_iter=3000).fit(Xm[tr], y[tr]).predict_proba(Xm[te])[:, 1]


def branch(Xm, name):
    rows = []
    for d in K.PRIMARY:
        yv = Y[d]; ok = yv.notna().to_numpy()
        y = np.where(ok, yv.to_numpy(), 0).astype(int)
        idx = np.where(ok)[0]
        p_rand = np.full(len(y), np.nan)
        perm = rng.permutation(idx)
        for f in range(5):
            te = perm[f::5]
            p_rand[te] = fit_predict(Xm, np.setdiff1d(idx, te), te, y)
        for e in ("cu", "moi"):
            te = np.where(ok & (era == e))[0]
            tr = np.where(ok & (era != e))[0]
            if len(te) == 0 or y[te].sum() < 3:
                continue
            p_cross = fit_predict(Xm, tr, te, y)
            for b, p in (("ngau nhien", p_rand[te]), ("khac thoi ky", p_cross)):
                t = y[te] == 1; pred = p >= 0.5
                tp = int((t & pred).sum()); fn = int((t & ~pred).sum()); fp = int((~t & pred).sum())
                rows.append(dict(dac_trung=name, thuoc=d, thoi_ky=e, nhanh=b, R=int(t.sum()),
                                 FN=fn, FP=fp, TP=tp, bo_sot=fn / max(tp + fn, 1)))
    return pd.DataFrame(rows)


print("=" * 30, "R1 va R2")
A = pd.concat([branch(Xacc[:, band], "accessory 4.073 cot"), branch(L150, "chi dong K150"),
               branch(L300, "chi dong K300"), branch(Xfam.to_numpy(), "ho gene 30 cot")], ignore_index=True)
A.round(4).to_csv(OUT / "r_lineage_only.csv", index=False)
piv = A.pivot_table(index=["dac_trung", "nhanh"], columns="thoi_ky", values="bo_sot", aggfunc="mean").round(4)
order = ["accessory 4.073 cot", "chi dong K150", "chi dong K300", "ho gene 30 cot"]
print("bo sot trung binh 7 thuoc chinh:"); print(piv.reindex(order, level=0).to_string())
gop = A.groupby(["dac_trung", "nhanh", "thoi_ky"]).agg(R=("R", "sum"), FN=("FN", "sum"), FP=("FP", "sum"), TP=("TP", "sum"))
gop["bo_sot_gop"] = (gop.FN / gop.R).round(4)
gop["f1_gop"] = (2 * gop.TP / (2 * gop.TP + gop.FN + gop.FP)).round(4)
print("gop:"); print(gop.reindex(order, level=0).to_string())

acc_r = float(piv.loc[("accessory 4.073 cot", "ngau nhien")].mean())
lin_r = float(piv.loc[("chi dong K150", "ngau nhien")].mean())
print(f"R1 bo sot chia ngau nhien: accessory {acc_r:.4f} | chi dong K150 {lin_r:.4f} | "
      f"chenh {abs(lin_r - acc_r):.4f} -> {'dat' if abs(lin_r - acc_r) <= 0.05 else 'TRUOT'}")
gap_acc = float(piv.at[("accessory 4.073 cot", "khac thoi ky"), "cu"] - piv.at[("accessory 4.073 cot", "ngau nhien"), "cu"])
gap_lin = float(piv.at[("chi dong K150", "khac thoi ky"), "cu"] - piv.at[("chi dong K150", "ngau nhien"), "cu"])
print(f"R2 khoang cach o thoi ky cu: accessory {gap_acc:+.4f} | chi dong {gap_lin:+.4f} -> "
      f"{'dat' if gap_lin >= gap_acc else 'TRUOT'}")

print("=" * 30, "R3 dong mang khang co thay doi giua hai thoi ky khong")
rows = []
for d in K.DRUGS:
    yv = Y[d]; ok = yv.notna().to_numpy()
    y = (np.where(ok, yv.to_numpy(), 0) == 1) & ok
    for kname, kcol in (("K150", s.k150.values), ("K300", s.k300.values)):
        r_cu = set(kcol[y & (era == "cu")]); r_moi = set(kcol[y & (era == "moi")])
        n_cu = int((y & (era == "cu")).sum())
        if n_cu == 0:
            continue
        orphan = int(sum(1 for c in kcol[y & (era == "cu")] if c not in r_moi))
        rows.append(dict(thuoc=d, cum=kname, R_cu=n_cu, R_moi=int((y & (era == "moi")).sum()),
                         dong_cu=len(r_cu), dong_moi=len(r_moi), dong_chung=len(r_cu & r_moi),
                         R_cu_khong_co_dong_o_moi=orphan, ti_le=orphan / n_cu))
R = pd.DataFrame(rows)
print(R.round(4).to_string(index=False)); R.round(4).to_csv(OUT / "r3_lineage_turnover.csv", index=False)
m = R[(R.cum == "K150") & R.thuoc.isin(NOSHIFT)].ti_le.mean()
print(f"R3 bon thuoc khong chenh ti le khang ({NOSHIFT}), K150: trung binh {m:.4f} -> "
      f"{'dat' if m >= 0.25 else 'TRUOT'}")
m3 = R[(R.cum == "K300") & R.thuoc.isin(NOSHIFT)].ti_le.mean()
print(f"   doi chieu K300: {m3:.4f}")
print(f"   bay thuoc chinh, K150: {R[(R.cum == 'K150') & R.thuoc.isin(K.PRIMARY)].ti_le.mean():.4f}")
