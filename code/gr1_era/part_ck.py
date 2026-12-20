"""Dot CK: chuong bao khong can nhan can bao nhieu bo gen, va co keu dung o tung nam khong (dem thu hai muoi).

  /c/Python313/python.exe code/gr1_era/part_ck.py > results/gr1_era_20261208/part_ck_console.txt

Moi dinh nghia chep tu results/gr1_era_20261208/PREREGISTRATION_CK.md. Phan dung lai bat dong chep tu part_by.py
(dot BY), roi doi chieu so dem voi by_chuong_bao.csv truoc khi dung.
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
import cat as K     # noqa: E402
import common as C  # noqa: E402

K.utf8()
s, Xacc, _ = C.load()
Xfam, Y, _, _ = K.load_internal()
Xfam = Xfam.reindex(s.index); Y = Y.reindex(s.index)
old = s.year.to_numpy() <= 2016
yr = s.year.to_numpy()
M = Xacc[:, C.band(Xacc)]
XE = np.column_stack([M, Xfam.to_numpy().astype(float)])
Xe, Ye, _ = K.load_external()
CAT = K.revise(K.audit(Xe, Ye, K.CN.FAM_DRUG), K.CN.FAM_DRUG)
DR = list(K.PRIMARY)
LUAT = {d: K.rule_pred(Xfam, CAT, d) for d in DR}
N = len(s)


def fit(X, c, tr, y):
    return LogisticRegression(max_iter=5000, solver="liblinear", penalty="l1", C=c, random_state=0).fit(X[tr], y[tr])


def cv_trong(X, c, tr, y, hat=20261214):
    perm = np.random.default_rng(hat).permutation(tr)
    pr = np.full(len(y), np.nan)
    for f_ in range(5):
        te = perm[f_::5]
        pr[te] = fit(X, c, np.setdiff1d(tr, te), y).predict_proba(X[te])[:, 1]
    return pr[tr]


# ma tran bat dong o noi trien khai (bo gen x thuoc), NaN o o khong nhan; dem nen gop
BD = {k: np.full((N, len(DR)), np.nan) for k in ("(a)", "(e)")}
NEN = {k: [0, 0] for k in BD}
for r in pd.read_pickle(OUT / "br_diem.pkl"):
    if not r["cau_hinh"].startswith("noi bo") or r["thoi_ky"] != "moi":
        continue
    d = r["thuoc"]; j = DR.index(d)
    ok = Y[d].notna().to_numpy()
    te = np.where(ok & ~old)[0]; tr = np.where(ok & old)[0]
    assert len(te) == len(r["pk"]) and len(tr) == len(r["pcv"])
    BD["(a)"][te, j] = ((r["pk"] >= .5) != LUAT[d][te]).astype(float)
    NEN["(a)"][0] += int(((r["pcv"] >= .5) != LUAT[d][tr]).sum()); NEN["(a)"][1] += len(tr)
BTt = pd.read_csv(OUT / "bt_ba_khong_gian.csv")
for d in DR:
    j = DR.index(d)
    yv = Y[d]; ok = yv.notna().to_numpy()
    y = np.where(ok, yv.to_numpy(), 0).astype(int)
    te = np.where(ok & ~old)[0]; tr = np.where(ok & old)[0]
    c = float(BTt[(BTt.khong_gian == "(e) accessory cong 30 ho") & (BTt.thuoc == d) & (BTt.thoi_ky == "moi")].C.iloc[0])
    pk = fit(XE, c, tr, y).predict_proba(XE[te])[:, 1]
    pcv = cv_trong(XE, c, tr, y)
    BD["(e)"][te, j] = ((pk >= .5) != LUAT[d][te]).astype(float)
    NEN["(e)"][0] += int(((pcv >= .5) != LUAT[d][tr]).sum()); NEN["(e)"][1] += len(tr)

# doi chieu voi dot BY
by = pd.read_csv(OUT / "by_chuong_bao.csv")
for k in BD:
    q = by[(by.khong_gian == k) & (by.thoi_ky == "moi")]
    assert int(q.bd_nen.sum()) == NEN[k][0] and int(q.n_tr.sum()) == NEN[k][1], (k, NEN[k])
    assert int(q.bd_trien_khai.sum()) == int(np.nansum(BD[k])) and int(q.n_te.sum()) == int((~np.isnan(BD[k])).sum())
print("khop dot BY:", {k: dict(nen=NEN[k], trien_khai=[int(np.nansum(BD[k])), int((~np.isnan(BD[k])).sum())]) for k in BD})
nen = {k: NEN[k][0] / NEN[k][1] for k in BD}
print("muc nen:", {k: round(v, 5) for k, v in nen.items()})

moi = np.where(~old)[0]
bd_g = {k: np.nansum(BD[k][moi], axis=1) for k in BD}            # so o bat dong moi bo gen
o_g = {k: (~np.isnan(BD[k][moi])).sum(axis=1) for k in BD}         # so o co nhan moi bo gen
rows = []
for y_ in sorted(set(yr[moi])):
    m = yr[moi] == y_
    for k in BD:
        ts = bd_g[k][m].sum() / o_g[k][m].sum() / nen[k]
        rows.append(dict(cau_hinh=k, nam=int(y_), bo_gen=int(m.sum()), o=int(o_g[k][m].sum()), bat_dong=int(bd_g[k][m].sum()),
                         ti_so=ts, keu=int(ts >= 1.5)))
for k in BD:
    rows.append(dict(cau_hinh=k, nam=0, bo_gen=len(moi), o=int(o_g[k].sum()), bat_dong=int(bd_g[k].sum()),
                     ti_so=bd_g[k].sum() / o_g[k].sum() / nen[k], keu=-1))
TN = pd.DataFrame(rows)
TN.round(4).to_csv(OUT / "ck_theo_nam.csv", index=False)
pd.set_option("display.width", 200)
print("\ntheo nam (nam 0 la ca thoi ky moi):\n" + TN.round(4).to_string(index=False))

rng = np.random.default_rng(20261220)
NS = [25, 50, 100, 200, 400]
rs = []
for n in NS:
    for k in BD:
        ts = np.empty(4000)
        for b in range(4000):
            ix = rng.choice(len(moi), size=n, replace=False)
            ts[b] = bd_g[k][ix].sum() / o_g[k][ix].sum() / nen[k]
        rs.append(dict(n=n, cau_hinh=k, xac_suat_keu=float((ts >= 1.5).mean()), ti_so_trung_vi=float(np.median(ts)),
                       phan_vi_10=float(np.quantile(ts, .1)), phan_vi_90=float(np.quantile(ts, .9))))
TS = pd.DataFrame(rs)
TS.round(4).to_csv(OUT / "ck_co_mau.csv", index=False)
print("\ntheo co mau:\n" + TS.round(4).to_string(index=False))

print("\n" + "=" * 30, "cham du doan")
ka = int(TN[(TN.cau_hinh == "(a)") & (TN.nam > 0)].keu.sum()); ke = int(TN[(TN.cau_hinh == "(e)") & (TN.nam > 0)].keu.sum())
P = TS.set_index(["n", "cau_hinh"]).xac_suat_keu
print(f"CK1 du doan: (a) keu it nhat 3 tren 6 nam -> {ka}/6 -> {'dat' if ka >= 3 else 'TRUOT'}")
print(f"CK2 du doan: (e) keu nhieu nhat 1 tren 6 nam -> {ke}/6 -> {'dat' if ke <= 1 else 'TRUOT'}")
a100, e100 = P[(100, "(a)")], P[(100, "(e)")]
print(f"CK3 du doan: 100 bo gen, (a) it nhat 0,6 va (e) nhieu nhat 0,2 -> {a100:.4f}, {e100:.4f} -> "
      f"{'dat' if a100 >= 0.6 and e100 <= 0.2 else 'TRUOT'}")
a200 = P[(200, "(a)")]
print(f"CK4 du doan: 200 bo gen, (a) duoi 0,8 -> {a200:.4f} -> {'dat' if a200 < 0.8 else 'TRUOT'}")

# ------------------------------------------------------------------ phan lam sau, khong phai du doan
# Ti so co dinh 1,5 o (e) rat on vi muc nen chi la 11 o tren 3.126. Thu mot chuong dung phep Fisher mot phia (nen so voi mau),
# p duoi 0,05, cung cac lan rut nhung hat rieng, de khong dong vao so cua phan chot truoc.
from scipy.stats import fisher_exact  # noqa: E402

print("\n" + "=" * 30, "LAM SAU: chuong theo phep Fisher mot phia, p duoi 0,05")
rng2 = np.random.default_rng(20261221)
rf = []
for y_ in sorted(set(yr[moi])):
    m = yr[moi] == y_
    for k in BD:
        x = int(bd_g[k][m].sum()); mm = int(o_g[k][m].sum())
        p = fisher_exact([[x, mm - x], [NEN[k][0], NEN[k][1] - NEN[k][0]]], alternative="greater")[1]
        rf.append(dict(kieu="nam", n=int(y_), cau_hinh=k, gia_tri=p, keu=int(p < 0.05)))
for n in NS:
    for k in BD:
        hit = 0
        for b in range(2000):
            ix = rng2.choice(len(moi), size=n, replace=False)
            x = int(bd_g[k][ix].sum()); mm = int(o_g[k][ix].sum())
            hit += fisher_exact([[x, mm - x], [NEN[k][0], NEN[k][1] - NEN[k][0]]], alternative="greater")[1] < 0.05
        rf.append(dict(kieu="co mau", n=n, cau_hinh=k, gia_tri=hit / 2000, keu=-1))
RF = pd.DataFrame(rf)
RF.round(4).to_csv(OUT / "ck_lam_sau_fisher.csv", index=False)
print("theo nam (gia_tri la p):\n" + RF[RF.kieu == "nam"].pivot_table(index="n", columns="cau_hinh", values="gia_tri").round(4).to_string())
print("theo co mau (gia_tri la xac suat keu):\n" + RF[RF.kieu == "co mau"].pivot_table(index="n", columns="cau_hinh", values="gia_tri").round(4).to_string())

# ------------------------------------------------------------------ lam sau thu hai (sau phan bien doc lap, dem thu hai muoi)
# Phan co mau o tren rut khong hoan lai tu chi 713 bo gen, nen o 400 bo gen da rut 56 phan tram kho va do nhay bi thoi phong
# (o 713 thi chuong keu chac chan). Mot lo that la bo gen moi: rut CO hoan lai tu cung phan bo theo bo gen, hat rieng.
print("\n" + "=" * 30, "LAM SAU THU HAI: lo moi, rut co hoan lai")
rng3 = np.random.default_rng(20261224)
r3 = []
for n in [100, 200, 400, 800, 1500, 3000]:
    for k in BD:
        ts = np.empty(4000); fz = 0
        for b in range(4000):
            ix = rng3.integers(0, len(moi), n)
            x = int(bd_g[k][ix].sum()); mm = int(o_g[k][ix].sum())
            ts[b] = x / mm / nen[k]
            if b < 1000:
                fz += fisher_exact([[x, mm - x], [NEN[k][0], NEN[k][1] - NEN[k][0]]], alternative="greater")[1] < 0.05
        r3.append(dict(n=n, cau_hinh=k, ti_so_keu=float((ts >= 1.5).mean()), fisher_keu=fz / 1000))
R3 = pd.DataFrame(r3)
R3.round(4).to_csv(OUT / "ck_lam_sau_co_hoan_lai.csv", index=False)
print(R3.pivot_table(index="n", columns="cau_hinh", values=["ti_so_keu", "fisher_keu"]).round(3).to_string())
