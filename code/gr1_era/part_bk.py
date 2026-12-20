"""Dot BK: mo hinh thua chon cot nao, va no co tim lai danh muc khong (dem thu muoi hai).

  python code/gr1_era/part_bk.py > results/gr1_era_20261208/part_bk_console.txt

Moi dinh nghia chep tu results/gr1_era_20261208/PREREGISTRATION_BK.md.
"""
import re
import sys
import warnings
from pathlib import Path
import numpy as np
import pandas as pd
from sklearn.linear_model import LogisticRegression

warnings.filterwarnings("ignore")
ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "results/gr1_era_20261208"
CAT = ROOT / "results/gr1_catalog_20261208"
sys.path.insert(0, str(ROOT / "code/gr1_catalog")); sys.path.insert(0, str(ROOT / "code/gr1_residual"))
import cat as K     # noqa: E402
import common as C  # noqa: E402

K.utf8()
s, Xacc, genes = C.load()
Xfam, Y, _, _ = K.load_internal()
Y = Y.reindex(s.index)
old = s.year.to_numpy() <= 2016
band = C.band(Xacc)
M = Xacc[:, band]
TEN = np.array([str(g) for g in genes])[band]
print(f"{len(s)} bo gen | cot accessory sau loc {M.shape[1]}")

B = pd.read_csv(CAT / "av_bang_allele.csv")
thuoc_of = {a: (set(t.split()) if isinstance(t, str) else set()) for a, t in zip(B.allele, B.thuoc)}
ALL_AMR = set(B.allele) | {"mdsA", "mdsB"}


def goc(x):
    return re.sub(r"-?\d+$", "", str(x))


GOC_AMR = {goc(a) for a in ALL_AMR}
co_che = {}
for d in K.PRIMARY:
    al = {a for a, t in thuoc_of.items() if d in t}
    g_ = {goc(a) for a in al}
    co_che[d] = np.array([(t in al) or (goc(t) in g_) for t in TEN])
    print(f"  cot co che cua {d}: {int(co_che[d].sum())} ({', '.join(TEN[co_che[d]][:12])})")
la_amr = np.array([(t in ALL_AMR) or (goc(t) in GOC_AMR) for t in TEN])
print(f"cot AMR bat ky: {int(la_amr.sum())}")

CH = pd.read_csv(OUT / "ay_chon_c.csv")
C_TT = {r.thuoc: r.C_trung_thuc for r in CH[(CH.phat == "l1") & (CH.thoi_ky == "cu")].itertuples()}


def khop(d, phat, tr=None):
    yv = Y[d]; ok = yv.notna().to_numpy()
    y = np.where(ok, yv.to_numpy(), 0).astype(int)
    idx = np.where(ok)[0] if tr is None else tr
    kw = dict(penalty="l2", C=1.0) if phat == "l2" else dict(penalty="l1", C=float(C_TT[d]))
    return LogisticRegression(max_iter=5000, solver="liblinear", random_state=0, **kw).fit(M[idx], y[idx]), ok, y


rows, chi_tiet = [], []
for d in K.PRIMARY:
    for phat in ("l1", "l2"):
        m, ok, y = khop(d, phat)
        w = m.coef_[0]
        nz = w != 0
        duong = w > 0
        top20 = np.argsort(-w)[:20]
        lon_nhat = int(np.argmax(w))
        rows.append(dict(thuoc=d, phat=phat, cot_khac_0=int(nz.sum()), cot_duong=int(duong.sum()),
                         co_che_duong=int((duong & co_che[d]).sum()), amr_duong=int((duong & la_amr).sum()),
                         ty_le_amr=float((nz & la_amr).sum() / max(nz.sum(), 1)),
                         co_che_trong_top20=int(co_che[d][top20].sum()),
                         cot_lon_nhat=TEN[lon_nhat], lon_nhat_la_co_che=bool(co_che[d][lon_nhat])))
        for i in top20[:10]:
            chi_tiet.append(dict(thuoc=d, phat=phat, cot=TEN[i], he_so=round(float(w[i]), 4),
                                 la_co_che=bool(co_che[d][i]), la_amr=bool(la_amr[i])))
S = pd.DataFrame(rows); D = pd.DataFrame(chi_tiet)
S.to_csv(OUT / "bk_chon_cot.csv", index=False); D.to_csv(OUT / "bk_top10.csv", index=False)
print("\n" + "=" * 30, "mo hinh chon gi")
print(S.to_string(index=False))
print("\n" + "=" * 30, "10 cot he so duong lon nhat moi thuoc")
for d in K.PRIMARY:
    for phat in ("l1", "l2"):
        q = D[(D.thuoc == d) & (D.phat == phat)]
        print(f"  {d} {phat}: " + ", ".join(f"{r.cot}{'*' if r.la_co_che else ''} {r.he_so:g}"
                                            for r in q.itertuples()))
print("  (dau sao la cot co che cua chinh thuoc ay)")

# ------------------------------------------------------------------ thieu hut diem
print("\n" + "=" * 30, "thieu hut diem: huan luyen o thoi ky moi, do o thoi ky cu")
th = []
for d in K.PRIMARY:
    for phat in ("l1", "l2"):
        yv = Y[d]; ok = yv.notna().to_numpy()
        y = np.where(ok, yv.to_numpy(), 0).astype(int)
        tr = np.where(ok & ~old)[0]; te = np.where(ok & old)[0]
        kw = dict(penalty="l2", C=1.0) if phat == "l2" else dict(penalty="l1", C=float(C_TT[d]))
        m = LogisticRegression(max_iter=5000, solver="liblinear", random_state=0, **kw).fit(M[tr], y[tr])
        w = m.coef_[0]; wp = np.where(w > 0, w, 0)
        diem = M[te] @ wp
        t = y[te] == 1
        p = m.predict_proba(M[te])[:, 1] >= 0.5
        bat = diem[t & p]; sot = diem[t & ~p]
        th.append(dict(thuoc=d, phat=phat, n_bat=len(bat), n_sot=len(sot),
                       tv_bat=round(float(np.median(bat)), 3) if len(bat) else np.nan,
                       tv_sot=round(float(np.median(sot)), 3) if len(sot) else np.nan,
                       ti_so=(round(float(np.median(sot) / np.median(bat)), 3)
                              if len(sot) and len(bat) and np.median(bat) else np.nan)))
T = pd.DataFrame(th)
T.to_csv(OUT / "bk_thieu_hut.csv", index=False)
print(T.to_string(index=False))
ts = T.groupby("phat").ti_so.mean()
print(f"ti so thieu hut trung binh: L1 {ts.get('l1', float('nan')):.3f} | L2 {ts.get('l2', float('nan')):.3f}")

# ------------------------------------------------------------------ cham du doan
print("\n" + "=" * 30, "cham du doan")
l1 = S[S.phat == "l1"].set_index("thuoc"); l2 = S[S.phat == "l2"].set_index("thuoc")
n1 = int(l1.lon_nhat_la_co_che.sum())
print(f"BK1 du doan: voi it nhat 5 tren 7 thuoc, cot he so duong lon nhat cua L1 la cot co che -> {n1} "
      f"({', '.join(f'{d} {l1.at[d, 'cot_lon_nhat']}' for d in K.PRIMARY)}) -> {'dat' if n1 >= 5 else 'TRUOT'}")
tv = float(l1.ty_le_amr.median())
print(f"BK2 du doan: trung vi ti le cot khac 0 cua L1 la cot AMR tu 0,10 -> {tv:.4f} -> "
      f"{'dat' if tv >= 0.10 else 'TRUOT'}")
a1, a2 = float(l1.co_che_trong_top20.mean()), float(l2.co_che_trong_top20.mean())
print(f"BK3 du doan: trong top 20, L1 chua nhieu cot co che hon L2 -> {a1:.3f} so voi {a2:.3f} -> "
      f"{'dat' if a1 > a2 else 'TRUOT'}")
r1 = float(T[T.phat == "l1"].ti_so.mean()); r2 = float(T[T.phat == "l2"].ti_so.mean())
print(f"BK4 du doan: ti so thieu hut cua L1 gan 1 hon cua L2 -> {r1:.3f} so voi {r2:.3f} -> "
      f"{'dat' if abs(r1 - 1) < abs(r2 - 1) else 'TRUOT'}")
tap = set()
for d in K.PRIMARY:
    m, _, _ = khop(d, "l1")
    tap |= set(TEN[(m.coef_[0] > 0) & co_che[d]])
print(f"BK5 du doan: tong so cot co che khac nhau L1 chon voi he so duong, trong khoang 5 toi 60 -> "
      f"{len(tap)} ({', '.join(sorted(tap)[:20])}) -> {'dat' if 5 <= len(tap) <= 60 else 'TRUOT'}")
n6 = int((l1.co_che_duong > 0).sum())
print(f"BK6 du doan: voi it nhat 5 tren 7 thuoc, L1 chon it nhat mot cot co che voi he so duong -> {n6} -> "
      f"{'dat' if n6 >= 5 else 'TRUOT'}")

# ================================================================== HAU NGHIEM (khong cham)
print("\n" + "=" * 30, "HAU NGHIEM, khong cham")
print("(a) so cot duong cua L2 moi thuoc (dot T bao 1.450 toi 2.120): " +
      ", ".join(f"{d} {int(l2.at[d, 'cot_duong'])}" for d in K.PRIMARY))
print("(b) so cot khac 0 cua L1 moi thuoc: " +
      ", ".join(f"{d} {int(l1.at[d, 'cot_khac_0'])}" for d in K.PRIMARY))
print("(c) cot co che co he so DUONG cua L1, liet ke day du:")
for d in K.PRIMARY:
    m, _, _ = khop(d, "l1")
    cc = TEN[(m.coef_[0] > 0) & co_che[d]]
    print(f"   {d}: {', '.join(cc) if len(cc) else 'khong cot nao'}")
print("(d) cot co che co he so AM cua L1 (neu co), la dau hieu dang ngai:")
for d in K.PRIMARY:
    m, _, _ = khop(d, "l1")
    cc = TEN[(m.coef_[0] < 0) & co_che[d]]
    if len(cc):
        print(f"   {d}: {', '.join(cc)}")

# ================================================================== PHAT HIEN HAU NGHIEM (khong cham)
print("\n" + "=" * 30, "PHAT HIEN HAU NGHIEM: khong gian accessory KHONG CO cot beta lactamase")
TOAN = np.array([str(g) for g in genes])
bla_toan = [t for t in TOAN if "bla" in t.lower()]
print(f"ca 18.125 cot accessory co dung {len(bla_toan)} cot beta lactamase: {bla_toan}")
for t in bla_toan:
    j = int(np.where(TOAN == t)[0][0])
    f = float(Xacc[:, j].mean())
    print(f"   {t}: tan suat {f:.5f} ({int(Xacc[:, j].sum())} tren {len(s)} bo gen) | trong 4.073 cot loc: "
          f"{'co' if j in set(band.tolist()) else 'KHONG (bi loc tan suat loai)'}")
print("Nghia la voi AMP, AUG, AXO va FOX, mo hinh KHONG CO mot cot co che nao de nhin. No buoc phai doan")
print("khang beta lactam qua cac cot di kem: merT va merA (khang thuy ngan, danh dau plasmid), cac ma")
print("locus khong ten. Xuong song plasmid thi doi giua hai thoi ky, con co che thi khong.")

print("\n" + "=" * 30, "muc phat thoi ky theo thuoc, tach theo co cot co che hay khong")
co_cot = {d: int(co_che[d].sum()) for d in K.PRIMARY}
rows2 = []
for d in K.PRIMARY:
    yv = Y[d]; ok = yv.notna().to_numpy()
    y = np.where(ok, yv.to_numpy(), 0).astype(int)
    idx = np.where(ok)[0]
    te = np.where(ok & old)[0]; tr = np.where(ok & ~old)[0]
    mk = LogisticRegression(max_iter=5000, solver="liblinear", random_state=0,
                            penalty="l2", C=1.0).fit(M[tr], y[tr])
    pk = mk.predict_proba(M[te])[:, 1]
    rng = np.random.default_rng(20261208)
    perm = rng.permutation(idx); pr = np.full(len(y), np.nan)
    for f_ in range(5):
        tef = perm[f_::5]
        mm = LogisticRegression(max_iter=5000, solver="liblinear", random_state=0,
                                penalty="l2", C=1.0).fit(M[np.setdiff1d(idx, tef)], y[np.setdiff1d(idx, tef)])
        pr[tef] = mm.predict_proba(M[tef])[:, 1]
    t = y[te] == 1
    bs_kt = float((t & (pk < 0.5)).sum() / max(t.sum(), 1))
    bs_nn = float((t & (pr[te] < 0.5)).sum() / max(t.sum(), 1))
    rows2.append(dict(thuoc=d, cot_co_che=co_cot[d], R=int(t.sum()), bo_sot_ngau_nhien=round(bs_nn, 4),
                      bo_sot_khac_thoi_ky=round(bs_kt, 4), muc_phat=round(bs_kt - bs_nn, 4)))
P2 = pd.DataFrame(rows2)
P2.to_csv(OUT / "bk_phat_theo_thuoc.csv", index=False)
print(P2.to_string(index=False))
co = P2[P2.cot_co_che > 0]; khong = P2[P2.cot_co_che == 0]
print(f"\nthuoc CO cot co che trong ma tran ({', '.join(co.thuoc)}): muc phat trung binh "
      f"{co.muc_phat.mean():+.4f}")
print(f"thuoc KHONG co cot co che ({', '.join(khong.thuoc)}): muc phat trung binh {khong.muc_phat.mean():+.4f}")
print("Day la quan sat hau nghiem, khong chot truoc, va chi bay thuoc nen khong co y nghia thong ke.")
print("Nhung no la lan dau du an co mot loi giai thich CO CHE cho muc phat thoi ky, sau bon gia thuyet chet.")
