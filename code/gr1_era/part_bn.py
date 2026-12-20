"""Dot BN: them cot beta lactamase vao ma tran roi chay lai (dem thu muoi ba).

  python code/gr1_era/part_bn.py > results/gr1_era_20261208/part_bn_console.txt

Moi dinh nghia chep tu results/gr1_era_20261208/PREREGISTRATION_BN.md.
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
s, Xacc, genes = C.load()
Xfam, Y, _, _ = K.load_internal()
Xfam = Xfam.reindex(s.index); Y = Y.reindex(s.index)
old = s.year.to_numpy() <= 2016
M = Xacc[:, C.band(Xacc)]
BLA = [c for c in Xfam.columns if c.startswith("bla")]
print(f"{len(s)} bo gen | accessory sau loc {M.shape[1]} cot | ho gene {Xfam.shape[1]} cot")
print(f"tam ho beta lactamase: {', '.join(BLA)}")
print("so bo gen mang: " + ", ".join(f"{c} {int((Xfam[c] > 0).sum())}" for c in BLA))
XB = Xfam[BLA].to_numpy().astype(float)
KG = {"(a) accessory": M,
      "(b) ho gene 30": Xfam.to_numpy().astype(float),
      "(c) accessory cong bla": np.column_stack([M, XB]),
      "(d) ho gene bo bla": Xfam.drop(columns=BLA).to_numpy().astype(float)}
for ten, X in KG.items():
    print(f"  {ten}: {X.shape[1]} cot")
BL4 = ["AMP", "AUG", "AXO", "FOX"]
DC3 = ["CHL", "FIS", "TET"]
HAT = [20261208, 1, 2]
CS = [0.01, 0.03, 0.1, 0.3, 1.0, 3.0, 10.0]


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


rows, hs = [], []
for ten, X in KG.items():
    for d in K.PRIMARY:
        yv = Y[d]; ok = yv.notna().to_numpy()
        y = np.where(ok, yv.to_numpy(), 0).astype(int)
        idx = np.where(ok)[0]
        for e, m_ in (("cu", old), ("moi", ~old)):
            te = np.where(ok & m_)[0]; tr = np.where(ok & ~m_)[0]
            t = y[te] == 1
            for phat in ("l2", "l1"):
                c = 1.0 if phat == "l2" else chon_C(X, "l1", tr, y)
                m = fit(X, phat, c, tr, y)
                pk = (m.predict_proba(X[te])[:, 1] >= 0.5) if m else np.zeros(len(te), bool)
                acc = []
                for h in HAT:
                    perm = np.random.default_rng(h).permutation(idx)
                    pr = np.full(len(y), np.nan)
                    for f_ in range(5):
                        tef = perm[f_::5]
                        mm = fit(X, phat, c, np.setdiff1d(idx, tef), y)
                        pr[tef] = mm.predict_proba(X[tef])[:, 1] if mm else float(y[idx].mean())
                    acc.append(pr[te])
                pn = np.mean(acc, axis=0) >= 0.5
                rows.append(dict(kg=ten, phat=phat, thuoc=d, thoi_ky=e, C=c, R=int(t.sum()),
                                 FN_kt=int((t & ~pk).sum()), FN_nn=int((t & ~pn).sum()),
                                 FP_kt=int((~t & pk).sum())))
                if ten == "(c) accessory cong bla" and m is not None:
                    w = m.coef_[0]
                    hs.append(dict(phat=phat, thuoc=d, thoi_ky=e,
                                   bla_duong=int((w[-len(BLA):] > 0).sum()),
                                   bla_lon_nhat=round(float(w[-len(BLA):].max()), 4),
                                   cot_khac_bla_lon_nhat=round(float(w[:-len(BLA)].max()), 4),
                                   ho_lon_nhat=BLA[int(np.argmax(w[-len(BLA):]))]))
S = pd.DataFrame(rows)
S.to_csv(OUT / "bn_bon_khong_gian.csv", index=False)
HS = pd.DataFrame(hs); HS.to_csv(OUT / "bn_he_so_bla.csv", index=False)


def phat(kg, phat_, thuoc, e):
    q = S[(S.kg == kg) & (S.phat == phat_) & S.thuoc.isin(thuoc) & (S.thoi_ky == e)]
    return float((q.FN_kt.sum() - q.FN_nn.sum()) / max(q.R.sum(), 1))


print("\n" + "=" * 30, "muc phat thoi ky, gop nhom thuoc")
tab = []
for kg in KG:
    for phat_ in ("l2", "l1"):
        tab.append(dict(khong_gian=kg, phat=phat_,
                        bla4_cu=round(phat(kg, phat_, BL4, "cu"), 4),
                        bla4_moi=round(phat(kg, phat_, BL4, "moi"), 4),
                        dc3_cu=round(phat(kg, phat_, DC3, "cu"), 4),
                        dc3_moi=round(phat(kg, phat_, DC3, "moi"), 4)))
T = pd.DataFrame(tab)
print(T.to_string(index=False))
print("\n" + "=" * 30, "muc phat theo tung thuoc, thoi ky cu, L2")
pv = pd.DataFrame({kg: {d: round(phat(kg, "l2", [d], "cu"), 4) for d in K.PRIMARY} for kg in KG})
print(pv.to_string())
print("\n" + "=" * 30, "he so cua tam cot beta lactamase o khong gian (c)")
print(HS.to_string(index=False))

# ------------------------------------------------------------------ cham du doan
print("\n" + "=" * 30, "cham du doan")
a_cu = phat("(a) accessory", "l2", BL4, "cu"); c_cu = phat("(c) accessory cong bla", "l2", BL4, "cu")
print(f"BN1 du doan: them tam cot cat muc phat cua bon thuoc beta lactam it nhat mot nua -> {a_cu:+.4f} "
      f"sang {c_cu:+.4f} ({(1 - c_cu / a_cu) * 100 if a_cu else float('nan'):.1f} phan tram) -> "
      f"{'dat' if c_cu <= a_cu / 2 else 'TRUOT'}")
b_cu = phat("(b) ho gene 30", "l2", BL4, "cu"); d_cu = phat("(d) ho gene bo bla", "l2", BL4, "cu")
print(f"BN2 du doan: bo tam cot khoi ma tran 30 lam muc phat tang it nhat 0,05 -> {b_cu:+.4f} sang "
      f"{d_cu:+.4f} ({d_cu - b_cu:+.4f}) -> {'dat' if d_cu - b_cu >= 0.05 else 'TRUOT'}")
q3 = HS[(HS.phat == "l1") & (HS.thoi_ky == "cu") & HS.thuoc.isin(BL4)]
n3 = int((q3.bla_duong > 0).sum())
print(f"BN3 du doan: o (c) voi L1, cot bla duoc chon he so duong o it nhat 3 trong 4 thuoc beta lactam -> "
      f"{n3} ({', '.join(f'{r.thuoc} {r.bla_duong} cot, lon nhat {r.ho_lon_nhat} {r.bla_lon_nhat:g}' for r in q3.itertuples())}) "
      f"-> {'dat' if n3 >= 3 else 'TRUOT'}")
a_dc = phat("(a) accessory", "l2", DC3, "cu"); c_dc = phat("(c) accessory cong bla", "l2", DC3, "cu")
print(f"BN4 du doan: ba thuoc doi chung doi duoi 0,03 giua (a) va (c) -> {a_dc:+.4f} sang {c_dc:+.4f} "
      f"({abs(c_dc - a_dc):.4f}) -> {'dat' if abs(c_dc - a_dc) < 0.03 else 'TRUOT'}")
co = (b_cu + c_cu) / 2; khong = (a_cu + d_cu) / 2
it = (b_cu + d_cu) / 2; nhieu = (a_cu + c_cu) / 2
print(f"BN5 du doan: hieu 'co co che' lon hon hieu 'so chieu' -> co che {khong - co:+.4f} (khong {khong:.4f} "
      f"tru co {co:.4f}), so chieu {nhieu - it:+.4f} (nhieu {nhieu:.4f} tru it {it:.4f}) -> "
      f"{'dat' if abs(khong - co) > abs(nhieu - it) else 'TRUOT'}")
bs = S[(S.thoi_ky == "cu")].groupby(["kg", "phat"]).apply(
    lambda q: min(q.FN_kt.sum(), q.FN_nn.sum()) / max(q.R.sum(), 1), include_groups=False)
print(f"BN6 du doan: khong khong gian nao bo sot it hon 0,0702 cua luat o thoi ky cu -> nho nhat "
      f"{bs.min():.4f} ({bs.idxmin()}) -> {'dat' if bs.min() >= 0.0702 else 'TRUOT'}")

# ================================================================== HAU NGHIEM (khong cham)
print("\n" + "=" * 30, "HAU NGHIEM, khong cham")
print("(a) bo sot gop bay thuoc, thoi ky cu, hai nhanh, bon khong gian (L2):")
for kg in KG:
    q = S[(S.kg == kg) & (S.phat == "l2") & (S.thoi_ky == "cu")]
    print(f"   {kg}: chia ngau nhien {q.FN_nn.sum() / q.R.sum():.4f} | vuot thoi ky "
          f"{q.FN_kt.sum() / q.R.sum():.4f} | muc phat {(q.FN_kt.sum() - q.FN_nn.sum()) / q.R.sum():+.4f}")
print("(b) dot P bao: ma tran accessory +0,173 (dot S sua thanh +0,115 gop), ma tran 30 cot +0,010")
print("(c) muc phat cua bon thuoc beta lactam o bon khong gian, L1:")
for kg in KG:
    print(f"   {kg}: cu {phat(kg, 'l1', BL4, 'cu'):+.4f} | moi {phat(kg, 'l1', BL4, 'moi'):+.4f}")

# ================================================================== GIA THUYET DEM QUA BI BAC
print("\n" + "=" * 30, "GIA THUYET DEM QUA BI BAC, va cho nham la o dau")
from scipy.stats import spearmanr   # noqa: E402
R_cu = {d: int(S[(S.kg == "(a) accessory") & (S.phat == "l2") & (S.thuoc == d)
                 & (S.thoi_ky == "cu")].R.iloc[0]) for d in K.PRIMARY}
ph_cu = {d: phat("(a) accessory", "l2", [d], "cu") for d in K.PRIMARY}
co_cot = {"AMP": 0, "AUG": 0, "AXO": 0, "FOX": 0, "CHL": 1, "FIS": 2, "TET": 3}
G = pd.DataFrame({"R": R_cu, "muc_phat": ph_cu, "cot_co_che": co_cot}).sort_values("R")
print(G.round(4).to_string())
rs, ps = spearmanr(list(G.R), list(G.muc_phat))
rc_, pc_ = spearmanr(list(G.cot_co_che), list(G.muc_phat))
print(f"\ntuong quan hang Spearman voi muc phat: so ca khang {rs:+.3f} (p {ps:.4f}) | "
      f"so cot co che {rc_:+.3f} (p {pc_:.4f})")
print("Dem qua em doc cot co che la nguyen nhan. Nhung bon thuoc beta lactam cung chinh la bon thuoc")
print("it ca khang nhat o thoi ky cu (FOX 21, AXO 26, AUG 27, AMP 97) con ba thuoc doi chung thi nhieu")
print("(CHL 49, TET 93, FIS 100). Hai bien trung nhau gan het, va phep thu dem nay cho thay bien that su")
print("khong phai cot co che: them cot vao ma tran accessory doi muc phat dung 0,0000.")
print("\nDieu con dung sau dem nay:")
print(" 1. Bo tam cot bla khoi ma tran 30 cot lam muc phat cua bon thuoc beta lactam tu 0,0000 len 0,0409,")
print("    nen o khong gian it chieu thi co che CO vai tro, chi la nho hon nguong 0,05 em chot.")
print(" 2. O khong gian 4.081 cot, L1 van chon cot bla voi he so duong o ca bon thuoc beta lactam")
print("    (blaTEM 6,91 cho AMP; blaCMY 4,32 cho AUG; 3,94 cho AXO; 5,04 cho FOX), nhung L1 von da gan")
print("    nhu khong bi phat (+0,0058), nen viec no chon duoc khong cuu duoc L2.")
print(" 3. Muc phat van la hien tuong cua L2 tren khong gian nhieu chieu, dung nhu dot AY va BB da noi.")
