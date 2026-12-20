"""Dot BT: vi sao L1 mat xep hang o chieu xuoi thoi gian (dem thu muoi lam).

  /c/Python313/python.exe code/gr1_era/part_bt.py > results/gr1_era_20261208/part_bt_console.txt

Moi dinh nghia chep tu results/gr1_era_20261208/PREREGISTRATION_BT.md. Mo hinh, C va phep chia chep tu
part_br.py; khong gian (a) phai ra dung cac con so cua dot BR.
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
s, Xacc, genes = C.load()
Xfam, Y, _, _ = K.load_internal()
Xfam = Xfam.reindex(s.index); Y = Y.reindex(s.index)
old = s.year.to_numpy() <= 2016
band = C.band(Xacc)
M = Xacc[:, band]
gnames = np.asarray(genes)[band] if len(genes) == Xacc.shape[1] else np.array([f"cot{i}" for i in range(M.shape[1])])
F = Xfam.to_numpy().astype(float); FAM = list(Xfam.columns)
Xe, Ye, _ = K.load_external()
CAT = K.revise(K.audit(Xe, Ye, K.CN.FAM_DRUG), K.CN.FAM_DRUG)
KG = {"(a) accessory": M, "(e) accessory cong 30 ho": np.column_stack([M, F]), "(b) 30 ho": F}
DR = list(K.PRIMARY)
print(f"{len(s)} bo gen | (a) {M.shape[1]} cot | (e) {M.shape[1] + F.shape[1]} cot | (b) {F.shape[1]} cot | thuoc {DR}")


def f1(t, p):
    tp = int((t & p).sum()); fn = int((t & ~p).sum()); fp = int((~t & p).sum())
    return 2 * tp / max(2 * tp + fn + fp, 1)


def fit(X, c, tr, y):
    if len(np.unique(y[tr])) < 2:
        return None
    return LogisticRegression(max_iter=5000, solver="liblinear", penalty="l1", C=c,
                              random_state=0).fit(X[tr], y[tr])


def chon_C(X, tr, y, hat=20261213):
    perm = np.random.default_rng(hat).permutation(tr)
    best, arg = -1.0, 1.0
    for c in CS:
        pr = np.full(len(y), np.nan)
        for f_ in range(5):
            te = perm[f_::5]
            m = fit(X, c, np.setdiff1d(tr, te), y)
            pr[te] = m.predict_proba(X[te])[:, 1] if m else float(y[tr].mean())
        v = f1(y[tr] == 1, pr[tr] >= 0.5)
        if v > best + 1e-12:
            best, arg = v, c
    return arg


def p_goi(p, k):
    """xac suat duoc goi khang cua tung bo gen khi goi dung k diem cao nhat, nhom hoa chia deu"""
    n = len(p); k = int(min(max(k, 0), n))
    if k == 0:
        return np.zeros(n)
    s_k = np.sort(p)[::-1][k - 1]
    above = p > s_k; tie = p == s_k
    return np.where(above, 1.0, np.where(tie, (k - above.sum()) / tie.sum(), 0.0))


rows, cotrows = [], []
for ten, X in KG.items():
    for d in DR:
        yv = Y[d]; ok = yv.notna().to_numpy()
        y = np.where(ok, yv.to_numpy(), 0).astype(int)
        idx = np.where(ok)[0]
        luat = K.rule_pred(Xfam, CAT, d)
        for e, m_ in (("cu", old), ("moi", ~old)):
            te = np.where(ok & m_)[0]; tr = np.where(ok & ~m_)[0]
            t = y[te] == 1; R = int(t.sum())
            c = chon_C(X, tr, y)
            m = fit(X, c, tr, y)
            pk = m.predict_proba(X[te])[:, 1] if m else np.full(len(te), float(y[tr].mean()))
            acc = []
            for h in HAT:
                perm = np.random.default_rng(h).permutation(idx)
                pr = np.full(len(y), np.nan)
                for f_ in range(5):
                    tef = perm[f_::5]
                    mm = fit(X, c, np.setdiff1d(idx, tef), y)
                    pr[tef] = mm.predict_proba(X[tef])[:, 1] if mm else float(y[idx].mean())
                acc.append(pr[te])
            pn = np.mean(acc, axis=0)
            gk, gn = p_goi(pk, R), p_goi(pn, R)
            lb = luat[te]
            rows.append(dict(khong_gian=ten, thuoc=d, thoi_ky=e, C=c, R=R,
                             FNk05=int((t & (pk < .5)).sum()), FPk05=int((~t & (pk >= .5)).sum()),
                             FNn05=int((t & (pn < .5)).sum()), FPn05=int((~t & (pn >= .5)).sum()),
                             FNk_q=float((1 - gk)[t].sum()), FNn_q=float((1 - gn)[t].sum()),
                             FNk_q_luat=float(((1 - gk) * lb)[t].sum()), FNn_q_luat=float(((1 - gn) * lb)[t].sum())))
            if m is not None and e == "moi":
                w = m.coef_[0]
                if ten == "(e) accessory cong 30 ho":
                    fam_w = {FAM[j]: float(w[M.shape[1] + j]) for j in range(len(FAM))}
                    own = [f for f in CAT[d] if f in fam_w]
                    cotrows.append(dict(thuoc=d, ho_cua_thuoc=" ".join(own),
                                        he_so_ho=" ".join(f"{f}:{fam_w[f]:.3f}" for f in own),
                                        co_ho_duong=int(any(fam_w[f] > 0 for f in own)),
                                        so_cot_accessory_khac_0=int((w[:M.shape[1]] != 0).sum())))
                if ten == "(a) accessory" and d in ("CHL", "FIS", "TET"):
                    top = np.argsort(-w)[:6]
                    print(f"   (a) chieu xuoi {d}, C {c}: cot khac 0 {int((w != 0).sum())} | he so lon nhat: "
                          + ", ".join(f"{gnames[j]} {w[j]:.2f}" for j in top if w[j] > 0), flush=True)
        print(f"   ... {ten} | {d} xong, {time.time()-T0:.0f}s", flush=True)
S = pd.DataFrame(rows)
S.to_csv(OUT / "bt_ba_khong_gian.csv", index=False)
CO = pd.DataFrame(cotrows); CO.to_csv(OUT / "bt_he_so_ho.csv", index=False)

# ---------------------------------------------------------------- kiem nhat quan voi BR
print("\n" + "=" * 30, "kiem nhat quan: khong gian (a) so voi dot BR")
br = pd.read_csv(OUT / "br_cho_cat_bang_nhau.csv")
br = br[br.cau_hinh.str.startswith("noi bo")].set_index(["thuoc", "thoi_ky"])
lech = 0
for _, r in S[S.khong_gian == "(a) accessory"].iterrows():
    b = br.loc[(r.thuoc, r.thoi_ky)]
    if not all([b.C == r.C, b.FNk05 == r.FNk05, b.FNn05 == r.FNn05, b.FPk05 == r.FPk05, b.FPn05 == r.FPn05,
                abs(b.FNk_q - r.FNk_q) < 1e-6, abs(b.FNn_q - r.FNn_q) < 1e-6]):
        lech += 1; print("  LECH", r.thuoc, r.thoi_ky)
print(f"  so o lech: {lech} tren 14")

# ---------------------------------------------------------------- bang
G3 = ["CHL", "FIS", "TET"]; B4 = ["AMP", "AUG", "AXO", "FOX"]


def phat(ten, drugs, e, q=True):
    g = S[(S.khong_gian == ten) & S.thuoc.isin(drugs) & (S.thoi_ky == e)]
    a, b = (g.FNk_q.sum(), g.FNn_q.sum()) if q else (g.FNk05.sum(), g.FNn05.sum())
    return float((a - b) / g.R.sum()), float(a), float(b), int(g.R.sum())


print("\n" + "=" * 30, "muc phat gop, ba khong gian (q = cho cat bang nhau)")
for ten in KG:
    for nm, drugs in (("CHL FIS TET", G3), ("AMP AUG AXO FOX", B4), ("bay thuoc", DR)):
        for e in ("cu", "moi"):
            pq, a, b, R = phat(ten, drugs, e); p5, a5, b5, _ = phat(ten, drugs, e, q=False)
            print(f"  {ten:26s} {nm:16s} {e:3s}: q {pq:+.4f} ({a:.1f} so voi {b:.1f} tren {R}) | 0,5 {p5:+.4f} ({a5:.0f} so voi {b5:.0f})")
print("\n" + "=" * 30, "muc phat o cho cat bang nhau theo thuoc, chieu xuoi")
S["phat_q"] = (S.FNk_q - S.FNn_q) / S.R
print(S[S.thoi_ky == "moi"].pivot_table(index="thuoc", columns="khong_gian", values="phat_q").round(4).to_string())
print("\n" + "=" * 30, "he so cua ho gene cua chinh thuoc, khong gian (e), hoc tren thoi ky cu")
print(CO.to_string(index=False))

# ---------------------------------------------------------------- cham
print("\n" + "=" * 30, "cham du doan")
a1 = phat("(a) accessory", G3, "moi")[0]; e1 = phat("(e) accessory cong 30 ho", G3, "moi")[0]
print(f"BT1 du doan: CHL FIS TET, chieu xuoi, them 30 ho cat muc phat it nhat mot nua -> {a1:+.4f} sang {e1:+.4f} "
      f"-> {'dat' if e1 <= a1 / 2 else 'TRUOT'}")
a2 = phat("(a) accessory", B4, "moi")[0]; e2 = phat("(e) accessory cong 30 ho", B4, "moi")[0]
print(f"BT2 du doan (da duoc thong tin): AMP AUG AXO FOX -> {a2:+.4f} sang {e2:+.4f} -> {'dat' if e2 <= a2 / 2 else 'TRUOT'}")
g = S[(S.khong_gian == "(a) accessory") & (S.thoi_ky == "moi")]
sk = g.FNk_q_luat.sum() / g.FNk_q.sum(); sn = g.FNn_q_luat.sum() / g.FNn_q.sum()
print(f"BT3 du doan: ti phan o luat bat duoc trong o bo sot, vuot thoi ky cao hon chia ngau nhien -> "
      f"{sk:.4f} ({g.FNk_q_luat.sum():.1f} tren {g.FNk_q.sum():.1f}) so voi {sn:.4f} ({g.FNn_q_luat.sum():.1f} tren "
      f"{g.FNn_q.sum():.1f}) -> {'dat' if sk > sn else 'TRUOT'}")
n4 = int(CO.co_ho_duong.sum())
print(f"BT4 du doan: ho cua chinh thuoc co he so duong o it nhat 5 tren 7 -> {n4} tren {len(CO)} -> {'dat' if n4 >= 5 else 'TRUOT'}")
b5 = phat("(b) 30 ho", DR, "moi")[0]
print(f"BT5 du doan (da duoc thong tin): khong gian (b), chieu xuoi, duoi 0,02 -> {b5:+.4f} -> {'dat' if b5 < 0.02 else 'TRUOT'}")
print(f"\nxong, {time.time()-T0:.0f}s")
