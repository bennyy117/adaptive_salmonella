"""Dot BM: mo hinh co gop them duoc gi len tren luat tra gene khong (dem thu muoi hai).

  python code/gr1_era/part_bm.py > results/gr1_era_20261208/part_bm_console.txt

Moi dinh nghia chep tu results/gr1_era_20261208/PREREGISTRATION_BM.md.
"""
import re
import sys
import warnings
from pathlib import Path
import numpy as np
import pandas as pd
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import average_precision_score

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
M = Xacc[:, C.band(Xacc)]
HAT = [20261208, 1, 2]
CH = pd.read_csv(OUT / "ay_chon_c.csv")
C_TT = {(r.thuoc, r.thoi_ky): r.C_trung_thuc for r in CH[CH.phat == "l1"].itertuples()}

BT = pd.read_csv(CAT / "av_bang_allele.csv")
thuoc_of = {a: (set(t.split()) if isinstance(t, str) else set()) for a, t in zip(BT.allele, BT.thuoc)}
rc = pd.read_csv(ROOT / "results/gr1_reannot_20261120/unified_raw_calls.csv", dtype=str)
al_by = {k: {re.sub(r"=.*$", "", t.strip().strip('"'))
             for t in str(x if isinstance(x, str) else "").strip('"').split(",") if t.strip()}
         for k, x in zip(rc.key, rc.AMR_genotypes)}
LUAT = {d: np.array([any(d in thuoc_of.get(a, set()) for a in al_by.get(k, set())) for k in s.index])
        for d in K.PRIMARY}
print(f"{len(s)} bo gen | cot {M.shape[1]} | luat goi duong: " +
      ", ".join(f"{d} {int(LUAT[d].sum())}" for d in K.PRIMARY))

Mx = {d: np.column_stack([M, LUAT[d].astype(float)]) for d in K.PRIMARY}


def fit(Xmat, idx, y, c):
    if len(np.unique(y[idx])) < 2:
        return None
    return LogisticRegression(max_iter=5000, solver="liblinear", penalty="l1", C=c,
                              random_state=0).fit(Xmat[idx], y[idx])


rows, he_so, o_doi = [], [], []
for d in K.PRIMARY:
    yv = Y[d]; ok = yv.notna().to_numpy()
    y = np.where(ok, yv.to_numpy(), 0).astype(int)
    idx = np.where(ok)[0]
    for e, m_ in (("cu", old), ("moi", ~old)):
        te = np.where(ok & m_)[0]; tr = np.where(ok & ~m_)[0]
        t = y[te] == 1
        c = float(C_TT[(d, e)])
        # cach 1: luat mot minh
        p1 = LUAT[d][te]
        # cach 2: cong diem, vuot thoi ky
        m2 = fit(Mx[d], tr, y, c)
        p2 = (m2.predict_proba(Mx[d][te])[:, 1] >= 0.5) if m2 else p1
        sc2 = m2.predict_proba(Mx[d][te])[:, 1] if m2 else p1.astype(float)
        if m2 is not None:
            w = m2.coef_[0]
            he_so.append(dict(thuoc=d, thoi_ky=e, he_so_luat=round(float(w[-1]), 4),
                              he_so_duong_lon_nhat=round(float(w[:-1].max()), 4),
                              luat_lon_nhat=bool(w[-1] >= w[:-1].max()),
                              cot_khac_0=int((w != 0).sum())))
        # cach 3: chi lat o luat noi nhay, nguong chon bang CV trong tap huan luyen
        m3 = fit(M, tr, y, c)
        thr = 0.5
        if m3 is not None:
            perm = np.random.default_rng(20261212).permutation(tr)
            pr = np.full(len(y), np.nan)
            for f_ in range(5):
                tef = perm[f_::5]
                mm = fit(M, np.setdiff1d(tr, tef), y, c)
                pr[tef] = mm.predict_proba(M[tef])[:, 1] if mm else 0.0
            best, thr = -1.0, 0.5
            for q in np.unique(np.round(pr[tr], 2)):
                pp = LUAT[d][tr] | (pr[tr] >= q)
                tt = y[tr] == 1
                tp = int((tt & pp).sum()); fn = int((tt & ~pp).sum()); fp = int((~tt & pp).sum())
                v = 2 * tp / max(2 * tp + fn + fp, 1)
                if v > best:
                    best, thr = v, float(q)
        p3 = p1 | ((m3.predict_proba(M[te])[:, 1] >= thr) if m3 else np.zeros(len(te), bool))
        for ten, p in (("1 luat mot minh", p1), ("2 cong diem", p2), ("3 chi lat o nhay", p3)):
            rows.append(dict(thuoc=d, thoi_ky=e, nhanh="khac thoi ky", cach=ten, R=int(t.sum()), n=len(t),
                             FN=int((t & ~p).sum()), FP=int((~t & p).sum())))
        for i, k in enumerate(te):
            if p2[i] != p1[i]:
                o_doi.append(dict(thuoc=d, thoi_ky=e, khoa=s.index[k], nhan=int(t[i]),
                                  luat=int(p1[i]), cong_diem=int(p2[i]),
                                  dung_hon=int((p2[i] == t[i]) and (p1[i] != t[i])),
                                  allele=" ".join(sorted(al_by.get(s.index[k], set()) - {"mdsA", "mdsB"}))))
        # nhanh chia ngau nhien cho cach 1 va 2
        acc = []
        for h in HAT:
            perm = np.random.default_rng(h).permutation(idx)
            pr = np.full(len(y), np.nan)
            for f_ in range(5):
                tef = perm[f_::5]
                mm = fit(Mx[d], np.setdiff1d(idx, tef), y, c)
                pr[tef] = mm.predict_proba(Mx[d][tef])[:, 1] if mm else LUAT[d][tef].astype(float)
            acc.append(pr[te])
        pnn = np.mean(acc, axis=0) >= 0.5
        for ten, p in (("1 luat mot minh", p1), ("2 cong diem", pnn)):
            rows.append(dict(thuoc=d, thoi_ky=e, nhanh="ngau nhien", cach=ten, R=int(t.sum()), n=len(t),
                             FN=int((t & ~p).sum()), FP=int((~t & p).sum())))
        if t.sum() and (~t).sum():
            rows.append(dict(thuoc=d, thoi_ky=e, nhanh="AP", cach="1 luat mot minh", R=int(t.sum()),
                             n=len(t), FN=0, FP=0, AP=average_precision_score(t, p1.astype(float))))
            rows.append(dict(thuoc=d, thoi_ky=e, nhanh="AP", cach="2 cong diem", R=int(t.sum()),
                             n=len(t), FN=0, FP=0, AP=average_precision_score(t, sc2)))
S = pd.DataFrame(rows); S["sai"] = S.FN + S.FP
S.to_csv(OUT / "bm_cham.csv", index=False)
HS = pd.DataFrame(he_so); HS.to_csv(OUT / "bm_he_so.csv", index=False)
OD = pd.DataFrame(o_doi); OD.to_csv(OUT / "bm_o_doi.csv", index=False)

g = S[S.nhanh != "AP"].groupby(["nhanh", "thoi_ky", "cach"]).agg(
    R=("R", "sum"), FN=("FN", "sum"), FP=("FP", "sum"), sai=("sai", "sum"))
g["bo_sot"] = (g.FN / g.R).round(4)
print("\n" + "=" * 30, "o sai gop bay thuoc")
print(g.to_string())
print("\n" + "=" * 30, "he so cua cot luat khi them vao")
print(HS.to_string(index=False))
A = S[S.nhanh == "AP"].pivot_table(index="thoi_ky", columns="cach", values="AP", aggfunc="mean").round(4)
print("\n" + "=" * 30, "AP trung binh bay thuoc")
print(A.to_string())

# ------------------------------------------------------------------ cham du doan
print("\n" + "=" * 30, "cham du doan")


def sai(nhanh, e, cach):
    return int(g.loc[(nhanh, e, cach), "sai"])


a1 = sai("khac thoi ky", "cu", "1 luat mot minh"); a2 = sai("khac thoi ky", "cu", "2 cong diem")
print(f"BM1 du doan (duoc thong tin tu dot AF): cach cong diem KHONG it o sai hon luat mot minh, vuot thoi "
      f"ky, thoi ky cu -> {a2} so voi {a1} -> {'dat' if a2 >= a1 else 'TRUOT'}")
b1 = sai("ngau nhien", "cu", "1 luat mot minh"); b2 = sai("ngau nhien", "cu", "2 cong diem")
print(f"BM2 du doan: cung the o nhanh chia ngau nhien -> {b2} so voi {b1} -> {'dat' if b2 >= b1 else 'TRUOT'}")
c1 = sum(sai("khac thoi ky", e, "1 luat mot minh") for e in ("cu", "moi"))
c3 = sum(sai("khac thoi ky", e, "3 chi lat o nhay") for e in ("cu", "moi"))
print(f"BM3 du doan: cach chi lat o nhay khong bot qua 5 o sai so voi luat mot minh -> {c3} so voi {c1} "
      f"({c1 - c3:+d} o) -> {'dat' if (c1 - c3) <= 5 else 'TRUOT'}")
them = {e: float(A.at[e, "2 cong diem"] - A.at[e, "1 luat mot minh"]) for e in A.index}
print(f"BM4 du doan: phan them AP duoi 0,02 o it nhat mot thoi ky -> " +
      ", ".join(f"{e} {v:+.4f}" for e, v in them.items()) +
      f" -> {'dat' if any(v < 0.02 for v in them.values()) else 'TRUOT'}")
pt = S[(S.nhanh == "khac thoi ky") & S.cach.isin(["1 luat mot minh", "2 cong diem"])].pivot_table(
    index="thuoc", columns="cach", values="sai", aggfunc="sum")
tot5 = [d for d in K.PRIMARY if pt.at[d, "1 luat mot minh"] - pt.at[d, "2 cong diem"] >= 3]
print(f"BM5 du doan: voi it nhat mot thuoc, cong diem bot it nhat 3 o sai -> {tot5 or 'khong thuoc nao'} -> "
      f"{'dat' if tot5 else 'TRUOT'}")
n6 = int(HS.luat_lon_nhat.sum()); tong6 = len(HS)
print(f"BM6 du doan: he so cot luat la he so duong lon nhat o it nhat 5 tren 7 thuoc -> "
      f"{int(HS[HS.thoi_ky == 'cu'].luat_lon_nhat.sum())} tren 7 (thoi ky cu), {n6} tren {tong6} gop ca hai "
      f"-> {'dat' if int(HS[HS.thoi_ky == 'cu'].luat_lon_nhat.sum()) >= 5 else 'TRUOT'}")

# ================================================================== HAU NGHIEM (khong cham)
print("\n" + "=" * 30, "HAU NGHIEM, khong cham")
print("(a) o sai theo thuoc, vuot thoi ky, thoi ky cu:")
print(S[(S.nhanh == "khac thoi ky") & (S.thoi_ky == "cu")].pivot_table(
    index="thuoc", columns="cach", values="sai", aggfunc="sum").to_string())
print(f"\n(b) so o ma cach cong diem doi so voi luat: {len(OD)}; trong do dung hon "
      f"{int(OD.dung_hon.sum()) if len(OD) else 0}")
if len(OD):
    print(OD.head(25).to_string(index=False))
