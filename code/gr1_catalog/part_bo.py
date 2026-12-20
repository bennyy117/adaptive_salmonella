"""Dot BO: muc phat thoi ky co xuat hien o cohort ngoai khong (dem thu muoi ba).

  python code/gr1_catalog/part_bo.py > results/gr1_catalog_20261208/part_bo_console.txt

Moi dinh nghia chep tu results/gr1_catalog_20261208/PREREGISTRATION_BO.md.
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
OUT = ROOT / "results/gr1_catalog_20261208"
sys.path.insert(0, str(ROOT / "code/gr1_catalog"))
import cat as K    # noqa: E402

K.utf8()
D9 = [d for d in K.DRUGS if d != "CIP"]
Xe, Ye, sv = K.load_external()
meta = pd.read_csv(ROOT / "results/seqgraph_data/external_meta.csv", dtype=str).set_index("Unnamed: 0")
yr = pd.to_numeric(meta.year.reindex(Xe.index), errors="coerce")
giu = yr.notna().to_numpy()
X = Xe[giu]; Yq = Ye[giu]; y_year = yr[giu]; svq = sv[giu]
cut = float(np.median(y_year))
old = (y_year <= cut).to_numpy()
print(f"cohort ngoai: {len(Xe)} bo gen | co nam {int(giu.sum())} | nam cat (trung vi) {cut:g}")
print(f"thoi ky cu (toi {cut:g}): {int(old.sum())} bo gen | thoi ky moi: {int((~old).sum())}")
print(f"ti le khang gop chin thuoc: cu "
      f"{float((Yq[D9][old] > 0).to_numpy().sum() / Yq[D9][old].notna().to_numpy().sum()):.4f} | moi "
      f"{float((Yq[D9][~old] > 0).to_numpy().sum() / Yq[D9][~old].notna().to_numpy().sum()):.4f}")

BT = pd.read_csv(OUT / "av_bang_allele.csv")
thuoc_of = {a: (set(t.split()) if isinstance(t, str) else set()) for a, t in zip(BT.allele, BT.thuoc)}
rc = pd.read_csv(ROOT / "results/gr1_reannot_20261120/unified_raw_calls.csv", dtype=str)
al_by = {k: {re.sub(r"=.*$", "", t.strip().strip('"'))
             for t in str(x if isinstance(x, str) else "").strip('"').split(",") if t.strip()}
         for k, x in zip(rc.key, rc.AMR_genotypes)}
Xm = X.to_numpy().astype(float)
keys = list(X.index)
CS = [0.01, 0.03, 0.1, 0.3, 1.0, 3.0, 10.0]
HAT = [20261208, 1, 2]


def f1(t, p):
    tp = int((t & p).sum()); fn = int((t & ~p).sum()); fp = int((~t & p).sum())
    return 2 * tp / max(2 * tp + fn + fp, 1)


def fit(phat, c, tr, y):
    if len(np.unique(y[tr])) < 2:
        return None
    return LogisticRegression(max_iter=5000, solver="liblinear", penalty=phat, C=c,
                              random_state=0).fit(Xm[tr], y[tr])


def chon_C(phat, tr, y, hat=20261213):
    perm = np.random.default_rng(hat).permutation(tr)
    best, arg = -1.0, 1.0
    for c in CS:
        pr = np.full(len(y), np.nan)
        for f_ in range(5):
            te = perm[f_::5]
            m = fit(phat, c, np.setdiff1d(tr, te), y)
            pr[te] = m.predict_proba(Xm[te])[:, 1] if m else float(y[tr].mean())
        v = f1(y[tr] == 1, pr[tr] >= 0.5)
        if v > best + 1e-12:
            best, arg = v, c
    return arg


MOC = [("mo hinh L2 C=1", "l2", 1.0), ("mo hinh L1 chon C", "l1", None), ("mo hinh L2 chon C", "l2", None)]
rows = []
for d in D9:
    yv = Yq[d]; ok = yv.notna().to_numpy()
    y = np.where(ok, yv.to_numpy(), 0).astype(int)
    idx = np.where(ok)[0]
    for e, m_ in (("cu", old), ("moi", ~old)):
        te = np.where(ok & m_)[0]; tr = np.where(ok & ~m_)[0]
        t = y[te] == 1
        pm = np.array([any(d in thuoc_of.get(a, set()) for a in al_by.get(keys[i], set())) for i in te])
        rows.append(dict(moc="danh muc may", thuoc=d, thoi_ky=e, nhanh="khong huan luyen", R=int(t.sum()),
                         n=len(te), FN=int((t & ~pm).sum()), FP=int((~t & pm).sum())))
        for ten, phat, c0 in MOC:
            c = c0 if c0 else chon_C(phat, tr, y)
            m = fit(phat, c, tr, y)
            pk = (m.predict_proba(Xm[te])[:, 1] >= 0.5) if m else np.zeros(len(te), bool)
            acc = []
            for h in HAT:
                perm = np.random.default_rng(h).permutation(idx)
                pr = np.full(len(y), np.nan)
                for f_ in range(5):
                    tef = perm[f_::5]
                    mm = fit(phat, c, np.setdiff1d(idx, tef), y)
                    pr[tef] = mm.predict_proba(Xm[tef])[:, 1] if mm else float(y[idx].mean())
                acc.append(pr[te])
            pn = np.mean(acc, axis=0) >= 0.5
            for nh, p in (("khac thoi ky", pk), ("ngau nhien", pn)):
                rows.append(dict(moc=ten, thuoc=d, thoi_ky=e, nhanh=nh, R=int(t.sum()), n=len(te),
                                 FN=int((t & ~p).sum()), FP=int((~t & p).sum()), C=c))
S = pd.DataFrame(rows); S["sai"] = S.FN + S.FP
S.to_csv(OUT / "bo_thoi_ky_ngoai.csv", index=False)

g = S.groupby(["moc", "nhanh", "thoi_ky"]).agg(R=("R", "sum"), n=("n", "sum"), FN=("FN", "sum"),
                                               FP=("FP", "sum"), sai=("sai", "sum"))
g["bo_sot"] = (g.FN / g.R).round(4); g["bao_nham"] = (g.FP / (g.n - g.R)).round(4)
print("\n" + "=" * 30, "bo sot, bao nham, o sai")
print(g.to_string())


def phat(moc, e):
    return float(g.loc[(moc, "khac thoi ky", e), "bo_sot"] - g.loc[(moc, "ngau nhien", e), "bo_sot"])


print("\n" + "=" * 30, "muc phat thoi ky")
P = pd.DataFrame({ten: {e: round(phat(ten, e), 4) for e in ("cu", "moi")} for ten, _, _ in MOC}).T
P["bat_doi_xung"] = (P.cu - P.moi).round(4)
print(P.to_string())
print("\n" + "=" * 30, "muc phat theo thuoc, mo hinh L2 C=1")
for e in ("cu", "moi"):
    q = S[(S.moc == "mo hinh L2 C=1") & (S.thoi_ky == e)]
    pv = q.pivot_table(index="thuoc", columns="nhanh", values=["FN", "R"], aggfunc="sum")
    print(f"  thoi ky {e}: " + ", ".join(
        f"{d} {(pv.loc[d, ('FN', 'khac thoi ky')] - pv.loc[d, ('FN', 'ngau nhien')]) / max(pv.loc[d, ('R', 'ngau nhien')], 1):+.4f}"
        for d in D9))

# ------------------------------------------------------------------ cham du doan
print("\n" + "=" * 30, "cham du doan")
tot = min(((ten, e) for ten, _, _ in MOC for e in ("cu", "moi")), key=lambda x: abs(phat(*x)))
nho = min(abs(phat(ten, e)) for ten, _, _ in MOC for e in ("cu", "moi"))
print(f"BO1 du doan: muc phat cua mo hinh tot nhat o it nhat mot thoi ky nho hon 0,05 -> nho nhat "
      f"{nho:.4f} ({tot[0]}, thoi ky {tot[1]}) -> {'dat' if nho < 0.05 else 'TRUOT'}")
ok2 = all(int(g.loc[("danh muc may", "khong huan luyen", e), "sai"]) <
          int(g.loc[(ten, "khac thoi ky", e), "sai"]) for ten, _, _ in MOC for e in ("cu", "moi"))
chuoi2 = []
for e in ("cu", "moi"):
    may_e = int(g.loc[("danh muc may", "khong huan luyen", e), "sai"])
    cac = [f"{ten.split()[-1]} " + str(int(g.loc[(ten, "khac thoi ky", e), "sai"])) for ten, _, _ in MOC]
    chuoi2.append(f"{e}: may {may_e}, " + " ".join(cac))
print("BO2 du doan: danh muc may it o sai hon moi mo hinh o ca hai thoi ky -> " + " | ".join(chuoi2) +
      f" -> {'dat' if ok2 else 'TRUOT'}")
lon = max(abs(phat(ten, e)) for ten, _, _ in MOC for e in ("cu", "moi"))
print(f"BO3 du doan: muc phat lon nhat nho hon 0,1186 cua cohort noi bo -> {lon:.4f} -> "
      f"{'dat' if lon < 0.1186 else 'TRUOT'}")
r_cu = float((Yq[D9][old] > 0).to_numpy().sum() / Yq[D9][old].notna().to_numpy().sum())
r_moi = float((Yq[D9][~old] > 0).to_numpy().sum() / Yq[D9][~old].notna().to_numpy().sum())
print(f"BO4 du doan: ti le khang chenh it nhat 0,03 giua hai thoi ky -> {r_cu:.4f} so voi {r_moi:.4f} "
      f"({abs(r_cu - r_moi):.4f}) -> {'dat' if abs(r_cu - r_moi) >= 0.03 else 'TRUOT'}")
bdx = phat("mo hinh L2 C=1", "cu") - phat("mo hinh L2 C=1", "moi")
print(f"BO5 du doan: bat doi xung ngoai khong cung dau voi noi bo (von duong) -> {bdx:+.4f} -> "
      f"{'dat' if bdx <= 0 else 'TRUOT'}")
bm = {e: float(g.loc[("danh muc may", "khong huan luyen", e), "bo_sot"]) for e in ("cu", "moi")}
print(f"BO6 du doan: bo sot cua danh muc may khac nhau duoi 0,02 giua hai thoi ky -> {bm['cu']:.4f} so voi "
      f"{bm['moi']:.4f} ({abs(bm['cu'] - bm['moi']):.4f}) -> "
      f"{'dat' if abs(bm['cu'] - bm['moi']) < 0.02 else 'TRUOT'}")

# ================================================================== HAU NGHIEM (khong cham)
print("\n" + "=" * 30, "HAU NGHIEM, khong cham")
print("(a) phan bo serovar hai thoi ky:")
print(pd.crosstab(svq, pd.Series(np.where(old, "cu", "moi"), index=svq.index)).to_string())
print("(b) C duoc chon:")
print(S[S.moc.str.contains("chon C")].groupby(["moc", "C"]).size().to_string())
print("(c) o sai cua danh muc may theo thuoc va thoi ky:")
print(S[S.moc == "danh muc may"].pivot_table(index="thuoc", columns="thoi_ky", values="sai").to_string())
