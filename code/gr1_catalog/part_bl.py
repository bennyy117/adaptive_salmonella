"""Dot BL: o cohort ngoai, mo hinh hoc co hon danh muc khong, khi giu lai mot serovar (dem thu muoi hai).

  python code/gr1_catalog/part_bl.py > results/gr1_catalog_20261208/part_bl_console.txt

Moi dinh nghia chep tu results/gr1_catalog_20261208/PREREGISTRATION_BL.md.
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
keys = Xe.index
SER = sorted(sv.dropna().unique())
print(f"cohort ngoai {len(keys)} bo gen | {Xe.shape[1]} cot ho gene | {len(SER)} serovar: {', '.join(SER)}")
print("so bo gen moi serovar: " + ", ".join(f"{s_} {int((sv == s_).sum())}" for s_ in SER))

BT = pd.read_csv(OUT / "av_bang_allele.csv")
thuoc_of = {a: (set(t.split()) if isinstance(t, str) else set()) for a, t in zip(BT.allele, BT.thuoc)}
rc = pd.read_csv(ROOT / "results/gr1_reannot_20261120/unified_raw_calls.csv", dtype=str)
al_by = {k: {re.sub(r"=.*$", "", t.strip().strip('"'))
             for t in str(x if isinstance(x, str) else "").strip('"').split(",") if t.strip()}
         for k, x in zip(rc.key, rc.AMR_genotypes)}
cat_sua = K.revise(K.audit(Xe, Ye, K.CN.FAM_DRUG), K.CN.FAM_DRUG)
cat_fox = {d: list(v) + (["blaFOX"] if d in ("AMP", "AUG") and "blaFOX" not in v else []) for d, v in cat_sua.items()}
CS = [0.01, 0.03, 0.1, 0.3, 1.0, 3.0, 10.0]
Xm = Xe.to_numpy().astype(float)
pos = {k: i for i, k in enumerate(keys)}


def f1(t, p):
    tp = int((t & p).sum()); fn = int((t & ~p).sum()); fp = int((~t & p).sum())
    return 2 * tp / max(2 * tp + fn + fp, 1)


def chon_C(phat, tr, y, hat=20261211):
    perm = np.random.default_rng(hat).permutation(tr)
    best, arg = -1.0, CS[0]
    for c in CS:
        pr = np.full(len(y), np.nan)
        for f_ in range(5):
            te = perm[f_::5]
            a = np.setdiff1d(tr, te)
            if len(np.unique(y[a])) < 2:
                pr[te] = float(y[a].mean())
                continue
            m = LogisticRegression(max_iter=5000, solver="liblinear", penalty=phat, C=c,
                                   random_state=0).fit(Xm[a], y[a])
            pr[te] = m.predict_proba(Xm[te])[:, 1]
        v = f1(y[tr] == 1, pr[tr] >= 0.5)
        if v > best + 1e-12:
            best, arg = v, c
    return arg


rows, c_chon = [], []
for s_ in SER:
    te_mask = (sv == s_).to_numpy()
    for d in D9:
        yv = Ye[d]; ok = yv.notna().to_numpy()
        y = np.where(ok, yv.to_numpy(), 0).astype(int)
        te = np.where(ok & te_mask)[0]; tr = np.where(ok & ~te_mask)[0]
        if not len(te):
            continue
        t = y[te] == 1
        # ba danh muc
        for ten, cat in (("danh muc goc", K.CN.FAM_DRUG), ("sua cong blaFOX", cat_fox)):
            p = K.rule_pred(Xe.iloc[te], cat, d)
            rows.append(dict(serovar=s_, thuoc=d, moc=ten, n=len(te), R=int(t.sum()),
                             FN=int((t & ~p).sum()), FP=int((~t & p).sum())))
        pm = np.array([any(d in thuoc_of.get(a, set()) for a in al_by.get(keys[i], set())) for i in te])
        rows.append(dict(serovar=s_, thuoc=d, moc="danh muc may", n=len(te), R=int(t.sum()),
                         FN=int((t & ~pm).sum()), FP=int((~t & pm).sum())))
        # hai mo hinh
        for phat in ("l1", "l2"):
            if len(np.unique(y[tr])) < 2:
                p = np.zeros(len(te), bool); c = np.nan
            else:
                c = chon_C(phat, tr, y)
                m = LogisticRegression(max_iter=5000, solver="liblinear", penalty=phat, C=c,
                                       random_state=0).fit(Xm[tr], y[tr])
                p = m.predict_proba(Xm[te])[:, 1] >= 0.5
            rows.append(dict(serovar=s_, thuoc=d, moc=f"mo hinh {phat.upper()}", n=len(te), R=int(t.sum()),
                             FN=int((t & ~p).sum()), FP=int((~t & p).sum())))
            c_chon.append(dict(serovar=s_, thuoc=d, phat=phat, C=c))
S = pd.DataFrame(rows); S["sai"] = S.FN + S.FP
S.to_csv(OUT / "bl_giu_serovar.csv", index=False)
pd.DataFrame(c_chon).to_csv(OUT / "bl_chon_c.csv", index=False)

g = S.groupby("moc").agg(n=("n", "sum"), R=("R", "sum"), FN=("FN", "sum"), FP=("FP", "sum"), sai=("sai", "sum"))
g["bo_sot"] = (g.FN / g.R).round(4); g["bao_nham"] = (g.FP / (g.n - g.R)).round(4)
print("\n" + "=" * 30, "gop tam vong giu serovar va chin thuoc")
print(g.sort_values("sai").to_string())
print("\n" + "=" * 30, "o sai theo serovar")
pv = S.pivot_table(index="serovar", columns="moc", values="sai", aggfunc="sum")
pv["o_co_nhan"] = S[S.moc == "danh muc may"].groupby("serovar").n.sum()
print(pv.to_string())
print("\n" + "=" * 30, "o sai theo thuoc")
print(S.pivot_table(index="thuoc", columns="moc", values="sai", aggfunc="sum").to_string())
print("\n" + "=" * 30, "C duoc chon")
CC = pd.DataFrame(c_chon)
print(CC.groupby(["phat", "C"]).size().to_string())

# ------------------------------------------------------------------ cham du doan
print("\n" + "=" * 30, "cham du doan")
may = int(g.loc["danh muc may", "sai"])
mo = {p: int(g.loc[f"mo hinh {p}", "sai"]) for p in ("L1", "L2")}
tot = min(mo, key=mo.get)
print(f"BL1 du doan: danh muc may it o sai hon mo hinh tot nhat -> may {may}, mo hinh {tot} {mo[tot]} -> "
      f"{'dat' if may < mo[tot] else 'TRUOT'}")
bs_m, bn_m = float(g.loc["danh muc may", "bo_sot"]), float(g.loc["danh muc may", "bao_nham"])
bs_h, bn_h = float(g.loc[f"mo hinh {tot}", "bo_sot"]), float(g.loc[f"mo hinh {tot}", "bao_nham"])
print(f"BL2 du doan: mo hinh bo sot thap hon nhung bao nham cao hon -> bo sot {bs_h:.4f} so voi {bs_m:.4f}, "
      f"bao nham {bn_h:.4f} so voi {bn_m:.4f} -> {'dat' if bs_h < bs_m and bn_h > bn_m else 'TRUOT'}")
hon = [s_ for s_ in SER if pv.at[s_, f"mo hinh {tot}"] < pv.at[s_, "danh muc may"]]
print(f"BL3 du doan: co it nhat mot serovar mo hinh it o sai hon danh muc may -> {hon or 'khong co'} -> "
      f"{'dat' if hon else 'TRUOT'}")
goc = int(g.loc["danh muc goc", "sai"])
print(f"BL4 du doan: mo hinh it o sai hon danh muc goc -> {mo[tot]} so voi {goc} -> "
      f"{'dat' if mo[tot] < goc else 'TRUOT'}")
ty = (pv[f"mo hinh {tot}"] / pv.o_co_nhan).sort_values(ascending=False)
print(f"BL5 du doan (duoc thong tin tu dot AG): Anatum la serovar mo hinh sai nhieu nhat theo ti le -> "
      f"{ty.index[0]} {ty.iloc[0]:.4f} (Anatum {ty.get('Anatum', float('nan')):.4f}) -> "
      f"{'dat' if ty.index[0] == 'Anatum' else 'TRUOT'}")
ch = abs(mo["L1"] - mo["L2"]) / max(min(mo.values()), 1)
print(f"BL6 du doan: L1 va L2 chenh khong qua 20 phan tram so o sai -> L1 {mo['L1']}, L2 {mo['L2']}, chenh "
      f"{ch:.4f} -> {'dat' if ch <= 0.20 else 'TRUOT'}")

# ================================================================== HAU NGHIEM (khong cham)
print("\n" + "=" * 30, "HAU NGHIEM, khong cham")
print("(a) bo sot va bao nham gop, moi moc:")
print(g[["R", "FN", "FP", "bo_sot", "bao_nham"]].to_string())
print("(b) serovar ma danh muc may sai nhieu nhat theo ti le:")
tm = (pv["danh muc may"] / pv.o_co_nhan).sort_values(ascending=False)
print("   " + ", ".join(f"{a} {b:.4f}" for a, b in tm.items()))
print("(c) thuoc ma mo hinh hon danh muc may:")
pt = S.pivot_table(index="thuoc", columns="moc", values="sai", aggfunc="sum")
print("   " + ", ".join(f"{d} ({int(pt.at[d, f'mo hinh {tot}'])} so voi {int(pt.at[d, 'danh muc may'])})"
                        for d in D9 if pt.at[d, f"mo hinh {tot}"] < pt.at[d, "danh muc may"]) or "   khong thuoc nao")
