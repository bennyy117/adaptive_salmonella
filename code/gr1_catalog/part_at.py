"""Dot AT: hai cho ho nho cua danh muc, do hai luot va blaFOX (dem thu sau).

  python code/gr1_catalog/part_at.py > results/gr1_catalog_20261208/part_at_console.txt

Moi dinh nghia chep tu results/gr1_catalog_20261208/PREREGISTRATION_AT.md.
"""
import sys
from pathlib import Path
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "results/gr1_catalog_20261208"
sys.path.insert(0, str(ROOT / "code/gr1_catalog"))
sys.path.insert(0, str(ROOT / "code/gr1_scaling"))
import cat as K       # noqa: E402
import cohort as CO   # noqa: E402

K.utf8()
X, Y, sv = K.load_external()
FAM = {d: list(v) for d, v in K.CN.FAM_DRUG.items()}
src = CO.read_keyed(ROOT / "results/gr1_residual_20261206/external_labels_lab_plus_mic_clsi_source.csv",
                    numeric=False).reindex(index=X.index, columns=K.DRUGS)


def hai_luot(rows_keep=None):
    c1 = K.revise(K.audit(X, Y, FAM, rows_keep), FAM)
    a2 = K.audit(X, Y, c1, rows_keep)
    c2 = K.revise(a2, c1)
    return c1, a2, c2


def dong(a, b):
    out = set()
    for d in K.DRUGS:
        out |= {(d, f, "bo") for f in set(a[d]) - set(b[d])}
        out |= {(d, f, "them") for f in set(b[d]) - set(a[d])}
    return out


def sai(cat, idx):
    w = 0
    for d in K.DRUGS:
        y = Y[d].reindex(idx).dropna()
        if not len(y):
            continue
        r = K.rule_pred(X.loc[y.index], cat, d); t = y.to_numpy() > 0
        w += int((t & ~r).sum()) + int((~t & r).sum())
    return w


# ------------------------------------------------------------------ toan bo du lieu
c1, a2, c2 = hai_luot()
print("dong cua luot mot so voi danh muc goc:", sorted(dong(FAM, c1)))
print("dong luot hai them so voi luot mot:", sorted(dong(c1, c2)) or "khong co")
r_ant = a2[(a2.thuoc == "GEN") & (a2.ho == "ant")].iloc[0]
print(f"\ntap don cua ant cho GEN sau luot mot: {int(r_ant.n_don)} bo gen, {int(r_ant.R_don)} khang, "
      f"p_don {r_ant.p_don:.3f}")
# tap don theo serovar
y = Y["GEN"].dropna(); Xg = X.loc[y.index]
others = [f for f in c1["GEN"] if f != "ant" and f in Xg.columns]
solo = (Xg["ant"] > 0) & ~(Xg[others].sum(axis=1) > 0)
tab = pd.DataFrame({"serovar": sv.reindex(y.index)[solo], "khang": y[solo]})
print(tab.groupby("serovar").khang.agg(["size", "sum"]).rename(columns={"size": "bo_gen", "sum": "khang"}).to_string())
ymic = Y["GEN"].where(src["GEN"] == "MIC").dropna()
sm = solo.reindex(ymic.index).fillna(False).astype(bool)
print(f"  chi nhan suy tu MIC: {int(sm.sum())} bo gen, {int(ymic[sm].sum())} khang")
print(f"AT2 du doan: tap don cua ant sau luot mot tu 40 bo gen -> {int(r_ant.n_don)} -> "
      f"{'dat' if r_ant.n_don >= 40 else 'TRUOT'}")

# ------------------------------------------------------------------ bo tung serovar
print("\n" + "=" * 30, "bo tung serovar, do mot luot so voi do hai luot")
BON = dong(FAM, c1)
NAM = BON | {("GEN", "ant", "them")}
rows, la = [], set()
for s_ in sorted(sv.dropna().unique()):
    keep = sv.index[sv != s_]; te = sv.index[sv == s_]
    k1, _, k2 = hai_luot(keep)
    d1, d2 = dong(FAM, k1), dong(FAM, k2)
    la |= d2 - NAM
    rows.append(dict(serovar=s_, sai_goc=sai(FAM, te), sai_mot_luot=sai(k1, te), sai_hai_luot=sai(k2, te),
                     ant_mot_luot=("GEN", "ant", "them") in d1, ant_hai_luot=("GEN", "ant", "them") in d2,
                     dong_hai_luot=len(d2)))
L = pd.DataFrame(rows)
print(L.to_string(index=False))
print(f"gop: goc {L.sai_goc.sum()} | mot luot {L.sai_mot_luot.sum()} | hai luot {L.sai_hai_luot.sum()} | "
      f"trong mau {sai(c1, X.index)} (danh muc sua) / {sai(c2, X.index)} (hai luot tren toan bo)")
L.to_csv(OUT / "at_bo_serovar.csv", index=False)
sp = L[L.serovar == "Saintpaul"].iloc[0]
print(f"AT1 du doan: o lan bo Saintpaul, do hai luot de nghi them ant vao GEN -> {bool(sp.ant_hai_luot)} -> "
      f"{'dat' if sp.ant_hai_luot else 'TRUOT'}")
print(f"AT3 du doan: do hai luot khong de nghi dong nao ngoai nam dong da biet -> dong la: {sorted(la) or 'khong co'} -> "
      f"{'dat' if not la else 'TRUOT'}")

# ------------------------------------------------------------------ blaFOX
print("\n" + "=" * 30, "AT4 them blaFOX vao AMP va AUG")
cat_fox = {d: list(v) for d, v in c1.items()}
for d in ("AMP", "AUG"):
    if "blaFOX" not in cat_fox[d]:
        cat_fox[d].append("blaFOX")
Xi, Yi, s_int, _ = K.load_internal()
tong = {"FN": 0, "FP": 0}
for ten, Xc, Yc in (("ngoai", X, Y), ("noi bo", Xi, Yi)):
    for d in ("AMP", "AUG"):
        yy = Yc[d].dropna(); t = yy.to_numpy() > 0
        r0 = K.rule_pred(Xc.loc[yy.index], c1, d); r1 = K.rule_pred(Xc.loc[yy.index], cat_fox, d)
        dfn = int((t & ~r1).sum()) - int((t & ~r0).sum()); dfp = int((~t & r1).sum()) - int((~t & r0).sum())
        tong["FN"] += dfn; tong["FP"] += dfp
        print(f"  {ten} {d}: bo sot {int((t & ~r0).sum())} -> {int((t & ~r1).sum())} | bao nham {int((~t & r0).sum())} -> "
              f"{int((~t & r1).sum())}")
    fx = Xc.index[Xc["blaFOX"] > 0]
    print(f"  {ten}: {len(fx)} bo gen mang blaFOX")
    for g in fx:
        lab_ = {d: (None if pd.isna(Yc.at[g, d]) else int(Yc.at[g, d])) for d in ("AMP", "AUG", "AXO", "FOX")}
        print(f"    {g} | {lab_} | ho: {' '.join(Xc.columns[Xc.loc[g].to_numpy() > 0])}")
print(f"AT4 du doan: bo sot giam it nhat 1, bao nham tang khong qua 1, gop hai cohort -> bo sot {tong['FN']:+d}, "
      f"bao nham {tong['FP']:+d} -> {'dat' if tong['FN'] <= -1 and tong['FP'] <= 1 else 'TRUOT'}")

# ================================================================== HAU NGHIEM (khong cham)
print("\n" + "=" * 30, "HAU NGHIEM, khong cham: tap don cua ant tinh theo chung (gop ban trung BioSample)")
rc = pd.read_csv(ROOT / "results/gr1_reannot_20261120/unified_raw_calls.csv", dtype=str)
bs = rc[rc.cohort == "external"].set_index("key").biosample_acc
sk = solo[solo].index
t2 = pd.DataFrame({"serovar": sv.reindex(sk), "bs": bs.reindex(sk), "khang": y.reindex(sk)})
g2 = t2.groupby("serovar").agg(khoa=("bs", "size"), chung=("bs", "nunique"))
g2["chung_khang"] = t2[t2.khang > 0].groupby("serovar").bs.nunique().reindex(g2.index).fillna(0).astype(int)
print(g2.to_string())
print(f"tong: {len(t2)} khoa, {t2.bs.nunique()} chung, {t2[t2.khang > 0].bs.nunique()} chung khang")
