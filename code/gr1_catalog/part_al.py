"""Dot AL: danh muc sua co khop qua vao cohort da do ra no khong.

  python code/gr1_catalog/part_al.py > results/gr1_catalog_20261208/part_al_console.txt

Bon dong cua danh muc sua duoc do ra tren cohort ngoai roi cham tren cohort ngoai. Dot nay do
tinh on dinh cua thu tuc do ay: bo mot serovar ra khoi phep do, roi cham tren chinh serovar ay.
Moi dinh nghia chep tu PREREGISTRATION_AL.md.
"""
import sys
import warnings
from pathlib import Path
import numpy as np
import pandas as pd

warnings.filterwarnings("ignore")
ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "results/gr1_catalog_20261208"
sys.path.insert(0, str(ROOT / "code/gr1_catalog"))
sys.path.insert(0, str(ROOT / "code/gr1_residual"))
import cat as K    # noqa: E402

K.utf8()
X, Y, sv = K.load_external()
GOC = {d: list(v) for d, v in K.CN.FAM_DRUG.items()}
a_full = K.audit(X, Y, K.CN.FAM_DRUG)
SUA = K.revise(a_full, K.CN.FAM_DRUG)
src = pd.read_csv(ROOT / "results/gr1_residual_20261206/external_labels_lab_plus_mic_clsi_source.csv",
                  dtype=str, index_col=0).reindex(X.index)


def doi(cat_a, cat_b):
    """Cac dong khac nhau giua hai danh muc, dang (thuoc, ho, bo/them)."""
    out = []
    for d in K.DRUGS:
        for f in set(cat_a[d]) - set(cat_b[d]):
            out.append((d, f, "bo"))
        for f in set(cat_b[d]) - set(cat_a[d]):
            out.append((d, f, "them"))
    return sorted(out)


print("bon dong cua danh muc sua trong mau:")
for d, f, k in doi(GOC, SUA):
    print(f"  {k} {f} {'khoi' if k == 'bo' else 'vao'} {d}")


def cham(cat, rows, chi_mic=False):
    """Dem o bo sot va o bao nham tren cac dong rows."""
    fn = fp = R = n = 0
    for d in K.DRUGS:
        y = Y[d].reindex(rows).dropna()
        if chi_mic:
            y = y[src[d].reindex(y.index) == "MIC"]
        if not len(y):
            continue
        p = K.rule_pred(X.loc[y.index], cat, d)
        yb = y.to_numpy() > 0
        fn += int((yb & ~p).sum()); fp += int((~yb & p).sum())
        R += int(yb.sum()); n += len(y)
    return dict(FN=fn, FP=fp, sai=fn + fp, R=R, n=n)


SV = sorted(sv.dropna().unique())
rows, lines = [], {}
for s_ in SV:
    te = sv.index[sv == s_]
    tr = sv.index[sv != s_]
    a_lo = K.audit(X, Y, K.CN.FAM_DRUG, rows_keep=tr)
    cat_lo = K.revise(a_lo, K.CN.FAM_DRUG)
    lines[s_] = doi(GOC, cat_lo)
    r = dict(serovar=s_, n_bo_gen=len(te), n_dong=len(lines[s_]))
    for ten, cat in (("goc", GOC), ("boS", cat_lo), ("trong_mau", SUA)):
        for suffix, mic in (("", False), ("_mic", True)):
            v = cham(cat, te, chi_mic=mic)
            if suffix == "":
                r[f"sai_{ten}"] = v["sai"]; r[f"FN_{ten}"] = v["FN"]; r[f"FP_{ten}"] = v["FP"]
                r["R"] = v["R"]; r["n_o"] = v["n"]
            else:
                r[f"sai_{ten}_mic"] = v["sai"]; r["R_mic"] = v["R"]; r["n_o_mic"] = v["n"]
    rows.append(r)
A = pd.DataFrame(rows)
A.to_csv(OUT / "al_loso.csv", index=False)
print("\n" + "=" * 30, "cham tung serovar bang ba danh muc")
print(A[["serovar", "n_bo_gen", "n_o", "R", "n_dong", "sai_goc", "sai_boS", "sai_trong_mau",
         "FN_goc", "FN_boS", "FN_trong_mau", "FP_goc", "FP_boS", "FP_trong_mau"]].to_string(index=False))

g = A[["sai_goc", "sai_boS", "sai_trong_mau", "sai_goc_mic", "sai_boS_mic",
       "sai_trong_mau_mic", "R", "n_o"]].sum()
print(f"\ngop tam serovar: goc {int(g.sai_goc)} o sai | bo serovar {int(g.sai_boS)} | "
      f"trong mau {int(g.sai_trong_mau)} (tren {int(g.n_o)} o, {int(g.R)} o khang)")
print(f"chi o MIC do that: goc {int(g.sai_goc_mic)} | bo serovar {int(g.sai_boS_mic)} | "
      f"trong mau {int(g.sai_trong_mau_mic)}")

# ---------------------------------------------------------------- AL1 AL4
print("\n" + "=" * 30, "AL1 AL4 bon dong ay co on dinh khong")
bon = doi(GOC, SUA)
dem = {t: sum(1 for s_ in SV if t in lines[s_]) for t in bon}
for t, k in dem.items():
    print(f"  {t[2]} {t[1]} {t[0]}: xuat hien o {k} tren {len(SV)} lan bo serovar")
ok1 = all(k >= 6 for k in dem.values())
print(f"AL1 du doan: moi dong xuat hien o it nhat 6 tren 8 lan -> {sorted(dem.values())} -> "
      f"{'dat' if ok1 else 'TRUOT'}")
la = {t for s_ in SV for t in lines[s_]} - set(bon)
print(f"AL4 du doan: khong lan nao de nghi dong moi -> {len(la)} dong moi "
      f"{sorted(la) if la else ''} -> {'dat' if not la else 'TRUOT'}")
if la:
    for t in sorted(la):
        print(f"    {t[2]} {t[1]} {t[0]}: o {sum(1 for s_ in SV if t in lines[s_])} lan")

# ---------------------------------------------------------------- AL2 AL5
print("\n" + "=" * 30, "AL2 AL5 bo serovar lay lai duoc bao nhieu phan cai thien")
cai_tm = float(g.sai_goc - g.sai_trong_mau); cai_lo = float(g.sai_goc - g.sai_boS)
print(f"cai thien cua danh muc trong mau: {cai_tm:.0f} o; cua danh muc bo serovar: {cai_lo:.0f} o")
ty = cai_lo / cai_tm if cai_tm else np.nan
print(f"AL2 du doan: bo serovar lay lai tu 70 phan tram -> {ty:.1%} -> "
      f"{'dat' if ty >= 0.70 else 'TRUOT'}")
xau = A[A.sai_boS > A.sai_goc]
print(f"AL5 du doan: khong serovar nao bi te di so voi danh muc goc -> "
      f"{len(xau)} serovar te di {list(xau.serovar) if len(xau) else ''} -> "
      f"{'dat' if not len(xau) else 'TRUOT'}")

# ---------------------------------------------------------------- AL3
print("\n" + "=" * 30, "AL3 do doc lap tren cohort noi bo")
Xi, Yi, _, _ = K.load_internal()
a_in = K.audit(Xi, Yi, K.CN.FAM_DRUG)
cat_in = K.revise(a_in, K.CN.FAM_DRUG)
dong_in = doi(GOC, cat_in)
print(f"phep do tren 1.167 bo gen Typhimurium de nghi {len(dong_in)} dong:")
for d, f, k in dong_in:
    r = a_in[(a_in.thuoc == d) & (a_in.ho == f)]
    nd = int(r.n_don.iloc[0]); pd_ = float(r.p_don.iloc[0])
    print(f"  {k} {f} {'khoi' if k == 'bo' else 'vao'} {d}  (n_don {nd}, p_don {pd_:.3f})")
chung = set(dong_in) & set(bon)
print(f"trung voi danh muc sua cua cohort ngoai: {len(chung)} dong {sorted(chung)}")
print(f"AL3 du doan: trung it nhat 2 trong 4 dong -> {len(chung)} -> "
      f"{'dat' if len(chung) >= 2 else 'TRUOT'}")
print("\nvi sao cac dong con lai khong duoc de nghi o noi bo (n_don la so bo gen mang mot minh ho ay):")
for d, f, k in bon:
    r = a_in[(a_in.thuoc == d) & (a_in.ho == f)]
    if len(r):
        rr = r.iloc[0]
        print(f"  {f} {d}: n_don {int(rr.n_don)} (can tu {K.N_MIN}), p_don {rr.p_don:.3f}, "
              f"p_nen {rr.p_nen:.3f}")
    else:
        print(f"  {f} {d}: khong bo gen noi bo nao mang mot minh ho ay")
pd.DataFrame([dict(thuoc=d, ho=f, kieu=k, n_lan=dem[(d, f, k)]) for d, f, k in bon]).to_csv(
    OUT / "al_dong.csv", index=False)
