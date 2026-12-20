"""Giai phau phan du (mo ta, dem thu ba muoi sau): moi o sai cua luat o hai cohort thuoc loai nao, theo bang chung doc tho.

  /c/Python313/python.exe -P code/gr1_era/part_giai_phau.py > results/doc_tho_20261224/part_giai_phau_console.txt

Khong co du doan o day. Noi bo: danh muc soat tren cohort ngoai. Ngoai: danh muc soat tren cohort noi bo.
"""
import sys
from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "results/doc_tho_20261224"
O34 = ROOT / "results/doc_tho_20261222"
sys.path.insert(0, str(ROOT / "code/gr1_catalog")); sys.path.insert(0, str(ROOT / "code/gr1_era"))
import cat as K      # noqa: E402
import ngoai30 as N  # noqa: E402

K.utf8()
ALS, SV, nam, Xe, Ye, cat_noi, cat_ngoai, Xi, Yi = N.nap()
fg = pd.read_csv(O34 / "fg_moi_o.csv", dtype=str).fillna(""); fl = pd.read_csv(O34 / "fl_moi_o.csv", dtype=str).fillna("")
fo = pd.read_csv(OUT / "fo_moi_o.csv", dtype=str).fillna("") if (OUT / "fo_moi_o.csv").exists() else pd.DataFrame(columns=["bo_gen", "thuoc", "muc", "ho_trong_luat", "cohort"])
fp = pd.read_csv(OUT / "fp_moi_o.csv", dtype=str).fillna("") if (OUT / "fp_moi_o.csv").exists() else pd.DataFrame(columns=["bo_gen", "thuoc", "trang_thai", "loai"])
fpt = {(r.bo_gen, r.thuoc): (r.trang_thai, r.loai) for _, r in fp.iterrows()}
rows = []
for coh, X, Y, CAT, docthu in (("noi", Xi, Yi, cat_ngoai, fg), ("ngoai", Xe, Ye, cat_noi, fl)):
    dt = {(r.bo_gen, r.thuoc): r.trang_thai for _, r in docthu[docthu.nhom == "bo_sot"].iterrows()}
    ft = {(r.bo_gen, r.thuoc): (r.muc, r.ho_trong_luat) for _, r in fo[fo.cohort == coh].iterrows()}
    for d in K.PRIMARY:
        if d not in Y.columns:
            continue
        y = Y[d].dropna(); lu = K.rule_pred(X.loc[y.index], CAT, d)
        for k, a, b in zip(y.index, y.to_numpy() > 0, lu):
            k = str(k)
            if a and not b:
                trong = ALS.get(k, "") == ""
                t = dt.get((k, d))
                if t is None and coh == "ngoai" and (k, d) in fpt:
                    tt, lo = fpt[(k, d)]
                    t = {"co mat": "co mat" if lo == "lo hong danh muc" else "danh roi", "vet": "vet", "vang": "vang"}[tt]
                if t == "danh roi":
                    loai = "bo sot, gene co trong doc tho ma ban lap rap khong goi (danh roi)"
                elif t == "vet":
                    loai = "bo sot, chi co vet trong doc tho"
                elif t is None:
                    loai = "bo sot, chua soi doc tho" + (" (trong allele)" if trong else " (co allele)")
                elif t == "co mat":
                    loai = "bo sot, gene co trong doc tho (lo hong danh muc)"
                else:
                    loai = "bo sot, gene vang trong doc tho, bo gen trong allele" if trong else "bo sot, gene vang trong doc tho, bo gen co allele khac"
                rows.append(dict(cohort=coh, bo_gen=k, thuoc=d, chieu="bo sot", loai=loai))
            elif (not a) and b:
                m = ft.get((k, d))
                if m is None:
                    loai = "bao nham, chua soi doc tho"
                else:
                    her = "blaHERA" in m[1].split("/") and d == "AXO"
                    loai = f"bao nham, gene muc {m[0]}" + (" (AXO voi blaHERA)" if her else "")
                rows.append(dict(cohort=coh, bo_gen=k, thuoc=d, chieu="bao nham", loai=loai))
R = pd.DataFrame(rows)
R.to_csv(OUT / "giai_phau_moi_o_sai.csv", index=False)
pd.set_option("display.width", 200)
for coh in ("noi", "ngoai"):
    q = R[R.cohort == coh]
    print(f"\n== {coh}: {len(q)} o sai ({int((q.chieu == 'bo sot').sum())} bo sot, {int((q.chieu == 'bao nham').sum())} bao nham) tren "
          f"{q.bo_gen.nunique()} bo gen")
    print(q.groupby(["chieu", "loai"]).agg(o=("thuoc", "size"), bo_gen=("bo_gen", "nunique")).to_string())
m = R[R.chieu == "bo sot"]; sc = m[~m.loai.str.contains("chua soi")]
print(f"\nhai cohort: {len(m)} o bo sot, {len(sc)} o da soi doc tho, {int(sc.loai.str.contains('gene vang').sum())} o vang moi gene da biet cua lop thuoc")
f = R[R.chieu == "bao nham"]; fs = f[~f.loai.str.contains("chua soi")]
print(f"hai cohort: {len(f)} o bao nham, {len(fs)} o da soi, {int(fs.loai.str.contains('muc du').sum())} o gene muc du")
