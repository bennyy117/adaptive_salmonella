"""Dot FB: sau khi thu hep thi ca quy trinh con lai gi (dem thu ba muoi hai).

  /c/Python313/python.exe code/gr1_era/part_fb.py > results/gr1_era_20261219/part_fb_console.txt

Moi dinh nghia chep tu results/gr1_era_20261219/PREREGISTRATION_FB.md.
Ban chot chi dinh dung hep_noi tren tap o ngoai vi do la chieu duy nhat khong ro ri. Dot FA cho
thay chieu ay LAM XAU DI, nhung van phai chay dung nhu da chot, va bao cao them ban hep_ngoai
trong mau de nguoi doc thay ca hai.
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "results/gr1_era_20261219"
sys.path.insert(0, str(ROOT / "code/gr1_catalog")); sys.path.insert(0, str(ROOT / "code/gr1_era"))
import cat as K      # noqa: E402
import ngoai30 as N  # noqa: E402
import hepdm as H    # noqa: E402

K.utf8()
pd.set_option("display.width", 260)
ALS, SV, nam, Xe, Ye, cat_noi, cat_ngoai, Xi, Yi = N.nap()
nams = N.nam_co_o(ALS, nam, Xe, Ye)


def ap(cat, caps):
    moi = {k: list(v) for k, v in cat.items()}
    for d, f in caps:
        if f in moi.get(d, []):
            moi[d].remove(f)
    return moi


hep_no_caps = [(r.thuoc, r.ho_gene) for _, r in pd.read_csv(OUT / "fa_duong_noi_bo.csv").iterrows()]
hep_ng_caps = [(r.thuoc, r.ho_gene) for _, r in pd.read_csv(OUT / "ez_duong_tham_lam.csv").iterrows()]
BANS = {"danh muc nen": [], "hep hoc o noi bo (chuyen sang)": hep_no_caps,
        "hep hoc o ngoai (trong mau)": hep_ng_caps}

rows = []
for ten, caps in BANS.items():
    cat = ap(cat_noi, caps)
    o = bat = sai = saibat = sot = nham = 0
    for d in K.PRIMARY:
        if d not in Ye.columns:
            continue
        y = Ye[d].dropna()
        kho = {}
        for k in y.index:
            sk = str(k)
            if pd.isna(nam.get(sk, np.nan)) or not ALS.get(sk, ""):
                continue
            kho.setdefault((SV.get(sk, ""), ALS[sk]), []).append((int(nam[sk]), float(y[k]) > 0))
        ids = [k for k in y.index if not pd.isna(nam.get(str(k), np.nan))
               and int(nam[str(k)]) > nams[0] and ALS.get(str(k), "")]
        if not ids:
            continue
        yv = np.array([float(y[k]) > 0 for k in ids])
        lu = K.rule_pred(Xe.loc[ids], cat, d)
        fl = np.array([any(n_ < int(nam[str(k)]) and v == (not yv[i])
                           for n_, v in kho.get((SV.get(str(k), ""), ALS[str(k)]), []))
                       for i, k in enumerate(ids)])
        s_ = yv != lu
        o += len(ids); bat += int(fl.sum()); sai += int(s_.sum()); saibat += int((s_ & fl).sum())
        sot += int((yv & ~lu).sum()); nham += int(((~yv) & lu).sum())
    rows.append(dict(danh_muc=ten, o=o, o_sai_truoc=sai, bo_sot=sot, bao_nham=nham,
                     do_lai=bat, o_sai_bat=saibat, o_sai_con=sai - saibat,
                     ti_le_bat=saibat / max(sai, 1), gia=bat / max(saibat, 1)))
T = pd.DataFrame(rows)
T.round(5).to_csv(OUT / "fb_ca_quy_trinh.csv", index=False)
print(T.round(4).to_string(index=False))
nen = T[T.danh_muc == "danh muc nen"].iloc[0]
ch = T[T.danh_muc.str.startswith("hep hoc o noi bo")].iloc[0]
tm = T[T.danh_muc.str.startswith("hep hoc o ngoai")].iloc[0]
print(f"\nban chuyen sang (hep_noi tren cohort ngoai): {int(ch.o_sai_truoc)} o sai truoc, "
      f"{int(ch.do_lai)} lan do lai, {int(ch.o_sai_con)} o sai con lai, ti le bat {ch.ti_le_bat:.4f}, "
      f"gia {ch.gia:.1f}")
print(f"ban trong mau (hep_ngoai tren cohort ngoai): {int(tm.o_sai_truoc)} o sai truoc, "
      f"{int(tm.o_sai_con)} o sai con lai, ti le bat {tm.ti_le_bat:.4f}, gia {tm.gia:.1f}")

print("=" * 30, "cham du doan")
P = [("FB1", ch.o_sai_con < 79, f"o sai con lai {int(ch.o_sai_con)}, can duoi 79", 65),
     ("FB2", ch.ti_le_bat > 0.2100, f"ti le bat {ch.ti_le_bat:.4f}, can tren 0,2100", 55),
     ("FB3", ch.gia > 12.6, f"gia {ch.gia:.1f}, can tren 12,6", 62),
     ("FB4", ch.o_sai_con > 18, f"o sai con lai {int(ch.o_sai_con)}, can hon gap doi 9", 50)]
for n, ok, vi, tin in P:
    print(f"{n} (tin {tin}): {'DAT' if ok else 'TRUOT'} | {vi}")
