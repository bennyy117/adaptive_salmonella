"""Dot EI: sinh doi lech nhan cach nhau bao xa tren thang MIC (dem thu hai muoi tam).

  /c/Python313/python.exe code/gr1_era/part_ei.py > results/gr1_era_20261215/part_ei_console.txt

Moi dinh nghia chep tu results/gr1_era_20261215/PREREGISTRATION_EI.md.
"""
import re
import sys
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "results/gr1_era_20261215"
sys.path.insert(0, str(ROOT / "code/gr1_catalog")); sys.path.insert(0, str(ROOT / "code/gr1_residual"))
import cat as K     # noqa: E402
import common as C  # noqa: E402

K.utf8()
pd.set_option("display.width", 250)
BO = {"mdsA", "mdsB"}
_re = re.compile(r"=.*$")


def tap(x):
    if not isinstance(x, str):
        return ""
    return " ".join(sorted({_re.sub("", t.strip().strip('"')) for t in x.strip('"').split(",") if t.strip()} - BO))


rc = pd.read_csv(ROOT / "results/gr1_reannot_20261120/unified_raw_calls.csv", dtype=str)
ALS = dict(zip(rc.key.astype(str), rc.AMR_genotypes.map(tap)))
s, _, _ = C.load()
Xi, Yi, _, _ = K.load_internal()

NHOM = {}
for k in Xi.index:
    NHOM.setdefault(ALS.get(str(k), ""), []).append(k)
print(f"cohort noi bo: {len(Xi)} bo gen, {len(NHOM)} nhom sinh doi, "
      f"{sum(1 for v in NHOM.values() if len(v) > 1)} nhom co tu hai bo gen tro len")


def trung_vi_co_trong_so(gia_tri, trong_so):
    """Trung vi cua phan bo roi rac co trong so (quy uoc: gia tri dau tien dat nua tich luy)."""
    o = np.argsort(gia_tri)
    g, w = np.asarray(gia_tri)[o], np.asarray(trong_so, dtype=float)[o]
    c = np.cumsum(w)
    return float(g[np.searchsorted(c, c[-1] / 2.0)]) if c[-1] > 0 else float("nan")


print("=" * 30, "EI1, EI2, EI3: khoang cach giua hai ben cua cap lech nhan")
rows = []
for d in K.PRIMARY:
    y = Yi[d].dropna()
    mic = s[f"{d}_mic"]
    ids = [k for k in y.index if not np.isnan(mic.get(k, np.nan))]
    luoi = sorted(set(float(mic[k]) for k in ids))
    hang = {v: i for i, v in enumerate(luoi)}
    vach = min((float(mic[k]) for k in ids if float(y[k]) > 0), default=float("nan"))
    hl, wl = {}, {}         # histogram khoang cach: lech nhan, trung nhan
    hp, wp = {}, {}
    thap = 0                # so cap lech nhan ma ben khong khang nam o dai luoi
    for al, ks in NHOM.items():
        ks2 = [k for k in ks if k in y.index and k in set(ids)]
        if len(ks2) < 2:
            continue
        vr = [float(mic[k]) for k in ks2 if float(y[k]) > 0]
        vs = [float(mic[k]) for k in ks2 if float(y[k]) <= 0]
        cr = pd.Series(vr).value_counts() if vr else pd.Series(dtype=float)
        cs = pd.Series(vs).value_counts() if vs else pd.Series(dtype=float)
        for a, na in cr.items():
            for b, nb in cs.items():
                k_ = abs(hang[a] - hang[b]); hl[k_] = hl.get(k_, 0) + na * nb
                wl[abs(np.log2(a) - np.log2(b))] = wl.get(abs(np.log2(a) - np.log2(b)), 0) + na * nb
                if b == luoi[0]:
                    thap += na * nb
        for c_ in (cr, cs):
            vals = list(c_.items())
            for i, (a, na) in enumerate(vals):
                hp[0] = hp.get(0, 0) + na * (na - 1) // 2
                for b, nb in vals[i + 1:]:
                    k_ = abs(hang[a] - hang[b]); hp[k_] = hp.get(k_, 0) + na * nb
    nl = sum(hl.values()); npa = sum(hp.values())
    tv = trung_vi_co_trong_so(list(hl), list(hl.values())) if nl else float("nan")
    tvp = trung_vi_co_trong_so(list(hp), list(hp.values())) if npa else float("nan")
    tvw = trung_vi_co_trong_so(list(wl), list(wl.values())) if nl else float("nan")
    ke = hl.get(1, 0) / nl if nl else float("nan")
    rows.append(dict(thuoc=d, luoi="/".join(f"{v:g}" for v in luoi), vach=vach, cap_lech=nl, cap_trung=npa,
                     tv_bac_luoi=tv, tv_pha_loang=tvw, ti_le_ke=ke, tv_bac_trung_nhan=tvp,
                     ti_le_ben_thap=thap / nl if nl else float("nan")))
    HL = hl
    rows[-1]["phan_bo"] = " ".join(f"{k}:{v}" for k, v in sorted(HL.items()))
T = pd.DataFrame(rows)
T.round(5).to_csv(OUT / "ei_khoang_cach_mic.csv", index=False)
print(T.drop(columns="phan_bo").round(4).to_string(index=False))
print("\nphan bo khoang cach bac luoi cua cap lech nhan, theo thuoc:")
for r in rows:
    print(f"  {r['thuoc']}: {r['phan_bo']}")

tong_lech = int(T.cap_lech.sum())
gop = {}
for d, r in zip(T.thuoc, rows):
    for kv in r["phan_bo"].split():
        a, b = kv.split(":"); gop[int(a)] = gop.get(int(a), 0) + int(b)
tv_gop = trung_vi_co_trong_so(list(gop), list(gop.values()))
ke_gop = gop.get(1, 0) / tong_lech
thap_gop = float((T.ti_le_ben_thap * T.cap_lech).sum() / tong_lech)
print(f"\ngop bay thuoc: {tong_lech} cap lech nhan | trung vi bac luoi {tv_gop:.1f} | "
      f"ti le ke nhau {ke_gop:.4f} | ti le ben khong khang o day luoi {thap_gop:.4f}")
du = T[T.cap_lech >= 10]
print(f"so thuoc du 10 cap de cham rieng: {len(du)} tren 7 | so thuoc co trung vi bac luoi tu 2: "
      f"{int((du.tv_bac_luoi >= 2).sum())}")

print("=" * 30, "cham du doan")
P = [("EI1", tv_gop >= 2, f"trung vi bac luoi gop {tv_gop:.1f}, can tu 2", 85),
     ("EI2", ke_gop < 0.25, f"ti le cap ke nhau {ke_gop:.4f}, can duoi 0,25", 70),
     ("EI3", bool((du.tv_bac_luoi >= 2).all()) and len(du) == 7,
      f"{int((du.tv_bac_luoi >= 2).sum())} tren {len(du)} thuoc du cap co trung vi tu 2", 60),
     ("EI4", thap_gop > 0.60, f"ben khong khang o day luoi {thap_gop:.4f}, can tren 0,60", 60)]
for n, ok, vi, tin in P:
    print(f"{n} (tin {tin}): {'DAT' if ok else 'TRUOT'} | {vi}")
