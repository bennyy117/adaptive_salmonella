"""Phan lam sau cua dot FE: chay lai o co 200, co moi serovar deu du, va kiem lai ti le ngau nhien.

  /c/Python313/python.exe code/gr1_era/part_fe_co_nho.py > results/gr1_era_20261220/part_fe_co_nho_console.txt

Phan nay KHONG nam trong ban chot truoc. Ban chot dat co mau 800 ma khong dem truoc so bo gen moi
serovar; serovar lon nhat chi co 349, nen FE1, FE3, FE4 khong co don vi de chay. Phan nay chay lai
phep so ay o co 200, la co lon nhat ma ca tam serovar deu du, va tang so lan boc ngau nhien o co
800 len 200 de xem ti le 0,06 cua dot FE co phai nhieu khong.
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import hypergeom

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "results/gr1_era_20261220"
sys.path.insert(0, str(ROOT / "code/gr1_catalog")); sys.path.insert(0, str(ROOT / "code/gr1_era"))
import cat as K      # noqa: E402
import ngoai30 as N  # noqa: E402

K.utf8()
pd.set_option("display.width", 260)
ALS, SV, nam, Xe, Ye, cat_noi, cat_ngoai, Xi, Yi = N.nap()
ids = Xe.index.to_numpy()
rng = np.random.default_rng(36)


def soat(mau):
    return K.revise(K.audit(Xe.loc[mau], Ye.loc[mau], K.CN.FAM_DRUG), K.CN.FAM_DRUG)


def cap_khac(cat):
    ra = set()
    for d in K.PRIMARY:
        a = {f for f in K.CN.FAM_DRUG[d] if f in Xe.columns}
        b = {f for f in cat[d] if f in Xe.columns}
        ra |= {(d, f) for f in (a ^ b)}
    return ra


print("=" * 30, "kiem lai ti le ngau nhien o co 800 voi 200 lan boc")
t = 0
for _ in range(200):
    t += int("blaHERA" not in soat(rng.choice(ids, size=800, replace=False))["AXO"])
kv = float(hypergeom.sf(9, len(Xe), 23, 800))
print(f"ngau nhien co 800: thay {t}/200 = {t/200:.3f} | ky vong sieu boi {kv:.3f}")

print("=" * 30, "co mau 200, tung serovar mot, 50 lan boc")
NN, LAN = 200, 50
sv_ids = {}
for k in ids:
    sv_ids.setdefault(SV.get(str(k), ""), []).append(k)
rows = []; cap_rieng = {}
for sv, ks in sorted(sv_ids.items(), key=lambda kv: -len(kv[1])):
    if len(ks) < NN:
        rows.append(dict(mau=sv, so_bo_gen=len(ks), du_co=False, thay=np.nan, ti_le=np.nan))
        continue
    th = 0; caps = set()
    for _ in range(LAN):
        cat = soat(rng.choice(ks, size=NN, replace=False))
        th += int("blaHERA" not in cat["AXO"])
        caps |= cap_khac(cat)
    cap_rieng[sv] = caps
    rows.append(dict(mau=sv, so_bo_gen=len(ks), du_co=True, thay=th, ti_le=th / LAN))
th_ng = 0; caps_ng = set()
for _ in range(LAN):
    cat = soat(rng.choice(ids, size=NN, replace=False))
    th_ng += int("blaHERA" not in cat["AXO"])
    caps_ng |= cap_khac(cat)
rows.append(dict(mau="ngau nhien tam serovar", so_bo_gen=len(ids), du_co=True, thay=th_ng, ti_le=th_ng / LAN))
T = pd.DataFrame(rows)
T.to_csv(OUT / "fe_co_200.csv", index=False)
print(T.to_string(index=False))
du = T[(T.du_co) & (T.mau != "ngau nhien tam serovar")]
print(f"\nserovar du co 200: {len(du)} tren 8 | trung binh ti le thay {du.ti_le.mean():.3f} "
      f"so voi ngau nhien {th_ng/LAN:.3f}")
print(f"so serovar khong bao gio thay trong 50 lan: {int((du.thay == 0).sum())}")
rieng = {sv: sorted(c - caps_ng) for sv, c in cap_rieng.items() if c - caps_ng}
print(f"\ncap ma mau mot serovar sinh ra con mau ngau nhien co 200 khong bao gio sinh ra:")
for sv, c in rieng.items():
    print(f"  {sv}: {c}")
if not rieng:
    print("  khong co")

print("=" * 30, "blaHERA don nam o dau")
khac = [f for f in K.CN.FAM_DRUG["AXO"] if f != "blaHERA" and f in Xe.columns]
y = Ye["AXO"].dropna()
don = [k for k in y.index if float(Xe.at[k, "blaHERA"]) > 0
       and not (Xe.loc[k, khac].to_numpy() > 0).any()]
ph = pd.Series([SV.get(str(k), "") for k in don]).value_counts()
print(f"{len(don)} bo gen mang blaHERA mot minh cho AXO, theo serovar:")
print(ph.to_string())
nn = {k: nam.get(str(k), np.nan) for k in don}
nm = pd.Series([int(v) for v in nn.values() if not pd.isna(v)]).value_counts().sort_index()
print("\ntheo nam thu thap:")
print(nm.to_string())
co_nam = [k for k in Xe.index if not pd.isna(nam.get(str(k), np.nan))]
thu_tu = sorted(co_nam, key=lambda k: (int(nam[str(k)]), str(k)))
print(f"\ntrong 800 bo gen cu nhat co {sum(1 for k in thu_tu[:800] if k in set(don))} bo gen don, "
      f"trong khi 800 bo gen ngau nhien ky vong {23 * 800 / len(Xe):.1f}")
