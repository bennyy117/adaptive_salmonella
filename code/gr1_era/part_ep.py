"""Dot EP: quy trinh giao co song qua chinh sach gop khong (dem thu hai muoi chin).

  /c/Python313/python.exe code/gr1_era/part_ep.py > results/gr1_era_20261216/part_ep_console.txt

Moi dinh nghia chep tu results/gr1_era_20261216/PREREGISTRATION_EP.md.
"""
import re
import sys
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "results/gr1_era_20261216"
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
Xe, Ye, _ = K.load_external()
CAT = K.revise(K.audit(Xe, Ye, K.CN.FAM_DRUG), K.CN.FAM_DRUG)
nam = s.year


def nhan(chinh_sach, d):
    """Tra ve Series nhan nhi phan cho thuoc d theo chinh sach 'vut' hoac 'gop'."""
    y = Yi[d].dropna().astype(float) > 0
    if chinh_sach == "gop":
        cl = s[f"{d}_c"].loc[Xi.index]
        them = pd.Series(True, index=[k for k, f in zip(Xi.index, cl == "I") if f])
        y = pd.concat([y, them])
    return y


def chay(chinh_sach):
    rows = []
    for Ynam in sorted(int(v) for v in nam.unique())[1:]:
        o = bat = sai = sai_bat = khang = 0
        for d in K.PRIMARY:
            y = nhan(chinh_sach, d)
            kho = {}
            for k in y.index:
                if nam[k] < Ynam and ALS.get(str(k), ""):
                    kho.setdefault(ALS[str(k)], set()).add(bool(y[k]))
            ids = [k for k in y.index if nam[k] == Ynam and ALS.get(str(k), "")]
            if not ids:
                continue
            yv = y[ids].to_numpy().astype(bool)
            lu = K.rule_pred(Xi.loc[ids], CAT, d)
            fl = np.array([(ALS[str(k)] in kho) and ((not yv[i]) in kho[ALS[str(k)]]) for i, k in enumerate(ids)])
            s_ = yv != lu
            o += len(ids); bat += int(fl.sum()); sai += int(s_.sum()); sai_bat += int((s_ & fl).sum())
            khang += int(yv.sum())
        rows.append(dict(chinh_sach=chinh_sach, nam=Ynam, o=o, khang=khang, o_sai_truoc=sai,
                         do_lai=bat, o_sai_con=sai - sai_bat))
    return rows


R = pd.DataFrame(chay("vut") + chay("gop"))
R.to_csv(OUT / "ep_hai_chinh_sach.csv", index=False)
for cs in ("vut", "gop"):
    q = R[R.chinh_sach == cs]
    print(f"\nchinh sach {cs}:")
    print(q.drop(columns="chinh_sach").to_string(index=False))
    tr, dl, con = int(q.o_sai_truoc.sum()), int(q.do_lai.sum()), int(q.o_sai_con.sum())
    print(f"  gop bay nam: {int(q.o.sum())} o, {int(q.khang.sum())} o khang, {tr} o sai truoc, "
          f"{dl} lan do lai, {con} o sai con lai, cat {1 - con/max(tr,1):.4f}, gia {dl/max(tr-con,1):.1f}")

v = R[R.chinh_sach == "vut"]; g = R[R.chinh_sach == "gop"]
tr_v, dl_v, con_v = int(v.o_sai_truoc.sum()), int(v.do_lai.sum()), int(v.o_sai_con.sum())
tr_g, dl_g, con_g = int(g.o_sai_truoc.sum()), int(g.do_lai.sum()), int(g.o_sai_con.sum())
cat_g = 1 - con_g / max(tr_g, 1)
gia_v = dl_v / max(tr_v - con_v, 1); gia_g = dl_g / max(tr_g - con_g, 1)

print("=" * 30, "EP4: soat lai danh muc tren chinh nhan gop cua cohort noi bo")
# audit() chay tren moi thuoc trong K.DRUGS va bo qua thuoc khong co nhan nao,
# nen ba thuoc con lai duoc them vao duoi dang cot rong.
Yg = pd.DataFrame({d: nhan("gop", d) for d in K.PRIMARY})
for d in K.DRUGS:
    if d not in Yg.columns:
        Yg[d] = np.nan
cat_noi = K.revise(K.audit(Xi, Yg, K.CN.FAM_DRUG), K.CN.FAM_DRUG)
khac = []
for d in K.PRIMARY:
    a, b = set(CAT.get(d, [])), set(cat_noi.get(d, []))
    for f in sorted(b - a):
        khac.append((d, f, "chi danh muc noi bo co"))
    for f in sorted(a - b):
        khac.append((d, f, "chi danh muc ngoai co"))
pd.DataFrame(khac, columns=["thuoc", "ho_gene", "o_dau"]).to_csv(OUT / "ep_cho_khac_danh_muc.csv", index=False)
them = [x for x in khac if x[2] == "chi danh muc noi bo co"]
print(f"so cho khac giua hai danh muc: {len(khac)}, trong do {len(them)} cap chi danh muc noi bo co")
for x in khac:
    print("  ", x)

print("=" * 30, "cham du doan")
P = [("EP1", cat_g >= 0.30, f"chinh sach gop cat {cat_g:.4f} so o sai, can tu 0,30", 70),
     ("EP2", gia_g > gia_v, f"gia gop {gia_g:.1f} so voi vut {gia_v:.1f}", 60),
     ("EP3", (dl_g - dl_v) / max(dl_v, 1) < 0.20, f"so o danh dau {dl_v} len {dl_g}, tang {(dl_g-dl_v)/max(dl_v,1):.4f}", 55),
     ("EP4", len(them) >= 1, f"{len(them)} cap (thuoc, ho gene) chi danh muc noi bo co", 50)]
for n, ok, vi, tin in P:
    print(f"{n} (tin {tin}): {'DAT' if ok else 'TRUOT'} | {vi}")
