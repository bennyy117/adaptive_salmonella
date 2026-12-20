"""Dot EL: lap lai dot EI o cohort ngoai, va hoi dieu kien serovar co dang giu khong.

  /c/Python313/python.exe code/gr1_era/part_el.py > results/gr1_era_20261215/part_el_console.txt

Moi dinh nghia chep tu results/gr1_era_20261215/PREREGISTRATION_EL.md.
"""
import re
import sys
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "results/gr1_era_20261215"
sys.path.insert(0, str(ROOT / "code/gr1_catalog"))
import cat as K  # noqa: E402

K.utf8()
pd.set_option("display.width", 250)
BO = {"mdsA", "mdsB"}
_re = re.compile(r"=.*$")
AB = {"ampicillin": "AMP", "amoxicillin/clavulanic acid": "AUG", "ceftriaxone": "AXO",
      "chloramphenicol": "CHL", "sulfisoxazole": "FIS", "cefoxitin": "FOX", "tetracycline": "TET",
      "ciprofloxacin": "CIP", "nalidixic acid": "NAL", "gentamicin": "GEN"}


def tap(x):
    if not isinstance(x, str):
        return ""
    return " ".join(sorted({_re.sub("", t.strip().strip('"')) for t in x.strip('"').split(",") if t.strip()} - BO))


rc = pd.read_csv(ROOT / "results/gr1_reannot_20261120/unified_raw_calls.csv", dtype=str)
ALS = dict(zip(rc.key.astype(str), rc.AMR_genotypes.map(tap)))
Xe, Ye, sve = K.load_external()
raw = pd.read_csv(ROOT / "results/gr1_evidence_20261129/external_amr_raw.csv", dtype=str)
lab = raw[(raw.evidence == "Laboratory Method") & raw.antibiotic.isin(AB)].copy()
lab["drug"] = lab.antibiotic.map(AB)
lab["mic"] = pd.to_numeric(lab.measurement_value, errors="coerce")
lab = lab[lab.mic.notna() & (lab.measurement_unit == "mg/L")]
print(f"ban ghi MIC lab dung duoc: {len(lab)} | bo gen: {lab.genome_id.nunique()} | thuoc: {lab.drug.nunique()}")


def trung_vi_luoi(v):
    """Trung vi nhung luon roi vao mot gia tri co that (so chan thi lay gia tri nho hon o giua)."""
    a = np.sort(np.asarray(v, dtype=float))
    return float(a[(len(a) - 1) // 2])


MIC = {}
for (g, d), q in lab.groupby(["genome_id", "drug"]):
    MIC[(str(g), d)] = trung_vi_luoi(q.mic.to_numpy())
print(f"so cap (bo gen, thuoc) co MIC: {len(MIC)}")

SV = {str(k): v for k, v in sve.items()} if hasattr(sve, "items") else dict(zip(map(str, Xe.index), sve))


def chay(co_serovar):
    nhom = {}
    for k in Xe.index:
        kh = (SV.get(str(k), ""), ALS.get(str(k), "")) if co_serovar else ("", ALS.get(str(k), ""))
        nhom.setdefault(kh, []).append(k)
    ra = []
    for d in K.PRIMARY:
        if d not in Ye.columns:
            continue
        y = Ye[d].dropna()
        ids = [k for k in y.index if (str(k), d) in MIC]
        if len(ids) < 2:
            continue
        luoi = sorted({MIC[(str(k), d)] for k in ids}); hang = {v: i for i, v in enumerate(luoi)}
        co = set(ids)
        hl = {}; cap_lech = cap_tong = 0
        for kh, ks in nhom.items():
            ks2 = [k for k in ks if k in co]
            if len(ks2) < 2:
                continue
            vr = [MIC[(str(k), d)] for k in ks2 if float(y[k]) > 0]
            vs = [MIC[(str(k), d)] for k in ks2 if float(y[k]) <= 0]
            cap_tong += len(ks2) * (len(ks2) - 1) // 2
            cap_lech += len(vr) * len(vs)
            cr = pd.Series(vr).value_counts() if vr else pd.Series(dtype=float)
            cs = pd.Series(vs).value_counts() if vs else pd.Series(dtype=float)
            for a, na in cr.items():
                for b, nb in cs.items():
                    k_ = abs(hang[a] - hang[b]); hl[k_] = hl.get(k_, 0) + na * nb
        ra.append(dict(thuoc=d, co_serovar=co_serovar, bo_gen_co_mic=len(ids), so_luoi=len(luoi),
                       cap_tong=cap_tong, cap_lech=cap_lech,
                       ti_le_lech=cap_lech / max(cap_tong, 1), phan_bo=hl))
    return ra


def tv_trong_so(h):
    if not h:
        return float("nan")
    g = np.array(sorted(h)); w = np.array([h[k] for k in sorted(h)], dtype=float)
    c = np.cumsum(w)
    return float(g[np.searchsorted(c, c[-1] / 2.0)])


res = {}
for co in (True, False):
    ra = chay(co)
    T = pd.DataFrame([{k: v for k, v in r.items() if k != "phan_bo"} for r in ra])
    gop = {}
    for r in ra:
        for k, v in r["phan_bo"].items():
            gop[k] = gop.get(k, 0) + v
    res[co] = (T, gop, ra)
    print("\n" + "=" * 30, "cung serovar" if co else "bo dieu kien serovar")
    print(T.round(5).to_string(index=False))
    n = sum(gop.values())
    print(f"  gop: {int(T.cap_tong.sum())} cap, {n} cap lech nhan ({n/max(T.cap_tong.sum(),1):.5f}), "
          f"trung vi bac luoi {tv_trong_so(gop):.1f}, ti le ke nhau {gop.get(1,0)/max(n,1):.4f}")
    print("  phan bo khoang cach: " + " ".join(f"{k}:{v}" for k, v in sorted(gop.items())))

Tc, gc, _ = res[True]; Tk, gk, _ = res[False]
pd.concat([Tc, Tk]).to_csv(OUT / "el_ngoai_mic.csv", index=False)
nc = sum(gc.values()); nk = sum(gk.values())
tvc = tv_trong_so(gc); kec = gc.get(1, 0) / max(nc, 1)
ti_c = nc / max(int(Tc.cap_tong.sum()), 1); ti_k = nk / max(int(Tk.cap_tong.sum()), 1)
EI = pd.read_csv(OUT / "ei_khoang_cach_mic.csv")
ke_noi = float((EI.ti_le_ke * EI.cap_lech).sum() / EI.cap_lech.sum())
them = int(Tk.cap_tong.sum()) - int(Tc.cap_tong.sum())
print(f"\nnoi bo (dot EI): ti le cap ke nhau {ke_noi:.4f} | ngoai: {kec:.4f}")
print(f"ti le cap lech nhan: cung serovar {ti_c:.5f} | bo serovar {ti_k:.5f} | "
      f"so cap them khi bo serovar: {them}")

print("=" * 30, "cham du doan")
P = [("EL1", tvc >= 2, f"trung vi bac luoi ngoai {tvc:.1f}, can tu 2", 70),
     ("EL2", kec > ke_noi, f"ti le ke nhau ngoai {kec:.4f} so voi noi bo {ke_noi:.4f}", 55),
     ("EL3", nc >= 500, f"{nc} cap lech nhan co MIC hai ben, can tu 500", 60),
     ("EL4", ti_k > ti_c, f"bo serovar {ti_k:.5f} so voi cung serovar {ti_c:.5f}", 60)]
for n_, ok, vi, tin in P:
    print(f"{n_} (tin {tin}): {'DAT' if ok else 'TRUOT'} | {vi}")
