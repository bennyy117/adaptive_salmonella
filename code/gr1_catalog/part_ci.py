"""Dot CI: tinh trung gian la khang o cohort ngoai, luat co thua khong (dem thu muoi chin).

  /c/Python313/python.exe code/gr1_catalog/part_ci.py > results/gr1_catalog_20261208/part_ci_console.txt

Moi dinh nghia chep tu results/gr1_catalog_20261208/PREREGISTRATION_CI.md.
"""
import re
import sys
import time
import warnings
from collections import Counter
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
T0 = time.time()
CS = [0.01, 0.03, 0.1, 0.3, 1.0, 3.0, 10.0]
HAT = [20261208, 1, 2]
Xe, Ye, sv = K.load_external()
keys = list(Xe.index); X = Xe.to_numpy().astype(float)
TEN = {"AMP": "ampicillin", "AUG": "amoxicillin/clavulanic acid", "AXO": "ceftriaxone", "CHL": "chloramphenicol",
       "FIS": "sulfisoxazole", "FOX": "cefoxitin", "TET": "tetracycline", "NAL": "nalidixic acid", "GEN": "gentamicin"}
SMAX = {"AMP": 8, "AUG": 8, "AXO": 1, "CHL": 8, "FIS": 256, "FOX": 8, "TET": 4, "NAL": 16, "GEN": 4}
BT = pd.read_csv(OUT / "av_bang_allele.csv")
thuoc_of = {a: (set(t.split()) if isinstance(t, str) else set()) for a, t in zip(BT.allele, BT.thuoc)}
rc = pd.read_csv(ROOT / "results/gr1_reannot_20261120/unified_raw_calls.csv", dtype=str)
al_by = {k: {re.sub(r"=.*$", "", t.strip().strip('"')) for t in str(x if isinstance(x, str) else "").strip('"').split(",") if t.strip()}
         for k, x in zip(rc.key, rc.AMR_genotypes)}
raw = pd.read_csv(ROOT / "results/gr1_evidence_20261129/external_amr_raw.csv", dtype=str)
raw = raw[raw.genome_id.isin(keys) & (raw.evidence != "Computational Method")]


def so(v):
    try:
        return float(str(v).split("/")[0])
    except ValueError:
        return np.nan


def nhan_gop(d):
    r = raw[raw.antibiotic == TEN[d]]; y = {}
    chu = r[r.resistant_phenotype.isin(["Resistant", "Susceptible", "Intermediate"])]
    for g, q in chu.groupby("genome_id"):
        c = Counter(1 if p in ("Resistant", "Intermediate") else 0 for p in q.resistant_phenotype).most_common()
        if len(c) > 1 and c[0][1] == c[1][1]:
            continue
        y[g] = c[0][0]
    m = r[(r.evidence == "Laboratory Method") & (r.measurement_unit == "mg/L") & ~r.genome_id.isin(list(y))]
    for g, q in m.groupby("genome_id"):
        vals = []
        for sg, v in zip(q.measurement_sign, q.measurement_value):
            v = so(v); sg = sg.strip() if isinstance(sg, str) else ""
            if np.isnan(v):
                continue
            if sg in ("<=", "<"):
                if v <= SMAX[d]:
                    vals.append(0)
            elif sg in (">", ">="):
                if v >= SMAX[d]:
                    vals.append(1)
            else:
                vals.append(1 if v > SMAX[d] else 0)
        if vals:
            c = Counter(vals).most_common()
            if not (len(c) > 1 and c[0][1] == c[1][1]):
                y[g] = c[0][0]
    return pd.Series(y, dtype=float).reindex(keys)


def f1(t, p):
    tp = int((t & p).sum()); fn = int((t & ~p).sum()); fp = int((~t & p).sum())
    return 2 * tp / max(2 * tp + fn + fp, 1)


def fit(c, tr, y):
    return LogisticRegression(max_iter=5000, solver="liblinear", penalty="l1", C=c, random_state=0).fit(X[tr], y[tr])


def cv(c, idx, y, hat):
    perm = np.random.default_rng(hat).permutation(idx); pr = np.full(len(y), np.nan)
    for f_ in range(5):
        te = perm[f_::5]
        tr = np.setdiff1d(idx, te)
        pr[te] = fit(c, tr, y).predict_proba(X[te])[:, 1] if len(np.unique(y[tr])) > 1 else float(y[tr].mean())
    return pr


def mo_hinh(idx, y):
    best, arg = -1.0, 1.0
    for c in CS:
        pr = cv(c, idx, y, 20261213); v = f1(y[idx] == 1, pr[idx] >= .5)
        if v > best + 1e-12:
            best, arg = v, c
    return np.mean([cv(arg, idx, y, h) for h in HAT], axis=0)


rows = []
for d in TEN:
    yg = nhan_gop(d); yp = Ye[d]
    luat = np.array([any(d in thuoc_of.get(a, set()) for a in al_by.get(k, set())) for k in keys])
    both = yg.notna() & yp.notna()
    out = dict(thuoc=d, o_gop=int(yg.notna().sum()), o_ca_hai=int(both.sum()), doi_nhan=int((yg[both] != yp[both]).sum()))
    for nh, yv in (("gop", yg), ("du_an", yp)):
        ok = yv.notna().to_numpy(); y = np.where(ok, yv.to_numpy(), 0).astype(int); idx = np.where(ok)[0]
        t = y[idx] == 1; L = luat[idx]; p = mo_hinh(idx, y)[idx] >= .5
        out.update({f"R_{nh}": int(t.sum()), f"FN_luat_{nh}": int((t & ~L).sum()), f"FP_luat_{nh}": int((~t & L).sum()),
                    f"FN_mh_{nh}": int((t & ~p).sum()), f"FP_mh_{nh}": int((~t & p).sum())})
        if nh == "du_an":
            cb = both.to_numpy()[idx]
            out["FN_luat_du_an_cung_tap"] = int((t & ~L & cb).sum())
            yy = yg.to_numpy()[idx]
            out["FN_luat_gop_cung_tap"] = int(((yy == 1) & ~L & cb).sum())
    rows.append(out)
    print(f"   ... {d} xong, {time.time()-T0:.0f}s", flush=True)
S = pd.DataFrame(rows); S.to_csv(OUT / "ci_trung_gian_ngoai.csv", index=False)
pd.set_option("display.width", 240)
print(S.to_string(index=False))
t = S.sum(numeric_only=True)
tl_g, tm_g = int(t.FN_luat_gop + t.FP_luat_gop), int(t.FN_mh_gop + t.FP_mh_gop)
tl_p, tm_p = int(t.FN_luat_du_an + t.FP_luat_du_an), int(t.FN_mh_du_an + t.FP_mh_du_an)
print(f"\ngop chin thuoc | nhan gop trung gian: luat {int(t.FN_luat_gop)}+{int(t.FP_luat_gop)}={tl_g}, mo hinh "
      f"{int(t.FN_mh_gop)}+{int(t.FP_mh_gop)}={tm_g} | nhan du an: luat {tl_p}, mo hinh {tm_p}")
print(f"o doi nhan {int(t.doi_nhan)} tren {int(t.o_ca_hai)} o co ca hai | bo sot cua luat tren cung tap: du an {int(t.FN_luat_du_an_cung_tap)}, "
      f"gop {int(t.FN_luat_gop_cung_tap)}")
print("\n" + "=" * 30, "cham du doan")
print(f"CI1 du doan: nhan gop, luat it tong loi hon mo hinh -> {tl_g} so voi {tm_g} -> {'dat' if tl_g < tm_g else 'TRUOT'}")
r2 = t.doi_nhan / t.o_ca_hai
print(f"CI2 du doan: o doi nhan nhieu nhat 3 phan tram -> {r2:.4f} -> {'dat' if r2 <= 0.03 else 'TRUOT'}")
a, b = t.FN_luat_du_an_cung_tap, t.FN_luat_gop_cung_tap
print(f"CI3 du doan: bo sot cua luat tang duoi mot nua tren cung tap -> {int(a)} sang {int(b)} -> {'dat' if b < 1.5 * a else 'TRUOT'}")
print(f"\nxong, {time.time()-T0:.0f}s")

print("\n" + "=" * 30, "HAU NGHIEM (sau khi cham): ca duong AUG theo nhan gop ma luat bo sot, o cohort ngoai")
yg = nhan_gop("AUG")
luatA = pd.Series([any("AUG" in thuoc_of.get(a, set()) for a in al_by.get(k, set())) for k in keys], index=keys)
miss = (yg == 1) & ~luatA
print(f"bo sot {int(miss.sum())} tren {int((yg == 1).sum())} ca duong")
for f in [c for c in Xe.columns if c.startswith("bla")]:
    h = Xe[f] > 0
    print(f"   {f:10s} bo sot mang {int((miss & h).sum()):3d} | ca am mang {int(((yg == 0) & h).sum()):4d}")
mvals = raw[(raw.antibiotic == TEN["AUG"]) & (raw.evidence == "Laboratory Method")].copy()
mvals["v"] = mvals.measurement_value.map(so)
mk = mvals[mvals.genome_id.isin(miss[miss].index)].groupby("genome_id").v.max()
print("MIC lon nhat cua cac ca bo sot:", mk.value_counts().sort_index().to_dict())
svs = pd.Series(np.asarray(sv), index=keys)
print("serovar cua ca bo sot:", svs[miss[miss].index].value_counts().to_dict())
