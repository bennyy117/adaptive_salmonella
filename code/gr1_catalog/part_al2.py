"""Dot AL, phan bo sung: hai chuyen phep bo mot serovar vua lam lo ra.

  python code/gr1_catalog/part_al2.py > results/gr1_catalog_20261208/part_al2_console.txt

(1) Mot trong bon dong chi duoc de nghi o 7 tren 8 lan. Lan thieu la serovar nao, va bo no di thi
    mat bao nhieu? Neu mot dong chi dua tren mot serovar thi phai noi ra.
(2) Phep do doc lap tren cohort noi bo de nghi bo `qnr` khoi `CIP`, mot dong ma phep do tren cohort
    ngoai khong de nghi. Tinh gia cua no o ca hai cohort.

Khong co du doan chot truoc. Day la phep tinh gia cho nguoi giu canon.py.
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
Xi, Yi, _, _ = K.load_internal()

print("=" * 30, "1. dong nao dua tren mot serovar")
SV = sorted(sv.dropna().unique())
for s_ in SV:
    cat_lo = K.revise(K.audit(X, Y, K.CN.FAM_DRUG, rows_keep=sv.index[sv != s_]), K.CN.FAM_DRUG)
    thieu = [(d, f) for d in K.DRUGS for f in set(SUA[d]) ^ set(cat_lo[d])]
    if thieu:
        print(f"  bo {s_}: khac danh muc trong mau o {thieu}")
# ai la bang chung cho dong them ant vao GEN
y = Y["GEN"].dropna()
Xd = X.loc[y.index]
listed = [f for f in K.CN.FAM_DRUG["GEN"] if f in Xd.columns]
other = (Xd[[g for g in listed if g != "ant"]].to_numpy().max(axis=1) > 0)
solo = (Xd["ant"].to_numpy() > 0) & ~other
print(f"\n  bo gen mang mot minh `ant` va co nhan GEN: {int(solo.sum())}, "
      f"trong so ay khang {int(y.to_numpy()[solo].sum())}")
t = pd.DataFrame(dict(serovar=sv.reindex(y.index)[solo].values,
                      khang=y.to_numpy()[solo].astype(int)))
print(t.groupby("serovar").khang.agg(n="size", khang="sum").to_string())

print("\n" + "=" * 30, "2. co nen bo `qnr` khoi `CIP` khong")
for ten, a in (("cohort ngoai", a_full), ("cohort noi bo", K.audit(Xi, Yi, K.CN.FAM_DRUG))):
    r = a[(a.thuoc == "CIP") & (a.ho == "qnr")]
    if len(r):
        rr = r.iloc[0]
        print(f"  {ten}: n_don {int(rr.n_don)}, R_don {int(rr.R_don)}, p_don {rr.p_don:.4f}, "
              f"khoang [{rr.lo:.4f}; {rr.hi:.4f}], p_nen {rr.p_nen:.4f}, "
              f"liet_sai {bool(rr.liet_sai)}")
    else:
        print(f"  {ten}: khong bo gen nao mang mot minh `qnr` co nhan CIP")

cat_q = {d: list(v) for d, v in SUA.items()}
cat_q["CIP"] = [f for f in cat_q["CIP"] if f != "qnr"]
for ten, Xf, Yf in (("cohort ngoai", X, Y), ("cohort noi bo", Xi, Yi)):
    yv = Yf["CIP"].dropna()
    if not len(yv):
        print(f"  {ten}: khong co nhan CIP"); continue
    yb = yv.to_numpy() > 0
    r0 = K.rule_pred(Xf.loc[yv.index], SUA, "CIP")
    r1 = K.rule_pred(Xf.loc[yv.index], cat_q, "CIP")
    print(f"  {ten}: {len(yv)} o co nhan, {int(yb.sum())} khang")
    print(f"    giu qnr: bo sot {int((yb & ~r0).sum())}, bao nham {int((~yb & r0).sum())}")
    print(f"    bo qnr:  bo sot {int((yb & ~r1).sum())}, bao nham {int((~yb & r1).sum())}")

print("\n" + "=" * 30, "3. CIP la thuoc dac biet: khang do dot bien, khong do gene thu nhan")
for ten, Xf, Yf in (("cohort ngoai", X, Y), ("cohort noi bo", Xi, Yi)):
    yv = Yf["CIP"].dropna()
    if not len(yv):
        continue
    yb = yv.to_numpy() > 0
    r = K.rule_pred(Xf.loc[yv.index], SUA, "CIP")
    print(f"  {ten}: luat bo sot {int((yb & ~r).sum())} tren {int(yb.sum())} o khang "
          f"= {(yb & ~r).sum() / max(yb.sum(), 1):.4f}, bao nham {int((~yb & r).sum())}")
print("  (de so, bay thuoc chinh deu la thuoc gene thu nhan; CIP va NAL thi khong)")
