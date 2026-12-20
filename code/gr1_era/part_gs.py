"""Dem thu nam muoi tam: cham GS1 toi GS4 theo PREREGISTRATION_GS.md. Tim ung vien co che trong chu giai CARD.

  /c/Users/naryl/anaconda3/python.exe -P code/gr1_era/part_gs.py > results/co_che_khac_20270115/part_gs_console.txt
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import fisher_exact

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "results/co_che_khac_20270115"
sys.path.insert(0, str(ROOT / "code/gr1_catalog"))
sys.stdout.reconfigure(encoding="utf-8")
import cat as K  # noqa: E402

pd.set_option("display.width", 240)
X, Y, serovar = K.load_external()
THUOC = [t for t in Y.columns if t in ("AMP", "AUG", "AXO", "CHL", "FIS", "FOX", "TET")]
print(f"cohort ngoai: {len(Y)} bo gen | thuoc: {THUOC}")
S = pd.read_csv(OUT / "gs_card.csv", dtype=str)
co_dong = set(S[S.property != "_KHONG_CO"].genome_id.astype(str))
print(f"\nGS1: bo gen co it nhat mot dong khang thuoc: {len(co_dong)}/{len(Y)} = {len(co_dong) / len(Y):.4f}")
kq = {"GS1": "DAT" if len(co_dong) / len(Y) >= 0.95 else "TRUOT"}
C = S[(S.property != "_KHONG_CO") & (S.source == "CARD")].copy()
C["product"] = C["product"].fillna("")
co = {}
for g, d in C.groupby("genome_id"):
    co[str(g)] = set(d["product"])
print(f"dong CARD: {len(C)} | yeu to khac nhau: {C['product'].nunique()} | bo gen co dong CARD: {len(co)}")
cap, n_thuoc_du = [], 0
for t in THUOC:
    if t not in Y.columns:
        continue
    # bo gen khong mang ho gene nao cua danh muc cho thuoc ay
    fams = [f for f in K.CN.FAM_DRUG.get(t, []) if f in X.columns]
    trong = (X[fams].sum(axis=1) == 0) if fams else pd.Series(True, index=X.index)
    y = Y[t]
    dung = trong & y.notna()
    gs = [str(g) for g in X.index[dung]]
    nhan = {str(g): int(v) for g, v in y[dung].items()}
    khang = [g for g in gs if nhan[g] == 1]; nhay = [g for g in gs if nhan[g] == 0]
    if len(khang) >= 5:
        n_thuoc_du += 1
    yeu_to = sorted({p for g in gs for p in co.get(g, set())})
    for p in yeu_to:
        a = sum(1 for g in khang if p in co.get(g, set()))
        if a < 5:
            continue
        b = len(khang) - a
        c = sum(1 for g in nhay if p in co.get(g, set())); d = len(nhay) - c
        cap.append(dict(thuoc=t, yeu_to=p, khang_co=a, khang=len(khang), nhay_co=c, nhay=len(nhay),
                        ti_le_khang=a / max(len(khang), 1), ti_le_nhay=c / max(len(nhay), 1)))
D = pd.DataFrame(cap)
print(f"\nso cap (thuoc, yeu to) duoc kiem: {len(D)} | so thuoc co tu 5 bo gen khang khong mang gene danh muc: {n_thuoc_du}")
if len(D) < 200 or n_thuoc_du < 3:
    print("khong du theo quy tac rong")
    kq.update({k: "KHONG PHAI PHEP THU" for k in ("GS2", "GS3", "GS4")})
else:
    p = []
    for r in D.itertuples():
        p.append(fisher_exact([[r.khang_co, r.khang - r.khang_co], [r.nhay_co, r.nhay - r.nhay_co]], alternative="greater")[1])
    D["p"] = p
    nguong = 0.05 / len(D)
    D["vuot"] = D.p < nguong
    D = D.sort_values("p")
    D.to_csv(OUT / "gs_cap.csv", index=False)
    print(f"nguong Bonferroni: {nguong:.3e} | so cap vuot: {int(D.vuot.sum())}")
    print("\nmuoi cap co p nho nhat:")
    print(D.head(10)[["thuoc", "yeu_to", "khang_co", "khang", "nhay_co", "nhay", "ti_le_khang", "ti_le_nhay", "p", "vuot"]].to_string(index=False))
    kq["GS2"] = "DAT" if int(D.vuot.sum()) == 0 else "TRUOT"
    kq["GS3"] = "DAT" if int(D.vuot.sum()) <= 2 else "TRUOT"
    D["chenh"] = D.ti_le_khang - D.ti_le_nhay
    top = D.sort_values("chenh", ascending=False).head(10)
    print("\nmuoi yeu to co chenh ti le lon nhat:")
    print(top[["thuoc", "yeu_to", "ti_le_khang", "ti_le_nhay", "chenh", "p"]].to_string(index=False))
    # Tien dang ky noi ro: "khong yeu to nao la gene mac phai CUA LOP THUOC AY", nen dau hieu phai khop tung thuoc.
    MAC_PHAI = {"AMP": ("beta-lactamase", "carbapenemase", "cephalosporinase"), "AUG": ("beta-lactamase", "carbapenemase", "cephalosporinase"),
                "AXO": ("beta-lactamase", "carbapenemase", "cephalosporinase"), "FOX": ("beta-lactamase", "carbapenemase", "cephalosporinase"),
                "CHL": ("chloramphenicol", "florfenicol", "phenicol"), "FIS": ("dihydropteroate", "sulfonamide", "sulphonamide"),
                "TET": ("tetracycline",)}
    xau = [r for r in top.itertuples() if any(m in str(r.yeu_to).lower() for m in MAC_PHAI.get(r.thuoc, ()))]
    print(f"\nGS4: trong muoi yeu to ay, so yeu to la gene mac phai cua lop thuoc: {len(xau)}")
    for r in xau:
        print(f"   {r.thuoc} | {r.yeu_to}")
    kq["GS4"] = "DAT" if not xau else "TRUOT"
print("\nTONG KET:", kq)
pd.Series(kq).to_csv(OUT / "gs_ket_qua.csv", header=["ket_qua"])
