"""Dot FQ va FR (dem thu ba muoi bay): ti le nen cua gene duoi muc mot ban sao o o goi khang dung, va ti le doc la o bon bo gen dich.

  /c/Python313/python.exe -P code/gr1_era/part_fq_fr.py > results/doc_tho_20261225/part_fq_fr_console.txt

Moi dinh nghia chep tu results/doc_tho_20261225/PREREGISTRATION_FQ_FR.md.
"""
import re
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import fisher_exact

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "results/doc_tho_20261225"
sys.stdout.reconfigure(encoding="utf-8")
pd.set_option("display.width", 230); pd.set_option("display.max_rows", 300)


def ho_du_an(f):
    if f == "blaPSE":
        return "blaCARB"
    if f == "blaHER":
        return "blaHERA"
    for p in ("tet", "sul", "cat", "cmlA", "floR"):
        if f.startswith(p):
            return p
    return re.sub(r"-\d+$", "", f)


def muc(dp, doc):
    if dp >= 0.5:
        return "du"
    if dp >= 0.2 and doc >= 10:
        return "mot phan"
    if dp >= 0.01 and doc >= 3:
        return "vet"
    return "vang"


T = pd.read_csv(OUT / "danh_sach_fq_fr.csv", dtype=str).fillna("")
KQ = {p.stem: pd.read_csv(p) for p in (OUT / "ket_qua_fq").glob("*.csv") if not p.stem.endswith("_hist")}
H = {p.stem[:-5]: np.array([int(x) for x in p.read_text(encoding="utf-8").strip().split(",")]) for p in (OUT / "ket_qua_fq").glob("*_hist.csv")}
mds = {bg: int(df[df.ho.isin(["mdsA", "mdsB"])].doc_ung_ho.sum()) for bg, df in KQ.items()}
kem = sorted(bg for bg, n in mds.items() if n < 50)
print(f"bo gen co ket qua: {len(KQ)} tren {T.bo_gen.nunique()} | bi loai vi duoi 50 doc mds: {kem if kem else 'khong'}")

# ---------- FQ
rows = []
for _, r in T[T.nhom == "fq"].iterrows():
    if r.bo_gen not in KQ or r.bo_gen in kem:
        continue
    df = KQ[r.bo_gen]; luat = set(r.ho_trong_luat.split("/")) - {""}
    q = df[df.ho.map(ho_du_an).isin(luat)]
    if len(q):
        top = q.loc[q.do_phu_tuong_doi.idxmax()]; dp, doc, ho = float(top.do_phu_tuong_doi), int(top.doc_ung_ho), str(top.ho)
    else:
        dp, doc, ho = 0.0, 0, ""
    rows.append(dict(bo_gen=r.bo_gen, cohort=r.cohort, serovar=r.serovar, thuoc=r.thuoc, ho_trong_luat=r.ho_trong_luat, ho_ncbi=ho,
                     do_phu=round(dp, 4), doc=doc, muc=muc(dp, doc)))
Q = pd.DataFrame(rows)
Q.to_csv(OUT / "fq_moi_o.csv", index=False)
print(f"\nFQ: o goi dung phan tich duoc: {len(Q)} (noi bo {int((Q.cohort == 'noi').sum())}, ngoai {int((Q.cohort == 'ngoai').sum())})")
print(Q.groupby(["cohort", "muc"]).size().to_string())
print("\ncac o goi dung khong o muc du:")
print(Q[Q.muc != "du"].to_string(index=False) if (Q.muc != "du").any() else "  khong co")
print("\ntrung vi do phu theo cohort:", Q.groupby("cohort").do_phu.median().round(3).to_dict())

# ---------- FR
fr = {}
for bg, h in H.items():
    if bg in kem:
        continue
    fr[bg] = float(h[:7].sum() / h.sum())
nhom = dict(zip(T.bo_gen, T.nhom)); coh = dict(zip(T.bo_gen, T.cohort)); sv = dict(zip(T.bo_gen, T.serovar))
R = pd.DataFrame([dict(bo_gen=bg, nhom=nhom.get(bg), cohort=coh.get(bg), serovar=sv.get(bg), ti_le_doc_la=round(v, 4)) for bg, v in fr.items()])
R.to_csv(OUT / "fr_ti_le_doc_la.csv", index=False)
dcn = R[(R.nhom == "fq") & (R.cohort == "noi")].ti_le_doc_la; dcg = R[(R.nhom == "fq") & (R.cohort == "ngoai")].ti_le_doc_la
print(f"\nFR: doi chung noi bo {len(dcn)} bo gen: trung vi {dcn.median():.4f}, lon nhat {dcn.max():.4f} | doi chung ngoai {len(dcg)} bo gen: "
      f"trung vi {dcg.median():.4f}, lon nhat {dcg.max():.4f}")
print(R[R.nhom == "fr"].to_string(index=False))
print("doi chung ngoai theo serovar:", R[(R.nhom == "fq") & (R.cohort == "ngoai")].groupby("serovar").ti_le_doc_la.agg(["size", "median", "max"]).round(4).to_dict("index"))

# ---------- cham
print("\n" + "=" * 30 + " cham du doan")
if len(Q) < 80:
    print(f"FQ1 (tin 75): KHONG PHAI PHEP THU | {len(Q)} o"); print(f"FQ3 (tin 65): KHONG PHAI PHEP THU | {len(Q)} o")
else:
    ti = float((Q.muc != "du").mean())
    print(f"FQ1 (tin 75): {'DAT' if ti <= 0.10 else 'TRUOT'} | ti le duoi muc du {ti:.4f} ({int((Q.muc != 'du').sum())}/{len(Q)})")
qn = Q[Q.cohort == "noi"]
if len(qn) < 40:
    print(f"FQ2 (tin 75): KHONG PHAI PHEP THU | {len(qn)} o noi bo")
else:
    a, b = 7, 4; c = int((qn.muc != "du").sum()); d = len(qn) - c
    o, p = fisher_exact([[a, b], [c, d]], alternative="greater")
    print(f"FQ2 (tin 75): {'DAT' if p < 0.05 else 'TRUOT'} | bao nham 7/11, goi dung {c}/{len(qn)}, p mot phia {p:.2e}")
if len(Q) >= 80:
    nv = int(Q.muc.isin(["vet", "vang"]).sum())
    print(f"FQ3 (tin 65): {'DAT' if nv == 0 else 'TRUOT'} | {nv} o goi dung o muc vet hoac vang")
qg = Q[Q.cohort == "ngoai"]
if len(qg) < 20:
    print(f"FQ4 (tin 55): KHONG PHAI PHEP THU | {len(qg)} o ngoai")
else:
    c = int((qg.muc != "du").sum()); d = len(qg) - c
    o, p = fisher_exact([[4, 62], [c, d]], alternative="two-sided")
    print(f"FQ4 (tin 55): {'DAT' if p >= 0.05 else 'TRUOT'} | bao nham 4/66, goi dung {c}/{len(qg)}, p hai phia {p:.4f}")
dich_noi = [g for g in ("GCA_011219865.1_PDT000669545.1", "GCA_011209365.1_PDT000672878.1", "GCA_007078245.1_PDT000250431.2") if g in fr]
if len(dcn) < 20 or len(dich_noi) < 3:
    print(f"FR1 (tin 60): KHONG PHAI PHEP THU | doi chung {len(dcn)}, dich {len(dich_noi)}")
else:
    ok = all(fr[g] <= dcn.max() for g in dich_noi)
    print(f"FR1 (tin 60): {'DAT' if ok else 'TRUOT'} | dich {[round(fr[g], 4) for g in dich_noi]}, lon nhat doi chung {dcn.max():.4f}")
if len(dcg) < 10 or "192955.369" not in fr:
    print(f"FR2 (tin 55): KHONG PHAI PHEP THU | doi chung {len(dcg)}")
else:
    print(f"FR2 (tin 55): {'DAT' if fr['192955.369'] <= dcg.max() else 'TRUOT'} | Kentucky {fr['192955.369']:.4f}, lon nhat doi chung {dcg.max():.4f}")
if len(dcn) < 20:
    print(f"FR3 (tin 80): KHONG PHAI PHEP THU | {len(dcn)}")
else:
    print(f"FR3 (tin 80): {'DAT' if dcn.median() < 0.05 else 'TRUOT'} | trung vi doi chung noi bo {dcn.median():.4f}")
