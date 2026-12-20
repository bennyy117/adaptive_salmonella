"""Dot CJ: o luat goi khang chi dua tren loi goi mot phan co hay bao nham khong (dem thu hai muoi).

  /c/Python313/python.exe code/gr1_catalog/part_cj.py > results/gr1_catalog_20261208/part_cj_console.txt

Moi dinh nghia chep tu results/gr1_catalog_20261208/PREREGISTRATION_CJ.md.
"""
import sys
from collections import Counter
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import fisher_exact

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "results/gr1_catalog_20261208"
sys.path.insert(0, str(ROOT / "code/gr1_catalog"))
import cat as K    # noqa: E402

K.utf8()
Xe, Ye, sv = K.load_external()
Xi, Yi, s, nodet = K.load_internal()
BT = pd.read_csv(OUT / "av_bang_allele.csv")
thuoc_of = {a: (set(t.split()) if isinstance(t, str) else set()) for a, t in zip(BT.allele, BT.thuoc)}
rc = pd.read_csv(ROOT / "results/gr1_reannot_20261120/unified_raw_calls.csv", dtype=str)


def calls(x):
    out = []
    for t in str(x if isinstance(x, str) else "").strip('"').split(","):
        t = t.strip().strip('"')
        if t:
            a, _, suf = t.partition("=")
            out.append((a, suf or "TRON"))
    return out


cb = {(c, k): calls(x) for c, k, x in zip(rc.cohort, rc.key, rc.AMR_genotypes)}
D9 = ["AMP", "AUG", "AXO", "CHL", "FIS", "FOX", "TET", "NAL", "GEN"]
rows = []
for coh, Y in (("ngoai", Ye), ("noi bo", Yi)):
    ck = "external" if coh == "ngoai" else "internal"
    for k in Y.index:
        cl = cb[(ck, str(k))]
        for d in D9:
            v = Y.at[k, d]
            if pd.isna(v):
                continue
            trig = [(a, suf) for a, suf in cl if d in thuoc_of.get(a, set())]
            if not trig:
                continue
            sufs = {suf for _, suf in trig}
            if sufs & {"TRON", "POINT"}:
                loai = "tron"
            elif sufs & {"MISTRANSLATION", "HMM"}:
                loai = "khac: " + "+".join(sorted(sufs))
            elif sufs == {"PARTIAL_END_OF_CONTIG"}:
                loai = "chi PARTIAL_END_OF_CONTIG"
            elif sufs == {"PARTIAL"}:
                loai = "chi PARTIAL"
            else:
                loai = "chi " + "+".join(sorted(sufs))
            rows.append(dict(cohort=coh, khoa=k, thuoc=d, nhan=int(v), loai=loai,
                             allele=" ".join(f"{a}={suf}" for a, suf in trig)))
D = pd.DataFrame(rows)
D["bao_nham"] = (D.nhan == 0).astype(int)
D["mot_phan"] = D.loai.str.startswith("chi ")
D.to_csv(OUT / "cj_hau_to.csv", index=False)
print("o luat goi khang co nhan:", len(D), "| theo cohort:", D.cohort.value_counts().to_dict())
print("loai o:", D.loai.value_counts().to_dict())
pd.set_option("display.width", 220)
T = D.groupby(["cohort", "loai"]).agg(o=("bao_nham", "size"), bao_nham=("bao_nham", "sum"))
T["ti_le"] = T.bao_nham / T.o
print(T.round(4).to_string())
G = D.groupby("mot_phan").agg(o=("bao_nham", "size"), bao_nham=("bao_nham", "sum"))
G["ti_le"] = G.bao_nham / G.o
print("\ngop hai cohort, chi mot phan (True) so voi tron (False):\n" + G.round(4).to_string())
a = int(G.at[True, "bao_nham"]); b = int(G.at[True, "o"]) - a
c = int(G.at[False, "bao_nham"]); d_ = int(G.at[False, "o"]) - c
orr, p = fisher_exact([[a, b], [c, d_]])
print(f"ti so chenh {orr:.3f}, p Fisher {p:.4f} (mo ta, khong phai du doan)")
print("\ncac o chi mot phan:")
print(D[D.mot_phan].sort_values(["bao_nham", "cohort", "thuoc"], ascending=[False, True, True])
      [["cohort", "khoa", "thuoc", "nhan", "loai", "allele"]].to_string(index=False))
print("\ngene cua cac o chi mot phan:", Counter(x.split("=")[0] for al in D[D.mot_phan].allele for x in al.split()).most_common())

print("\n" + "=" * 30, "cham du doan")
print(f"CJ1 du doan: trong {int(G.at[True, 'o'])} o chi mot phan, bao nham nhieu nhat 3 -> {a} -> {'dat' if a <= 3 else 'TRUOT'}")
