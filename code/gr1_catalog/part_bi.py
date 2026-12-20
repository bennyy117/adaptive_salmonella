"""Dot BI: 52 o bo sot o bo gen mang allele that ra la gi (dem thu muoi mot).

  python code/gr1_catalog/part_bi.py > results/gr1_catalog_20261208/part_bi_console.txt

Moi dinh nghia chep tu results/gr1_catalog_20261208/PREREGISTRATION_BI.md.
"""
import re
import sys
from collections import Counter
from pathlib import Path
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "results/gr1_catalog_20261208"
sys.path.insert(0, str(ROOT / "code/gr1_catalog"))
import cat as K    # noqa: E402

K.utf8()
T16 = [d for d in K.DRUGS if d != "CIP"] + ["TIO", "CTX", "SXT", "TMP", "AZM", "KAN", "STR"]
LOP = {"AMP": "BETA-LACTAM", "AUG": "BETA-LACTAM", "AXO": "BETA-LACTAM", "FOX": "BETA-LACTAM",
       "TIO": "BETA-LACTAM", "CTX": "BETA-LACTAM", "GEN": "AMINOGLYCOSIDE", "KAN": "AMINOGLYCOSIDE",
       "STR": "AMINOGLYCOSIDE", "NAL": "QUINOLONE", "CHL": "PHENICOL", "FIS": "SULFONAMIDE",
       "SXT": "TRIMETHOPRIM", "TMP": "TRIMETHOPRIM", "AZM": "MACROLIDE", "TET": "TETRACYCLINE"}
KHONG_GAN = {"oqxA", "oqxB", "catB3", "catB11", "aac(6')-Ib-cr5", "lnu(F)"}

Xe, Ye, sv = K.load_external()
keys = Xe.index
AW = pd.read_csv(OUT / "aw_nhan.csv", dtype=str).set_index("Unnamed: 0")
BT = pd.read_csv(OUT / "av_bang_allele.csv")
thuoc_of = {a: (set(t.split()) if isinstance(t, str) else set()) for a, t in zip(BT.allele, BT.thuoc)}
lop_of = {a: (c if isinstance(c, str) else "") for a, c in zip(BT.allele, BT.Class)}
rc = pd.read_csv(ROOT / "results/gr1_reannot_20261120/unified_raw_calls.csv", dtype=str)
al_by = {k: {re.sub(r"=.*$", "", t.strip().strip('"'))
             for t in str(x if isinstance(x, str) else "").strip('"').split(",") if t.strip()}
         for k, x in zip(rc.key, rc.AMR_genotypes)}
NEN = {"mdsA", "mdsB"}
BFO = pd.read_csv(OUT / "bf_o_mic.csv", dtype={"key": str})
BFO["mic"] = pd.to_numeric(BFO.mic)
bac_thap = BFO[BFO.khang == 1].groupby("thuoc").mic.min().to_dict()
mic_of = {(r.key, r.thuoc): r.mic for r in BFO.itertuples()}

lab = pd.DataFrame(index=keys, dtype=float)
ngu = pd.DataFrame(index=keys, columns=T16, dtype=object)
for d in T16:
    if d in K.DRUGS:
        lab[d] = Ye[d].reindex(keys); ngu[d] = "cu"
    else:
        lab[d] = pd.to_numeric(AW[d].reindex(keys), errors="coerce")
        ngu[d] = AW[f"{d}_nguon"].reindex(keys)

HOI = pd.read_csv(OUT / "hoi_lab_ngoai_cohort.csv", dtype={"khoa": str})
nghi = set(HOI.khoa)

rows = []
for k in keys:
    al = al_by.get(k, set()) - NEN
    if not al:
        continue
    for d in T16:
        y = lab.at[k, d]
        if pd.isna(y) or y != 1:
            continue
        if any(d in thuoc_of.get(a, set()) for a in al):
            continue
        cung_lop = sorted(a for a in al if LOP[d] in str(lop_of.get(a, "")).upper())
        kg = sorted(a for a in al if a in KHONG_GAN or a.startswith("ramR_"))
        nhom = "1 lo danh muc" if cung_lop else ("2 allele khong gan duoc" if kg else "3 khong allele lien quan")
        m = mic_of.get((k, d))
        rows.append(dict(key=k, thuoc=d, nhom=nhom, allele_cung_lop=" ".join(cung_lop),
                         allele_khong_gan=" ".join(kg), allele=" ".join(sorted(al)), serovar=sv.get(k),
                         nguon=ngu.at[k, d], mic=m,
                         o_bac_thap=(None if m is None or np.isnan(m) else bool(m == bac_thap.get(d))),
                         trong_danh_sach_nghi=k in nghi))
B = pd.DataFrame(rows)
B.to_csv(OUT / "bi_52_o.csv", index=False)
print(f"o bo sot o bo gen mang allele: {len(B)} (dot BA bao 52)")
print("\n" + "=" * 30, "theo nhom")
print(B.nhom.value_counts().to_string())
print("\n" + "=" * 30, "theo thuoc")
print(B.thuoc.value_counts().to_string())
print("\n" + "=" * 30, "bang day du")
print(B[["key", "thuoc", "nhom", "serovar", "nguon", "mic", "o_bac_thap", "trong_danh_sach_nghi",
         "allele_cung_lop"]].to_string(index=False))
print("\n" + "=" * 30, "nhom 1, theo allele cung lop")
n1 = B[B.nhom == "1 lo danh muc"]
if len(n1):
    c = Counter(a for s_ in n1.allele_cung_lop for a in s_.split())
    print(pd.Series(dict(c)).sort_values(ascending=False).to_string())
    print("\nchi tiet nhom 1:")
    print(n1[["key", "thuoc", "serovar", "allele_cung_lop", "allele"]].to_string(index=False))
else:
    print("khong o nao")

# ------------------------------------------------------------------ cham du doan
print("\n" + "=" * 30, "cham du doan")
so1 = int((B.nhom == "1 lo danh muc").sum())
print(f"BI1 du doan: duoi 10 trong {len(B)} o thuoc nhom lo danh muc -> {so1} -> "
      f"{'dat' if so1 < 10 else 'TRUOT'}")
vc = B.nhom.value_counts()
print(f"BI2 du doan: nhom 3 (khong allele lien quan) dong nhat -> {vc.index[0]} voi {vc.iloc[0]} o -> "
      f"{'dat' if vc.index[0] == '3 khong allele lien quan' else 'TRUOT'}")
so3 = int(((B.o_bac_thap == True) | B.mic.isna()).sum())
print(f"BI3 du doan: it nhat 20 o nam o bac khang thap nhat hoac khong co nguon MIC -> {so3} -> "
      f"{'dat' if so3 >= 20 else 'TRUOT'}")
nt = B.thuoc.nunique(); dong = B.thuoc.value_counts().iloc[0] / len(B)
print(f"BI4 du doan: rai tren it nhat 5 thuoc va khong thuoc nao qua 40 phan tram -> {nt} thuoc, dong nhat "
      f"{B.thuoc.value_counts().index[0]} {dong:.4f} -> {'dat' if nt >= 5 and dong <= 0.40 else 'TRUOT'}")
so5 = int(B.trong_danh_sach_nghi.sum())
print(f"BI5 du doan: it nhat 10 o o bo gen da co trong hoi_lab_ngoai_cohort.csv -> {so5} -> "
      f"{'dat' if so5 >= 10 else 'TRUOT'}")
if len(n1):
    c = Counter(a for s_ in n1.allele_cung_lop for a in s_.split())
    t1 = c.most_common(1)[0]
    print(f"BI6 du doan: nhom 1 khong tap trung vao mot allele chiem qua nua -> {t1[0]} {t1[1]}/{len(n1)} = "
          f"{t1[1] / len(n1):.4f} -> {'dat' if t1[1] / len(n1) <= 0.5 else 'TRUOT'}")
else:
    print("BI6: nhom 1 rong, khong cham duoc")

# ================================================================== HAU NGHIEM (khong cham)
print("\n" + "=" * 30, "HAU NGHIEM, khong cham")
print("(a) theo serovar:"); print("   " + ", ".join(f"{a} {b}" for a, b in B.serovar.value_counts().items()))
print("(b) theo nguon nhan:"); print("   " + ", ".join(f"{a} {b}" for a, b in B.nguon.value_counts().items()))
print(f"(c) so bo gen khac nhau giu {len(B)} o: {B.key.nunique()}; bo gen nhieu o nhat: " +
      ", ".join(f"{k} {n} o" for k, n in B.key.value_counts().head(5).items()))
print("(d) allele hay gap nhat trong cac bo gen ay: " +
      ", ".join(f"{a} {n}" for a, n in Counter(a for s_ in B.allele for a in s_.split()).most_common(10)))
print("(e) nhom 2 (allele khong gan duoc) chi tiet:")
n2 = B[B.nhom == "2 allele khong gan duoc"]
print(n2[["key", "thuoc", "serovar", "allele_khong_gan"]].to_string(index=False) if len(n2) else "   khong o nao")
