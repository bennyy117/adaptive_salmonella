"""Dot BF: sai so con lai cua luat co nam sat nguong khong (dem thu muoi).

  python code/gr1_catalog/part_bf.py > results/gr1_catalog_20261208/part_bf_console.txt

Moi dinh nghia chep tu results/gr1_catalog_20261208/PREREGISTRATION_BF.md.
"""
import re
import sys
from pathlib import Path
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "results/gr1_catalog_20261208"
sys.path.insert(0, str(ROOT / "code/gr1_catalog"))
sys.path.insert(0, str(ROOT / "code/gr1_scaling"))
import cat as K       # noqa: E402
import cohort as CO   # noqa: E402

K.utf8()
TEN = {"AMP": "ampicillin", "AXO": "ceftriaxone", "CHL": "chloramphenicol", "FIS": "sulfisoxazole",
       "FOX": "cefoxitin", "TET": "tetracycline", "NAL": "nalidixic acid", "GEN": "gentamicin"}
D7 = ["AMP", "AXO", "CHL", "FIS", "FOX", "TET", "NAL", "GEN"]
Xe, Ye, sv = K.load_external()
keys = Xe.index
src = CO.read_keyed(ROOT / "results/gr1_residual_20261206/external_labels_lab_plus_mic_clsi_source.csv",
                    numeric=False).reindex(index=keys, columns=K.DRUGS)
raw = pd.read_csv(ROOT / "results/gr1_evidence_20261129/external_amr_raw.csv", dtype=str)
raw = raw[(raw.evidence == "Laboratory Method") & (raw.measurement_unit == "mg/L") & raw.genome_id.isin(keys)]
BT = pd.read_csv(OUT / "av_bang_allele.csv")
thuoc_of = {a: (set(t.split()) if isinstance(t, str) else set()) for a, t in zip(BT.allele, BT.thuoc)}
rc = pd.read_csv(ROOT / "results/gr1_reannot_20261120/unified_raw_calls.csv", dtype=str)
al_by = {k: {re.sub(r"=.*$", "", t.strip().strip('"'))
             for t in str(x if isinstance(x, str) else "").strip('"').split(",") if t.strip()}
         for k, x in zip(rc.key, rc.AMR_genotypes)}
NEN = {"mdsA", "mdsB"}
trong = pd.Series({k: not (al_by.get(k, set()) - NEN) for k in keys})

rows, bo_nhieu = [], 0
for d in D7:
    bp = K.CLSI_R[d]
    q = raw[raw.antibiotic == TEN[d]].copy()
    q["v"] = pd.to_numeric(q.measurement_value, errors="coerce")
    q = q[q.v.notna() & (q.v > 0)]
    q["sg"] = q.measurement_sign.fillna("").str.strip()
    for g, r in q.groupby("genome_id"):
        if src.at[g, d] != "MIC" or pd.isna(Ye.at[g, d]):
            continue
        vals = {(row.sg, row.v) for row in r.itertuples()}
        if len({v for _, v in vals}) > 1:
            bo_nhieu += 1
            continue
        sg, v = next(iter(vals))
        dd = np.log2(v / bp) + (1.0 if sg == ">" else 0.0)
        p = any(d in thuoc_of.get(a, set()) for a in al_by.get(g, set()))
        rows.append(dict(key=g, thuoc=d, mic=v, dau=sg, d=int(round(dd)), khang=int(Ye.at[g, d]),
                         luat=int(p), trong=bool(trong[g]), serovar=sv.get(g)))
C = pd.DataFrame(rows)
C["bo_sot"] = (C.khang == 1) & (C.luat == 0)
C["bao_nham"] = (C.khang == 0) & (C.luat == 1)
C.to_csv(OUT / "bf_o_mic.csv", index=False)
print(f"o nguon MIC xet duoc: {len(C)} | bo vi nhieu gia tri MIC: {bo_nhieu} | thuoc: {C.thuoc.nunique()}")
print(f"o khang {int((C.khang == 1).sum())} | o nhay {int((C.khang == 0).sum())} | "
      f"bo sot {int(C.bo_sot.sum())} | bao nham {int(C.bao_nham.sum())}")

R = C[C.khang == 1]; S = C[C.khang == 0]
print("\n" + "=" * 30, "o KHANG theo khoang cach toi nguong khang (d = log2 MIC tru log2 nguong)")
tR = R.groupby("d").agg(o=("key", "size"), bo_sot=("bo_sot", "sum"))
tR["ti_le_bo_sot"] = (tR.bo_sot / tR.o).round(4)
print(tR.to_string())
print("\n" + "=" * 30, "o NHAY theo khoang cach toi nguong khang")
tS = S.groupby("d").agg(o=("key", "size"), bao_nham=("bao_nham", "sum"))
tS["ti_le_bao_nham"] = (tS.bao_nham / tS.o).round(4)
print(tS.to_string())

print("\n" + "=" * 30, "o khang va bo sot theo thuoc va theo d")
pv = R.pivot_table(index="thuoc", columns="d", values="bo_sot", aggfunc=["size", "sum"]).fillna(0).astype(int)
print(pv.to_string())

# ------------------------------------------------------------------ cham du doan
print("\n" + "=" * 30, "cham du doan")
r0 = R[R.d == 0]; r1 = R[R.d >= 1]
t0 = r0.bo_sot.mean() if len(r0) else np.nan
t1 = r1.bo_sot.mean() if len(r1) else np.nan
print(f"BF1 du doan: ti le bo sot o d bang 0 lon it nhat gap doi o d tu 1 -> {t0:.4f} ({int(r0.bo_sot.sum())}"
      f"/{len(r0)}) so voi {t1:.4f} ({int(r1.bo_sot.sum())}/{len(r1)}) -> "
      f"{'dat' if t0 >= 2 * t1 else 'TRUOT'}")
ty = r0.bo_sot.sum() / max(R.bo_sot.sum(), 1)
print(f"BF2 du doan: tu mot nua o bo sot nam o d bang 0 -> {ty:.4f} ({int(r0.bo_sot.sum())}/"
      f"{int(R.bo_sot.sum())}) -> {'dat' if ty >= 0.5 else 'TRUOT'}")
s1 = S[S.d == -1]; s2 = S[S.d <= -2]
u1 = s1.bao_nham.mean() if len(s1) else np.nan
u2 = s2.bao_nham.mean() if len(s2) else np.nan
print(f"BF3 du doan: ti le bao nham o d bang tru 1 lon it nhat gap doi o d tu tru 2 tro xuong -> {u1:.4f} "
      f"({int(s1.bao_nham.sum())}/{len(s1)}) so voi {u2:.4f} ({int(s2.bao_nham.sum())}/{len(s2)}) -> "
      f"{'dat' if u1 >= 2 * u2 else 'TRUOT'}")
dat4 = []
for d in D7:
    a = R[(R.thuoc == d) & (R.d == 0)]; b = R[(R.thuoc == d) & (R.d >= 1)]
    if len(a) and len(b):
        dat4.append((d, a.bo_sot.mean(), b.bo_sot.mean(), a.bo_sot.mean() > b.bo_sot.mean()))
n4 = sum(1 for _, _, _, ok in dat4 if ok)
print(f"BF4 du doan: hinh ay dung o it nhat 4 trong 7 thuoc -> {n4} tren {len(dat4)} thuoc do duoc "
      f"({', '.join(f'{d} {a:.3f} so voi {b:.3f}' for d, a, b, _ in dat4)}) -> {'dat' if n4 >= 4 else 'TRUOT'}")
dem0 = R[R.d == 0].groupby("thuoc").size().sort_values(ascending=False)
print(f"BF5 du doan (duoc thong tin tu dot AX): gentamicin co nhieu o khang o d bang 0 nhat -> "
      f"{dem0.index[0]} {dem0.iloc[0]} (gentamicin {int(dem0.get('GEN', 0))}) -> "
      f"{'dat' if dem0.index[0] == 'GEN' else 'TRUOT'}")
bt = R[R.bo_sot & R.trong].d; bm = R[R.bo_sot & ~R.trong].d
print(f"BF6 du doan: o bo sot o bo gen trong allele co d trung vi lon hon o bo gen mang allele -> "
      f"{bt.median() if len(bt) else float('nan')} ({len(bt)} o) so voi "
      f"{bm.median() if len(bm) else float('nan')} ({len(bm)} o) -> "
      f"{'dat' if len(bt) and len(bm) and bt.median() > bm.median() else 'TRUOT'}")

# ================================================================== HAU NGHIEM (khong cham)
print("\n" + "=" * 30, "HAU NGHIEM, khong cham")
print("(a) phan bo d cua o bo sot, tach theo trong allele:")
print(pd.crosstab(R[R.bo_sot].trong, R[R.bo_sot].d).to_string())
print("\n(b) phan bo d cua o bao nham, tach theo trong allele:")
print(pd.crosstab(S[S.bao_nham].trong, S[S.bao_nham].d).to_string())
print(f"\n(c) o khang nguon MIC nam dung o nguong (d bang 0): {len(r0)} tren {len(R)} = "
      f"{len(r0) / len(R):.4f}; o nhay nam mot bac duoi nguong: {len(s1)} tren {len(S)} = {len(s1) / len(S):.4f}")
print("(d) neu bo het o co d bang 0 ra khoi phep cham, ti le bo sot con lai cua luat tren o nguon MIC: "
      f"{R[R.d >= 1].bo_sot.sum()}/{len(R[R.d >= 1])} = {R[R.d >= 1].bo_sot.mean():.4f}, so voi "
      f"{R.bo_sot.sum()}/{len(R)} = {R.bo_sot.mean():.4f} khi giu lai")
print("(e) o bo sot co dau lon hon (nen d da cong 1): " + str(int((R[R.bo_sot].dau == ">").sum())))
print("\n" + "=" * 30, "LOI THIET KE CUA CHINH EM, va ban sua (hau nghiem, khong cham)")
print("Bang theo thuoc o tren cho thay `d` khong so sanh duoc giua cac thuoc: dai pha loang cua moi thuoc")
print("dung o mot cho khac nhau so voi nguong. Sulfisoxazole co 187 tren 187 o khang nam dung o d bang 0")
print("(dai dung o 512, bang dung nguong), con ampicillin co 393 tren 394 o khang nam o d bang 1 (dai dung")
print("o 64, mot bac tren nguong). Nen 'd bang 0' khong co nghia la 'sat nguong' ma la 'dai do dung o day'.")
print("Ban sua: voi moi thuoc, so o o BAC KHANG THAP NHAT quan sat duoc cua chinh thuoc ay voi cac bac cao hon.")
rows2 = []
for d in sorted(R.thuoc.unique()):
    q = R[R.thuoc == d]
    lo = int(q.d.min())
    a = q[q.d == lo]; b = q[q.d > lo]
    rows2.append(dict(thuoc=d, bac_thap_nhat=lo, o_bac_thap=len(a), bo_sot_bac_thap=int(a.bo_sot.sum()),
                      ti_le_bac_thap=round(a.bo_sot.mean(), 4) if len(a) else np.nan,
                      o_bac_cao=len(b), bo_sot_bac_cao=int(b.bo_sot.sum()),
                      ti_le_bac_cao=round(b.bo_sot.mean(), 4) if len(b) else np.nan))
S2 = pd.DataFrame(rows2)
print(S2.to_string(index=False))
co = S2.dropna(subset=["ti_le_bac_cao"])
gop_a = co.bo_sot_bac_thap.sum() / co.o_bac_thap.sum()
gop_b = co.bo_sot_bac_cao.sum() / co.o_bac_cao.sum()
print(f"gop cac thuoc do duoc ca hai ben: bac thap nhat {int(co.bo_sot_bac_thap.sum())}/{int(co.o_bac_thap.sum())}"
      f" = {gop_a:.4f} | bac cao hon {int(co.bo_sot_bac_cao.sum())}/{int(co.o_bac_cao.sum())} = {gop_b:.4f} | "
      f"ti so {gop_a / gop_b if gop_b else float('nan'):.2f}")
print(f"so thuoc co ti le bac thap nhat cao hon: {int((co.ti_le_bac_thap > co.ti_le_bac_cao).sum())} tren {len(co)}")
print("\nMot han che nua: 25 trong 38 o bo sot co dau lon hon, tuc MIC that chi biet la 'tu bac sau tro len'.")
print("Voi nhung o ay `d` la chan duoi, nen moi con so o tren deu la chan duoi cua khoang cach that.")
