"""Dot AZ: 131 cap BioSample trung la ban lap ky thuat, va san nhieu cua du an (dem thu tam).

  python code/gr1_catalog/part_az.py > results/gr1_catalog_20261208/part_az_console.txt

Moi dinh nghia chep tu results/gr1_catalog_20261208/PREREGISTRATION_AZ.md.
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
rc = pd.read_csv(ROOT / "results/gr1_reannot_20261120/unified_raw_calls.csv", dtype=str)
e = rc[rc.cohort == "external"].copy()


def tach(s, giu_hau_to=True):
    out = set()
    for tok in str(s if isinstance(s, str) else "").strip('"').split(","):
        tok = tok.strip().strip('"')
        if tok:
            out.add(re.sub(r"=.*$", "", tok) if giu_hau_to else tok)
    return out


e["allele"] = e.AMR_genotypes.map(tach)
e["allele_nguyen"] = e.AMR_genotypes.map(lambda s: tach(s, False))
cap = e[e.biosample_acc.duplicated(keep=False)].sort_values(["biosample_acc", "key"])
bs = sorted(cap.biosample_acc.unique())
print(f"cohort ngoai {len(e)} khoa | {e.biosample_acc.nunique()} BioSample | cap trung {len(bs)} "
      f"({len(cap)} khoa)")
assert all(cap.groupby("biosample_acc").size() == 2)

Xe, Ye, sv = K.load_external()
AW = pd.read_csv(OUT / "aw_nhan.csv", dtype=str).set_index("Unnamed: 0")
MOI = ["TIO", "CTX", "MEM", "SXT", "TMP", "AZM", "KAN", "STR", "SPT"]
THUOC = list(K.DRUGS) + MOI
B = pd.read_csv(OUT / "av_bang_allele.csv")
thuoc_of = {a: (set(t.split()) if isinstance(t, str) else set()) for a, t in zip(B.allele, B.thuoc)}
al_by = dict(zip(e.key, e.allele))
al_ng = dict(zip(e.key, e.allele_nguyen))


def nhan(k, d):
    if d in K.DRUGS:
        return Ye.at[k, d] if k in Ye.index else np.nan
    v = AW.at[k, d] if k in AW.index else None
    return float(v) if v not in (None, "") and pd.notna(v) else np.nan


def nguon(k, d):
    if d in K.DRUGS:
        return "cu"
    v = AW.at[k, f"{d}_nguon"] if k in AW.index else None
    return v if isinstance(v, str) else None


def luat(k, d):
    return any(d in thuoc_of.get(a, set()) for a in al_by.get(k, set()))


# ------------------------------------------------------------------ so tung cap
rows, ochi = [], []
fam = Xe.columns
for b in bs:
    k1, k2 = cap[cap.biosample_acc == b].key.tolist()
    a1, a2 = al_by.get(k1, set()), al_by.get(k2, set())
    chenh = (a1 ^ a2)
    hang = None
    if k1 in Xe.index and k2 in Xe.index:
        hang = int((Xe.loc[k1].to_numpy() != Xe.loc[k2].to_numpy()).sum())
    so, lech, lech_d, luat_lech = 0, 0, [], 0
    for d in THUOC:
        y1, y2 = nhan(k1, d), nhan(k2, d)
        if luat(k1, d) != luat(k2, d):
            luat_lech += 1
        if pd.isna(y1) or pd.isna(y2):
            continue
        so += 1
        if y1 != y2:
            lech += 1; lech_d.append(d)
            ochi.append(dict(biosample=b, thuoc=d, khoa_1=k1, nhan_1=int(y1), nguon_1=nguon(k1, d),
                             khoa_2=k2, nhan_2=int(y2), nguon_2=nguon(k2, d),
                             allele_giong=len(chenh) == 0, allele_chenh=" ".join(sorted(chenh))))
    rows.append(dict(biosample=b, khoa_1=k1, khoa_2=k2, serovar_1=sv.get(k1), serovar_2=sv.get(k2),
                     allele_1=len(a1), allele_2=len(a2), allele_chenh=len(chenh),
                     chenh=" ".join(sorted(chenh)), cot_ho_chenh=hang, o_so_duoc=so, o_lech=lech,
                     thuoc_lech=" ".join(lech_d), luat_lech=luat_lech))
P = pd.DataFrame(rows)
P.to_csv(OUT / "az_cap.csv", index=False)
O = pd.DataFrame(ochi)
if len(O):
    O.to_csv(OUT / "az_o_lech.csv", index=False)

giong = int((P.allele_chenh == 0).sum())
tong_o, tong_lech = int(P.o_so_duoc.sum()), int(P.o_lech.sum())
print(f"\ncap giong het bo allele: {giong} tren {len(P)} | cap lech tu 1 allele: {len(P) - giong}")
print(f"o so duoc (ca hai khoa co nhan): {tong_o} | o lech nhan: {tong_lech} | ti le {tong_lech / tong_o:.4f}")
print(f"cap co hang ma tran ho khac nhau: {int((P.cot_ho_chenh.fillna(0) > 0).sum())} | "
      f"khoa khong co trong ma tran ho: {int(P[['khoa_1', 'khoa_2']].stack().isin(Xe.index).eq(False).sum())}")
print(f"cap ma luat may doan khac nhau o it nhat mot thuoc: {int((P.luat_lech > 0).sum())} | "
      f"tong o luat lech: {int(P.luat_lech.sum())}")

print("\n" + "=" * 30, "phan bo so allele chenh")
print(P.allele_chenh.value_counts().sort_index().to_string())
print("\n" + "=" * 30, "cac cap lech allele")
print(P[P.allele_chenh > 0][["biosample", "khoa_1", "khoa_2", "serovar_1", "serovar_2", "allele_1",
                             "allele_2", "allele_chenh", "chenh", "cot_ho_chenh", "o_lech"]].to_string(index=False))
print("\n" + "=" * 30, "cac o lech nhan")
print(O.to_string(index=False) if len(O) else "khong o nao lech")
if len(O):
    print("\ntheo thuoc:"); print(O.thuoc.value_counts().to_string())
    print("theo cap nguon nhan:")
    print(O.assign(ng=O.nguon_1.fillna("cu") + " voi " + O.nguon_2.fillna("cu")).ng.value_counts().to_string())

# ------------------------------------------------------------------ cham du doan
print("\n" + "=" * 30, "cham du doan")
print(f"AZ1 du doan: tu 100 tren 131 cap giong het bo allele -> {giong} -> {'dat' if giong >= 100 else 'TRUOT'}")
tl = tong_lech / tong_o
print(f"AZ2 du doan: ti le o lech nhan khong qua 0,02 -> {tl:.4f} ({tong_lech}/{tong_o}) -> "
      f"{'dat' if tl <= 0.02 else 'TRUOT'}")
co3 = int(len(O[O.allele_giong])) if len(O) else 0
print(f"AZ3 du doan: co it nhat mot cap lech nhan ma bo allele giong het -> {co3} o -> "
      f"{'dat' if co3 >= 1 else 'TRUOT'}")
qua3 = int((P.allele_chenh > 3).sum())
print(f"AZ4 du doan: duoi 10 cap lech qua 3 allele -> {qua3} -> {'dat' if qua3 < 10 else 'TRUOT'}")

# AZ5: ti le o sai cua luat may tren chinh 262 khoa nay, cung tap thuoc
fn = fp = nR = nS = 0
for k in cap.key:
    for d in THUOC:
        y = nhan(k, d)
        if pd.isna(y):
            continue
        p = luat(k, d)
        if y > 0:
            nR += 1; fn += int(not p)
        else:
            nS += 1; fp += int(p)
sai = (fn + fp) / (nR + nS)
print(f"AZ5 du doan: ti le o lech nhan lon hon ti le o sai cua luat may tren 262 khoa nay -> "
      f"{tl:.4f} so voi {sai:.4f} ({fn + fp} o sai tren {nR + nS} o) -> {'dat' if tl > sai else 'TRUOT'}")
if len(P[P.allele_chenh > 0]):
    tat = [a for s_ in P[P.allele_chenh > 0].chenh for a in s_.split()]
    mot = int((P.allele_chenh == 1).sum()); nhieu = int((P.allele_chenh > 1).sum())
    co_hau = 0
    for b in P[P.allele_chenh > 0].biosample:
        r = P[P.biosample == b].iloc[0]
        ng = al_ng.get(r.khoa_1, set()) | al_ng.get(r.khoa_2, set())
        for a in r.chenh.split():
            if any(t.startswith(a + "=") for t in ng):
                co_hau += 1
    print(f"AZ6 du doan: khac biet hay gap nhat la mot allele le, va tren mot nua allele lech mang hau to -> "
          f"{mot} cap lech 1 allele so voi {nhieu} cap lech nhieu hon; {co_hau} tren {len(tat)} allele lech mang hau to"
          f" -> {'dat' if mot > nhieu and co_hau > len(tat) / 2 else 'TRUOT'}")
else:
    print("AZ6: khong cap nao lech allele, khong cham duoc")

# ================================================================== HAU NGHIEM (khong cham)
print("\n" + "=" * 30, "HAU NGHIEM, khong cham")
print(f"(a) o so duoc theo thuoc (ca hai khoa co nhan):")
dem = {d: sum(1 for b in bs for k1, k2 in [cap[cap.biosample_acc == b].key.tolist()]
              if pd.notna(nhan(k1, d)) and pd.notna(nhan(k2, d))) for d in THUOC}
print("   " + ", ".join(f"{d} {n}" for d, n in dem.items() if n))
mot_ben = {d: sum(1 for b in bs for k1, k2 in [cap[cap.biosample_acc == b].key.tolist()]
                  if pd.notna(nhan(k1, d)) != pd.notna(nhan(k2, d))) for d in THUOC}
print(f"(b) cap chi mot khoa co nhan (nen khong so duoc): " +
      ", ".join(f"{d} {n}" for d, n in mot_ben.items() if n))
print(f"(c) hai khoa cua mot cap co cung ban AMRFinder khong: "
      f"{int((cap.groupby('biosample_acc').amrfinder_version.nunique() > 1).sum())} cap khac ban | "
      f"{int((cap.groupby('biosample_acc').asm_acc.nunique() > 1).sum())} cap khac asm_acc")
print(f"(d) cap khac serovar hay mlst (da biet truoc khi chot): "
      f"{int((P.serovar_1 != P.serovar_2).sum())} cap khac serovar")
nho = [k for k in cap.key if not (al_by.get(k, set()) - {"mdsA", "mdsB"})]
print(f"(e) khoa trong allele (ngoai mdsA, mdsB) trong 262 khoa: {len(nho)}; "
      f"so cap ma ca hai khoa deu trong: {sum(1 for b in bs if all(k in nho for k in cap[cap.biosample_acc == b].key))}")
mot_ben_tong = sum(mot_ben.values())
mat1 = sum(1 for b in bs for k1, k2 in [cap[cap.biosample_acc == b].key.tolist()]
           for d in THUOC if pd.notna(nhan(k1, d)) != pd.notna(nhan(k2, d)) and pd.isna(nhan(k1, d)))
print(f"(f) o nhan chi co o mot khoa: {mot_ben_tong}; neu bo ban trung bang cach giu khoa dau thi mat "
      f"{mot_ben_tong - mat1} o nhan, giu khoa sau thi mat {mat1} o. Gop hai ban ghi lai thi giu duoc ca "
      f"{mot_ben_tong} o.")
print("(g) CANH BAO VE CHINH PHEP THU NAY: ca 131 cap co cung `asm_acc`, tuc hai khoa tro ve CUNG MOT ban "
      "lap rap, chi khac ma taxon cua BV-BRC. Vi the AZ1, AZ4 va AZ6 khong phai phep thu that: bo allele "
      "giong nhau la do cach dung du lieu, khong phai do chu giai lap lai duoc. Chi phan NHAN con y nghia, "
      "vi hai khoa mang hai bo ban ghi phong thi nghiem khac nhau.")
