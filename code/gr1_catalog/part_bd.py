"""Dot BD: lap lai phep thu mau dung canh cua dot AR o cohort ngoai (dem thu chin).

  python code/gr1_catalog/part_bd.py > results/gr1_catalog_20261208/part_bd_console.txt

Moi dinh nghia chep tu results/gr1_catalog_20261208/PREREGISTRATION_BD.md.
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
CH_N = chr(10)
T16 = [d for d in K.DRUGS if d != "CIP"] + ["TIO", "CTX", "SXT", "TMP", "AZM", "KAN", "STR"]
Xe, Ye, sv = K.load_external()
keys = list(Xe.index)
AW = pd.read_csv(OUT / "aw_nhan.csv", dtype=str).set_index("Unnamed: 0")
BT = pd.read_csv(OUT / "av_bang_allele.csv")
thuoc_of = {a: (set(t.split()) if isinstance(t, str) else set()) for a, t in zip(BT.allele, BT.thuoc)}
rc = pd.read_csv(ROOT / "results/gr1_reannot_20261120/unified_raw_calls.csv", dtype=str)
e = rc[rc.cohort == "external"].set_index("key")
al_by = {k: {re.sub(r"=.*$", "", t.strip().strip('"'))
             for t in str(s if isinstance(s, str) else "").strip('"').split(",") if t.strip()}
         for k, s in zip(rc.key, rc.AMR_genotypes)}
meta = pd.read_csv(ROOT / "results/seqgraph_data/external_meta.csv", dtype=str).set_index("Unnamed: 0")
NEN = {"mdsA", "mdsB"}

lab = pd.DataFrame(index=Xe.index, dtype=float)
for d in T16:
    lab[d] = Ye[d].reindex(Xe.index) if d in K.DRUGS else pd.to_numeric(AW[d].reindex(Xe.index), errors="coerce")
U = {k: frozenset(d for d in T16 if lab.at[k, d] == 1) for k in keys}
G = {k: frozenset(d for d in T16 if any(d in thuoc_of.get(a, set()) for a in al_by.get(k, set()))) for k in keys}
trong = {k: not (al_by.get(k, set()) - NEN) for k in keys}
samn = pd.to_numeric(e.biosample_acc.str.replace("SAMN", "", regex=False), errors="coerce").reindex(keys)
bvid = pd.Series({k: float(k.split(".")[1]) if "." in k else np.nan for k in keys})
taxon = pd.Series({k: k.split(".")[0] for k in keys})
nam = meta.year.reindex(keys); geo = meta.geo.reindex(keys)

N = [k for k in keys if trong[k] and U[k]]
print(f"cohort ngoai {len(keys)} bo gen | trong allele {sum(trong.values())} | "
      f"nhom bat thuong N (trong allele va co nhan khang) {len(N)}")
print(f"so hieu BioSample doc duoc cho {int(samn.notna().sum())} khoa")
print("\nN theo serovar: " + ", ".join(f"{a} {b}" for a, b in Counter(sv.get(k) for k in N).most_common()))
print("N theo nam: " + ", ".join(f"{a} {b}" for a, b in sorted(Counter(str(nam.get(k)) for k in N).items())))
print("N theo vung: " + ", ".join(f"{a} {b}" for a, b in Counter(str(geo.get(k)) for k in N).most_common()))
print("so thuoc khang cua tung bo trong N: " +
      ", ".join(f"{len(U[k])}" for k in sorted(N, key=lambda k: -len(U[k]))))


# Cach tinh: voi moi kieu hinh U, lap san mang da sap xep cac gia tri truc cua cac bo gen co kieu gene
# bang dung U, roi hoi "co gia tri nao trong [v-k, v+k]" bang tim kiem nhi phan. Ket qua giong het vong
# lap tung cap, nhung chay duoc 10.000 luot hoan vi.
def lap_chi_muc(truc, theo_taxon):
    idx = {}
    for j in keys:
        if not G[j] or pd.isna(truc.get(j)):
            continue
        kh = (G[j], taxon[j]) if theo_taxon else (G[j], None)
        idx.setdefault(kh, []).append(float(truc[j]))
    return {a: np.sort(np.array(b)) for a, b in idx.items()}


def co_trong(arr, v, k):
    if arr is None or not len(arr):
        return False
    lo = np.searchsorted(arr, v - k, "left"); hi = np.searchsorted(arr, v + k, "right")
    return hi > lo


def khop(i, truc, k, loai_tru=None, idx=None, v=None, tax=None):
    """Khoa dung canh j co G[j] khac rong va bang U[i]; tra ve danh sach khi idx la None."""
    if idx is None:
        v0 = truc.get(i)
        if pd.isna(v0):
            return []
        out = []
        for j in keys:
            if j == i or pd.isna(truc.get(j)) or not G[j] or G[j] != U[i]:
                continue
            if loai_tru is not None and taxon[j] != taxon[i]:
                continue
            if abs(truc[j] - v0) <= k:
                out.append(j)
        return out
    return co_trong(idx.get((U[i], tax)), v, k)


def dem_khop(tap, truc, k, loai_tru=None):
    return sum(1 for i in tap if khop(i, truc, k, loai_tru))


print(CH_N + "=" * 30, "so bo gen cua N co mau dung canh trung khop")
bang = []
for ten, truc, lt in (("so hieu BioSample", samn, None), ("khoa BV-BRC cung taxon", bvid, True)):
    for k in (1, 2, 5, 10):
        bang.append(dict(truc=ten, cua_so=k, so_bo_gen=dem_khop(N, truc, k, lt)))
BG = pd.DataFrame(bang)
print(BG.pivot(index="cua_so", columns="truc", values="so_bo_gen").to_string())

# ------------------------------------------------------------------ phan bo rong
rng = np.random.default_rng(20261210)
nen = [k for k in keys if trong[k]]
tang = {}
for k in N:
    pool = [j for j in nen if str(geo.get(j)) == str(geo.get(k)) and str(nam.get(j)) == str(nam.get(k))]
    if len(pool) < 5:
        pool = [j for j in nen if str(geo.get(j)) == str(geo.get(k))]
        print(f"  tang cua {k} khong du 5 bo gen, noi sang cung vung moi nam: {len(pool)} bo")
    tang[k] = pool

ket = {}
for ten, truc, lt in (("so hieu BioSample", samn, None), ("khoa BV-BRC cung taxon", bvid, True)):
    k = 2
    idx = lap_chi_muc(truc, lt is not None)
    that = dem_khop(N, truc, k, lt)
    pools = {i: np.array([truc.get(j) for j in tang[i]], dtype=float) for i in N}
    taxs = {i: np.array([taxon[j] for j in tang[i]], dtype=object) for i in N}
    draws = np.empty(10000, dtype=int)
    for r in range(10000):
        t_ = 0
        for i in N:
            m = rng.integers(len(pools[i]))
            v = pools[i][m]
            if np.isnan(v):
                continue
            t_ += int(khop(i, truc, k, lt, idx=idx, v=v, tax=(taxs[i][m] if lt is not None else None)))
        draws[r] = t_
    p = (int((draws >= that).sum()) + 1) / 10001
    ket[ten] = dict(that=that, tb=float(draws.mean()), hi=float(np.percentile(draws, 97.5)), p=p)
    print(f"{CH_N}{ten}, cua so {k}: that {that} | rong trung binh {draws.mean():.3f} | "
          f"phan vi 97,5 {np.percentile(draws, 97.5):.0f} | p {p:.4f}")

# ------------------------------------------------------------------ cac cap trung khop
print("\n" + "=" * 30, "cac cap trung khop (cua so 2, truc so hieu BioSample)")
cap = []
for i in N:
    for j in khop(i, samn, 2):
        cap.append(dict(bat_thuong=i, serovar_bt=sv.get(i), mlst_bt=meta.mlst.get(i), samn_bt=samn[i],
                        kieu_hinh=" ".join(sorted(U[i])), dung_canh=j, serovar_dc=sv.get(j),
                        mlst_dc=meta.mlst.get(j), samn_dc=samn[j], kieu_gene_dc=" ".join(sorted(G[j])),
                        allele_dc=" ".join(sorted(al_by.get(j, set()) - NEN)),
                        khac_serovar=sv.get(i) != sv.get(j), khac_mlst=meta.mlst.get(i) != meta.mlst.get(j)))
CP = pd.DataFrame(cap)
if len(CP):
    CP.to_csv(OUT / "bd_cap_dung_canh.csv", index=False)
    print(CP.to_string(index=False))
else:
    print("khong cap nao")

# ------------------------------------------------------------------ cham du doan
print("\n" + "=" * 30, "cham du doan")
that = ket["so hieu BioSample"]["that"]
print(f"BD1 du doan: co it nhat mot bo gen cua N co mau dung canh trung khop o cua so 2 -> {that} -> "
      f"{'dat' if that >= 1 else 'TRUOT'}")
k1 = ket["so hieu BioSample"]
print(f"BD2 du doan: so bo gen trung khop vuot phan vi 97,5 cua phan bo rong -> {that} so voi {k1['hi']:.0f} -> "
      f"{'dat' if that > k1['hi'] else 'TRUOT'}")
print(f"BD3 du doan: duoi mot nua N co mau dung canh trung khop -> {that} tren {len(N)} -> "
      f"{'dat' if that < len(N) / 2 else 'TRUOT'}")
if len(CP):
    kh = bool((CP.khac_serovar | CP.khac_mlst).any())
    print(f"BD4 du doan: it nhat mot cap khac serovar hoac khac MLST -> {kh} -> {'dat' if kh else 'TRUOT'}")
else:
    print("BD4: khong cap nao, khong cham duoc")
k2 = ket["khoa BV-BRC cung taxon"]
cung = (that > k1["hi"]) == (k2["that"] > k2["hi"])
print(f"BD5 du doan: truc khoa BV-BRC cung huong voi truc BioSample -> BioSample {that} so voi "
      f"{k1['hi']:.0f}, BV-BRC {k2['that']} so voi {k2['hi']:.0f} -> {'dat' if cung else 'TRUOT'}")
cn = Counter(str(nam.get(k)) for k in N)
dong = cn.most_common(1)[0]
print(f"BD6 du doan: nam dong nhat giu tu 40 phan tram cua N -> {dong[0]} co {dong[1]}/{len(N)} = "
      f"{dong[1] / len(N):.4f} -> {'dat' if dong[1] / len(N) >= 0.40 else 'TRUOT'}")

# ================================================================== HAU NGHIEM (khong cham)
print("\n" + "=" * 30, "HAU NGHIEM, khong cham")
print("(a) kieu hinh cua tung bo gen trong N, va so bo gen trong ca cohort co kieu gene bang dung kieu hinh ay:")
for i in sorted(N, key=lambda k: (-len(U[k]), k)):
    co = sum(1 for j in keys if j != i and G[j] == U[i] and G[j])
    gan = khop(i, samn, 10)
    print(f"   {i} | {sv.get(i)} | nam {nam.get(i)} | kieu hinh {' '.join(sorted(U[i]))} | "
          f"{co} bo gen trong cohort co kieu gene ay | dung canh trong cua so 10: {len(gan)}")
print(f"(b) so bo gen trong cohort co kieu gene khac rong: {sum(1 for k in keys if G[k])}")
d = np.sort(samn.dropna().unique())
print(f"(c) mat do truc BioSample: {len(d)} so khac nhau, {int((np.diff(d) <= 2).sum())} cap lien tiep cach "
      f"nhau khong qua 2")
print("(d) so bo gen cua N co mau dung canh bat ky (khong doi trung khop), cua so 2: " +
      str(sum(1 for i in N if any(j != i and not pd.isna(samn.get(j)) and abs(samn[j] - samn[i]) <= 2
                                  for j in keys))))
print("(e) han vao cac bo gen co kieu hinh tu 3 thuoc (dac hieu hon, giong dot AR voi bay thuoc):")
N3 = [k for k in N if len(U[k]) >= 3]
idx3 = lap_chi_muc(samn, False)
that3 = dem_khop(N3, samn, 2)
rng3 = np.random.default_rng(20261210)
pools3 = {i: np.array([samn.get(j) for j in tang[i]], dtype=float) for i in N3}
dr3 = np.empty(10000, dtype=int)
for r in range(10000):
    t_ = 0
    for i in N3:
        v = pools3[i][rng3.integers(len(pools3[i]))]
        if not np.isnan(v):
            t_ += int(co_trong(idx3.get((U[i], None)), v, 2))
    dr3[r] = t_
p3 = (int((dr3 >= that3).sum()) + 1) / 10001
print(f"   {len(N3)} bo gen | trung khop that {that3} | rong trung binh {dr3.mean():.3f} | "
      f"phan vi 97,5 {np.percentile(dr3, 97.5):.0f} | p {p3:.4f}")
print("   so bo gen trong cohort mang dung kieu gene ay, cho tung bo: " +
      ", ".join(f"{i} {sum(1 for j in keys if G[j] == U[i] and G[j])}" for i in N3))
print("(f) vi sao phep thu nay yeu hon dot AR: kieu hinh cua N phan lon chi mot thuoc, va kieu gene ay rat "
      "pho bien trong cohort (44 bo gen chi co STR, 248 bo chi co TET), nen mot trung khop ngau nhien de xay "
      "ra. Dot AR dung bay thuoc cua NARMS nen moi kieu hinh hiem hon nhieu.")
