"""Dot HAL, buoc 1: gan allele (va thuoc) cho moi bo gen tu sp_gene NDARO cua BV-BRC.

Theo dung results/mic_ghep_ngoai_20270222/QUY_TAC_ALLELE_HAL.md (viet 20:59, truoc khi do dong thuan).
Hai bien the A (dung chu loi dan) va B (A cong hai mo rong cho cach BV-BRC dat ten). Do kappa theo thuoc
so voi allele AMRFinderPlus tren bo gen huan luyen cua cohort, chon bien the, loai thuoc kappa < 0,80.
Chi dem dac trung: khong doc nhan khang, khong doc ket qua nao.

  OMP_NUM_THREADS=3 MKL_NUM_THREADS=3 /c/Python313/python.exe code/gr1_mic/hal_allele.py \
      > results/mic_ghep_ngoai_20270222/hal_allele.txt
"""
from collections import Counter
from pathlib import Path
import re
import sys

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "code/gr1_mic"))
OUT = ROOT / "results/mic_ghep_ngoai_20270222"
HAG = ROOT / "results/mic_kiem_dinh_ngoai_20270221"

MA = {"amoxicillin/clavulanic acid": "AUG", "cefoxitin": "FOX", "chloramphenicol": "CHL",
      "ciprofloxacin": "CIP", "nalidixic acid": "NAL", "gentamicin": "GEN", "sulfisoxazole": "FIS"}
MA_NGUOC = {v: k for k, v in MA.items()}
BAY = list(MA.values())

TEP_GOI = [ROOT / "results/gr1_reannot_20261120/amrfinder_full_calls.tsv",
           ROOT / "results/gr1_reannot_20261120/amrfinder_calls.tsv",
           ROOT / "results/fis_amrfinderplus2026_calls.tsv"]

QRDR_TEN = {"gyrA", "gyrB", "parC", "parE"}
QRDR_SP = ["DNA gyrase subunit A", "DNA gyrase subunit B", "DNA topoisomerase IV subunit A"]
# bang co dinh cac menh de san pham co trong du lieu, theo thu tu; menh de dau tien khop thi dung
SAN_PHAM = [
    ("Sulfonamide resistance protein", ["sul"]),
    ("AAC(3)-II,III,IV,VI,VIII,IX,X", ["aac(3)-II", "aac(3)-IV", "aac(3)-VI", "aac(3)-VIII",
                                       "aac(3)-IX", "aac(3)-X"]),
    ("FloR family", ["floR"]),
    ("CmlA family", ["cmlA"]),
    ("CMY/CMY-2/CFE/LAT family", ["blaCMY"]),
    ("QnrB", ["qnrB"]),
    ("TEM family", ["blaTEM"]),
    ("BlaEC family", ["blaEC"]),
    ("(AadA family)", ["aadA"]),
    ("AAC(6')-Ib/AAC(6')-II", ["aac(6')-Ib", "aac(6')-II"]),
    ("APH(6)-Ic/APH(6)-Id", ["aph(6)-Ic", "aph(6)-Id"]),
    ("APH(3')-I", ["aph(3')-I"]),
    ("Tet(A)", ["tet(A)"]), ("Tet(M)", ["tet(M)"]), ("Tet(X)", ["tet(X)"]),
    ("Mef(B)", ["mef(B)"]), ("Lnu(A)", ["lnu(A)"]), ("Erm(42)", ["erm(42)"]),
    ("Dihydrofolate reductase", ["dfrA"]),
    ("Fosfomycin resistance protein FosA", ["fosA"]),
]


def goc(sym):
    return re.sub(r"-?\d+$", "", sym)


def thuoc_bo_ba(trip):
    """Chep nguyen ham `thuoc` cua code/gr1_catalog/part_av.py, nhan bo ba (Class, Subclass, ten)."""
    c, sc, name = (str(x).upper() for x in trip)
    out = set()
    bl = "BETA-LACTAM" in c
    cc = "class c" in str(trip[2]).lower()
    if bl:
        out.add("AMP")
    if bl and (cc or "CARBAPENEM" in sc):
        out |= {"AUG", "FOX"}
    if bl and ("CEPHALOSPORIN" in sc or "CARBAPENEM" in sc):
        out |= {"AXO", "TIO", "CTX"}
    if "CARBAPENEM" in sc:
        out.add("MEM")
    if "CHLORAMPHENICOL" in sc:
        out.add("CHL")
    if "SULFONAMIDE" in sc:
        out.add("FIS")
    if "TETRACYCLINE" in sc:
        out.add("TET")
    if "QUINOLONE" in c or "QUINOLONE" in sc:
        out |= {"CIP", "NAL"}
    if "GENTAMICIN" in sc:
        out.add("GEN")
    if "KANAMYCIN" in sc:
        out.add("KAN")
    if "STREPTOMYCIN" in sc:
        out.add("STR")
    if "SPECTINOMYCIN" in sc:
        out.add("SPT")
    if "TRIMETHOPRIM" in sc:
        out |= {"SXT", "TMP"}
    if "MACROLIDE" in c or "MACROLIDE" in sc or "AZITHROMYCIN" in sc:
        out.add("AZM")
    return out


def bang():
    calls = pd.concat([pd.read_csv(f, sep="\t", dtype=str) for f in TEP_GOI], ignore_index=True)
    tab = {}
    for sym, g in calls.groupby("Element symbol"):
        tab[sym] = Counter(zip(g["Class"], g["Subclass"], g["Element name"])).most_common(1)[0][0]
    acc = {a: Counter(g["Element symbol"]).most_common(1)[0][0]
           for a, g in calls.groupby("Closest reference accession")}
    B = pd.read_csv(ROOT / "results/gr1_catalog_20261208/av_bang_allele.csv", dtype=str)
    cat = {a: set(str(t).split()) if isinstance(t, str) else set() for a, t in zip(B.allele, B.thuoc)}
    return tab, acc, cat


TAB, ACC, CAT = bang()


def gan_A(sym):
    """Tra (tap thuoc hoac None, cach gan)."""
    if not sym:
        return None, "khong ky hieu"
    if sym in CAT:
        return CAT[sym], "bang allele"
    if sym in TAB:
        return thuoc_bo_ba(TAB[sym]), "bang NCBI cuc bo"
    if re.match(r"^(gyrA|gyrB|parC|parE)_", sym):
        return {"CIP", "NAL"}, "dot bien diem"
    if sym.startswith("acrB_R717"):
        return {"AZM"}, "dot bien diem"
    if sym.startswith("ramR_"):
        return set(), "ramR"
    cung = [k for k in TAB if goc(k) == goc(sym)]
    if cung:
        return thuoc_bo_ba(Counter(TAB[k] for k in cung).most_common(1)[0][0]), f"goc ho {goc(sym)}"
    return None, "khong gan"


def gan_B(sym, product):
    th, cach = gan_A(sym)
    if th is not None:
        return th, cach
    p = product if isinstance(product, str) else ""
    if sym in QRDR_TEN or any(p.startswith(q) for q in QRDR_SP):
        return {"CIP", "NAL"}, "B: gene QRDR khong ghi dot bien"
    for chuoi, tien_to in SAN_PHAM:
        if chuoi in p:
            cung = [k for k in TAB if any(k.startswith(t) for t in tien_to)]
            if cung:
                return (thuoc_bo_ba(Counter(TAB[k] for k in cung).most_common(1)[0][0]),
                        f"B: san pham '{chuoi}'")
            cung = [a for a in CAT if any(a.startswith(t) for t in tien_to)]
            if cung:
                return (set(Counter(frozenset(CAT[a]) for a in cung).most_common(1)[0][0]),
                        f"B: san pham '{chuoi}' (bang allele)")
            return None, f"B: san pham '{chuoi}' khong co ung vien"
    return None, cach


def ky_hieu(sp):
    s = sp.source_id.map(ACC)
    g = sp.gene.fillna("")
    return s.where(s.notna(), g.where(g != "", None))


def ma_tran(sp, gids, cot_thuoc):
    M = pd.DataFrame(0, index=pd.Index(gids, name="genome_id"), columns=BAY, dtype=np.uint8)
    for gid, th in zip(sp.genome_id, sp[cot_thuoc]):
        if isinstance(th, (set, frozenset)) and gid in M.index:
            for c in th & set(BAY):
                M.at[gid, c] = 1
    return M


def tach(s):
    out = set()
    for tok in str(s if isinstance(s, str) else "").strip('"').split(","):
        tok = tok.strip().strip('"')
        if tok:
            out.add(re.sub(r"=.*$", "", tok))
    return out


def amrfinder(gids):
    rc = pd.read_csv(ROOT / "results/gr1_reannot_20261120/unified_raw_calls.csv", dtype=str)
    rc = rc[rc.cohort == "external"]
    M = pd.DataFrame(0, index=pd.Index(gids, name="genome_id"), columns=BAY, dtype=np.uint8)
    co = set()
    for k, s in zip(rc.key.astype(str), rc.AMR_genotypes):
        if k in M.index:
            co.add(k)
            for a in tach(s):
                for c in CAT.get(a, set()) & set(BAY):
                    M.at[k, c] = 1
    return M.loc[sorted(co)]


def kappa(a, b):
    a, b = np.asarray(a, float), np.asarray(b, float)
    po = np.mean(a == b)
    pe = a.mean() * b.mean() + (1 - a.mean()) * (1 - b.mean())
    return float((po - pe) / (1 - pe)) if pe < 1 else np.nan


def main():
    sys.stdout.reconfigure(encoding="utf-8")
    OUT.mkdir(parents=True, exist_ok=True)
    sp = pd.read_csv(HAG / "hag_sp_gene_ndaro.csv", dtype=str)
    hoi = pd.read_csv(HAG / "hag_sp_gene_da_hoi.csv", dtype=str).genome_id.tolist()
    print(f"ban ghi NDARO {len(sp)}, bo gen da hoi {len(hoi)}, bo gen co ban ghi {sp.genome_id.nunique()}")
    sp["ky_hieu"] = ky_hieu(sp)
    rA = [gan_A(s if isinstance(s, str) else "") for s in sp.ky_hieu]
    rB = [gan_B(s if isinstance(s, str) else "", p) for s, p in zip(sp.ky_hieu, sp["product"])]
    sp["thuoc_A"], sp["cach_A"] = [x[0] for x in rA], [x[1] for x in rA]
    sp["thuoc_B"], sp["cach_B"] = [x[0] for x in rB], [x[1] for x in rB]
    nguon = np.where(sp.source_id.map(ACC).notna(), "ma tham chieu",
                     np.where(sp.gene.fillna("") != "", "truong gene", "khong co"))
    print("\nnguon ky hieu (ban ghi):", dict(Counter(nguon)))

    # bang ky hieu: moi (ky hieu hoac san pham khi khong ky hieu) mot dong
    sp["nhan"] = sp.ky_hieu.where(sp.ky_hieu.notna(), "[san pham] " + sp["product"].fillna(""))
    rows = []
    for (nhan, cA, cB), g in sp.groupby(["nhan", "cach_A", "cach_B"], dropna=False):
        tA, tB = g.thuoc_A.iloc[0], g.thuoc_B.iloc[0]
        rows.append(dict(nhan=nhan, cach_A=cA, thuoc_A=" ".join(sorted(tA)) if tA is not None else "KHONG GAN",
                         cach_B=cB, thuoc_B=" ".join(sorted(tB)) if tB is not None else "KHONG GAN",
                         ban_ghi=len(g), bo_gen=g.genome_id.nunique(),
                         cham_bay_thuoc_B=bool(tB is not None and tB & set(BAY))))
    KH = pd.DataFrame(rows).sort_values("ban_ghi", ascending=False)
    KH.to_csv(OUT / "hal_ky_hieu.csv", index=False)
    for bt in ["A", "B"]:
        kg = KH[KH[f"thuoc_{bt}"] == "KHONG GAN"]
        co_kh = kg[~kg.nhan.str.startswith("[san pham]")]
        print(f"\nbien the {bt}: KHONG GAN DUOC {int(kg.ban_ghi.sum())} ban ghi; trong do "
              f"{len(co_kh)} ky hieu khac nhau ({int(co_kh.ban_ghi.sum())} ban ghi) va "
              f"{int(kg.ban_ghi.sum() - co_kh.ban_ghi.sum())} ban ghi khong co ky hieu "
              f"({len(kg) - len(co_kh)} menh de san pham)")
        print(kg[["nhan", f"cach_{bt}", "ban_ghi", "bo_gen"]].to_string(index=False))
    pd.set_option("display.width", 250)
    pd.set_option("display.max_colwidth", 70)
    print("\nky hieu/menh de cham bay thuoc theo B (ban ghi >= 1):")
    print(KH[KH.cham_bay_thuoc_B][["nhan", "cach_A", "thuoc_A", "cach_B", "thuoc_B", "ban_ghi",
                                   "bo_gen"]].to_string(index=False))

    MA_ = ma_tran(sp, hoi, "thuoc_A")
    MB_ = ma_tran(sp, hoi, "thuoc_B")
    MA_.to_csv(OUT / "hal_allele_bo_gen_A.csv")
    MB_.to_csv(OUT / "hal_allele_bo_gen_B.csv")

    # bo gen huan luyen cua cohort, dung tap cua dot HAG
    import hag_chay as HC
    lab, _ = HC.huan_luyen(None)
    lab = lab[lab.antibiotic.isin(MA)]
    tr = sorted(set(lab.genome_id.astype(str)) & set(hoi))
    AM = amrfinder(tr)
    tr = list(AM.index)
    print(f"\nbo gen huan luyen cohort co sp_gene va AMRFinderPlus: {len(tr)}")
    o = []
    for bt, M in [("A", MA_), ("B", MB_)]:
        for c in BAY:
            a, b = M.loc[tr, c].values, AM.loc[tr, c].values
            o.append(dict(bien_the=bt, ma=c, thuoc=MA_NGUOC[c], n=len(tr), mang_bvbrc=int(a.sum()),
                          mang_amrfinder=int(b.sum()), ca_hai=int((a & b).sum()),
                          chi_bvbrc=int((a & (1 - b)).sum()), chi_amrfinder=int(((1 - a) & b).sum()),
                          kappa=kappa(a, b)))
    DT = pd.DataFrame(o)
    DT.to_csv(OUT / "hal_dong_thuan.csv", index=False)
    print(DT.to_string(index=False))
    tom = DT.assign(dat=DT.kappa >= 0.80).groupby("bien_the").agg(so_dat=("dat", "sum"),
                                                                   kappa_tb=("kappa", "mean"))
    print("\n", tom.to_string())
    a, b = tom.loc["A"], tom.loc["B"]
    if b.so_dat > a.so_dat or (b.so_dat == a.so_dat and b.kappa_tb > a.kappa_tb):
        chon = "B"
    else:
        chon = "A"
    d = DT[DT.bien_the == chon]
    giu = pd.DataFrame(dict(thuoc=d.thuoc, ma=d.ma, kappa=d.kappa, giu=d.kappa >= 0.80, bien_the=chon))
    giu.to_csv(OUT / "hal_thuoc_giu.csv", index=False)
    print(f"\nCHON bien the {chon}; thuoc giu (kappa >= 0,80): {list(giu[giu.giu].thuoc)}; "
          f"loai: {list(giu[~giu.giu].thuoc)}")


if __name__ == "__main__":
    main()
