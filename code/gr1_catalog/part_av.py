"""Dot AV: danh muc may dung tu truong Subclass cua NCBI (dem thu bay).

  python code/gr1_catalog/part_av.py > results/gr1_catalog_20261208/part_av_console.txt

Moi dinh nghia chep tu results/gr1_catalog_20261208/PREREGISTRATION_AV.md. Ghi them bang allele
(av_bang_allele.csv) va bo allele cua moi bo gen (av_allele_bo_gen.csv) de dot AW dung lai.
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
D10 = K.DRUGS
D9 = [d for d in D10 if d != "CIP"]

# ------------------------------------------------------------------ bang allele
files = [ROOT / "results/gr1_reannot_20261120/amrfinder_full_calls.tsv",
         ROOT / "results/gr1_reannot_20261120/amrfinder_calls.tsv",
         ROOT / "results/fis_amrfinderplus2026_calls.tsv"]
calls = pd.concat([pd.read_csv(f, sep="\t", dtype=str) for f in files], ignore_index=True)
tab = {}
for sym, g in calls.groupby("Element symbol"):
    trip = Counter(zip(g["Class"], g["Subclass"], g["Element name"]))
    if len(set((c, s) for c, s, _ in trip)) > 1:
        print(f"  ghi khac nhau giua cac tep: {sym} {dict(trip)}")
    tab[sym] = trip.most_common(1)[0][0]

rc = pd.read_csv(ROOT / "results/gr1_reannot_20261120/unified_raw_calls.csv", dtype=str)


def tach(s, giu_hau_to=True):
    out = set()
    for tok in str(s if isinstance(s, str) else "").strip('"').split(","):
        tok = tok.strip().strip('"')
        if not tok:
            continue
        if "=" in tok and not giu_hau_to:
            continue
        out.add(re.sub(r"=.*$", "", tok))
    return out


rc["allele"] = rc.AMR_genotypes.map(tach)
rc["allele_khong_hau_to"] = rc.AMR_genotypes.map(lambda s: tach(s, False))
dem = Counter(a for s in rc.allele for a in s)


def goc(sym):
    return re.sub(r"-?\d+$", "", sym)


cach = {}
for sym in dem:
    if sym in tab:
        cach[sym] = "bang NCBI tai cho"
        continue
    if re.match(r"^(gyrA|gyrB|parC|parE)_", sym):
        tab[sym] = ("QUINOLONE", "QUINOLONE", "dot bien diem QRDR"); cach[sym] = "luat dot bien diem"
    elif sym.startswith("acrB_R717"):
        tab[sym] = ("MACROLIDE", "AZITHROMYCIN", "dot bien diem acrB"); cach[sym] = "luat dot bien diem"
    elif sym.startswith("ramR_"):
        cach[sym] = "khong gan (ramR)"
    else:
        cung = [k for k in list(tab) if cach.get(k, "bang NCBI tai cho") == "bang NCBI tai cho" and goc(k) == goc(sym)]
        if cung:
            tab[sym] = Counter(tab[k] for k in cung).most_common(1)[0][0]; cach[sym] = f"goc ho {goc(sym)}"
        else:
            cach[sym] = "khong gan (khong co allele cung goc ho)"


def thuoc(sym):
    if sym not in tab:
        return set()
    c, sc, name = (str(x).upper() for x in tab[sym])
    nm = name.lower() if isinstance(name, str) else ""
    out = set()
    bl = "BETA-LACTAM" in c
    cc = "class c" in str(tab[sym][2]).lower()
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


B = pd.DataFrame([dict(allele=a, so_bo_gen=dem[a], cach_gan=cach[a],
                       Class=tab.get(a, ("", "", ""))[0], Subclass=tab.get(a, ("", "", ""))[1],
                       ten=tab.get(a, ("", "", ""))[2], thuoc=" ".join(sorted(thuoc(a))))
                  for a in dem]).sort_values("so_bo_gen", ascending=False)
B.to_csv(OUT / "av_bang_allele.csv", index=False)
print(f"{len(dem)} allele trong hai cohort | gan tu bang NCBI {sum(v == 'bang NCBI tai cho' for v in cach.values())} | "
      f"luat dot bien diem {sum(v == 'luat dot bien diem' for v in cach.values())} | "
      f"goc ho {sum(str(v).startswith('goc ho') for v in cach.values())} | khong gan {sum(str(v).startswith('khong gan') for v in cach.values())}")
print("\n" + "=" * 30, "bang allele mang boi tu 5 bo gen")
print(B[B.so_bo_gen >= 5][["allele", "so_bo_gen", "Class", "Subclass", "thuoc", "cach_gan"]].to_string(index=False))

# ------------------------------------------------------------------ AV1
print("\n" + "=" * 30, "AV1 (khong phai phep thu moi)")
def co(prefix, d):
    al = [a for a in dem if a.startswith(prefix)]
    return al, [d in thuoc(a) for a in al]
kiem = [("blaHER", "AXO", False), ("aph(3'')-Ib", "GEN", False), ("aph(6)-Id", "GEN", False),
        ("ant(2'')-Ia", "GEN", True), ("blaFOX", "AMP", True), ("blaFOX", "AUG", True), ("blaCARB", "AUG", False)]
ok1 = True
for pre, d, muon in kiem:
    al, v = co(pre, d)
    dung = bool(al) and all(x == muon for x in v)
    ok1 &= dung
    print(f"  {pre} cho {d}: allele {al} -> tinh {v} (muon {muon}) -> {'khop' if dung else 'KHONG KHOP'}")
print(f"AV1 du doan: danh muc may tai lap cac dong sua -> {'dat' if ok1 else 'TRUOT'}")

# ------------------------------------------------------------------ cham bon danh muc
Xe, Ye, sv = K.load_external()
Xi, Yi, s_int, _ = K.load_internal()
cat_sua = K.revise(K.audit(Xe, Ye, K.CN.FAM_DRUG), K.CN.FAM_DRUG)
cat_fox = {d: list(v) + (["blaFOX"] if d in ("AMP", "AUG") and "blaFOX" not in v else []) for d, v in cat_sua.items()}
al_by = dict(zip(rc.key, rc.allele))
al_by_nh = dict(zip(rc.key, rc.allele_khong_hau_to))


def pred_may(keys, d, nh=False):
    src = al_by_nh if nh else al_by
    return np.array([any(d in thuoc(a) for a in src.get(k, set())) for k in keys])


rows = []
for coh, X, Y in (("ngoai", Xe, Ye), ("noi bo", Xi, Yi)):
    for d in D10:
        y = Y[d].dropna(); t = y.to_numpy() > 0
        preds = {"goc": K.rule_pred(X.loc[y.index], K.CN.FAM_DRUG, d), "sua": K.rule_pred(X.loc[y.index], cat_sua, d),
                 "sua_fox": K.rule_pred(X.loc[y.index], cat_fox, d), "may": pred_may(y.index, d),
                 "may_khong_hau_to": pred_may(y.index, d, True)}
        for ten, p in preds.items():
            rows.append(dict(cohort=coh, thuoc=d, danh_muc=ten, n=len(t), R=int(t.sum()),
                             FN=int((t & ~p).sum()), FP=int((~t & p).sum())))
S = pd.DataFrame(rows); S["sai"] = S.FN + S.FP
S.to_csv(OUT / "av_cham.csv", index=False)
print("\n" + "=" * 30, "o sai theo thuoc (FN cong FP)")
pv = S.pivot_table(index=["cohort", "thuoc"], columns="danh_muc", values="sai")
print(pv[["goc", "sua", "sua_fox", "may", "may_khong_hau_to"]].to_string())
g9 = S[S.thuoc.isin(D9)].groupby(["cohort", "danh_muc"])[["R", "FN", "FP", "sai"]].sum()
print("\n" + "=" * 30, "gop chin thuoc (tru CIP)")
print(g9.to_string())


def sai9(coh, dm):
    return int(g9.loc[(coh, dm), "sai"])


for coh, ten in (("ngoai", "AV2"), ("noi bo", "AV3")):
    m, r = sai9(coh, "may"), sai9(coh, "sua_fox")
    print(f"{ten} du doan: {coh}, may khong qua 1,10 lan sua cong blaFOX -> {m} so voi {r} ({m / r:.3f} lan) -> "
          f"{'dat' if m <= 1.10 * r else 'TRUOT'}")
me, ge = sai9("ngoai", "may"), sai9("ngoai", "goc"); mi, gi = sai9("noi bo", "may"), sai9("noi bo", "goc")
print(f"AV4 du doan: may it hon goc tu 30 phan tram ngoai cohort va it hon o noi bo -> ngoai {me} so voi {ge} "
      f"({1 - me / ge:.1%} it hon), noi bo {mi} so voi {gi} -> {'dat' if me <= 0.7 * ge and mi < gi else 'TRUOT'}")
print("\nCIP rieng (nhan gop trung gian vao nhay):")
print(S[S.thuoc == "CIP"].pivot_table(index="cohort", columns="danh_muc", values="sai").to_string())

# ------------------------------------------------------------------ cho khac nhau
print("\n" + "=" * 30, "allele ma danh muc may va danh muc sua cong blaFOX xu ly khac nhau (chin thuoc)")
fam_of = {a: K.CN.canon(a) for a in dem}
khac = []
for a in dem:
    f = fam_of[a]
    for d in D9:
        trong_sua = f in cat_fox[d] if f else False
        trong_may = d in thuoc(a)
        if trong_sua != trong_may:
            khac.append(dict(allele=a, ho=f, thuoc=d, sua=trong_sua, may=trong_may, so_bo_gen=dem[a]))
KH = pd.DataFrame(khac).sort_values("so_bo_gen", ascending=False)
KH.to_csv(OUT / "av_khac_nhau.csv", index=False)
print(KH.head(40).to_string(index=False))

# ------------------------------------------------------------------ tung o doi
print("\n" + "=" * 30, "moi o co nhan ma danh muc may va danh muc sua cong blaFOX doan khac nhau")
oo = []
for coh, X, Y in (("ngoai", Xe, Ye), ("noi bo", Xi, Yi)):
    for d in D10:
        y = Y[d].dropna(); t = y.to_numpy() > 0
        p0 = K.rule_pred(X.loc[y.index], cat_fox, d); p1 = pred_may(y.index, d)
        for k, tt, a0, a1 in zip(y.index, t, p0, p1):
            if a0 != a1:
                gay = sorted(a for a in al_by.get(k, set())
                             if (d in thuoc(a)) != (bool(fam_of.get(a)) and fam_of.get(a) in cat_fox[d]))
                oo.append(dict(cohort=coh, thuoc=d, key=k, khang=int(tt), sua_fox=int(a0), may=int(a1),
                               may_dung=int(a1 == tt), allele_gay=" ".join(gay) or "khong allele nao giai thich"))
OO = pd.DataFrame(oo)
OO.to_csv(OUT / "av_o_doi.csv", index=False)
print(OO.to_string(index=False))
print("\ntom tat: so o doi, so o may dung hon, so o may sai hon, theo cohort va thuoc")
print(OO.groupby(["cohort", "thuoc"]).agg(o_doi=("key", "size"), may_dung_hon=("may_dung", "sum")).to_string())

# ------------------------------------------------------------------ nhanh phu
nd = Counter()
for s_ in rc.AMR_genotypes.dropna():
    for tok in s_.strip('"').split(","):
        tok = tok.strip().strip('"')
        if "=" in tok:
            nd[tok.split("=", 1)[1]] += 1
print("\nnhanh phu (bo loi goi co hau to) khong cong bang: hau to gom", dict(nd.most_common()),
      "; moi dot bien diem mang hau to POINT, nen nhanh phu bo luon gyrA va parC")
