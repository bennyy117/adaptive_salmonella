"""Dot AX: nguong gentamicin 8 hay 16 (dem thu bay).

  python code/gr1_catalog/part_ax.py > results/gr1_catalog_20261208/part_ax_console.txt

Moi dinh nghia chep tu results/gr1_catalog_20261208/PREREGISTRATION_AX.md.
Cach cham AX1 va AX2, chot luc viet ma (truoc khi chay): dat khi CA do mot luot (dot J) LAN do hai luot
(dot AT) cung de nghi dong ay. Nhieu ban ghi MIC cho mot bo gen: lay da so, hoa thi bo (nhu dot AW).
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
sys.path.insert(0, str(ROOT / "code/gr1_scaling"))
import cat as K       # noqa: E402
import cohort as CO   # noqa: E402

K.utf8()
X, Y, sv = K.load_external()
FAM = {d: list(v) for d, v in K.CN.FAM_DRUG.items()}
src = CO.read_keyed(ROOT / "results/gr1_residual_20261206/external_labels_lab_plus_mic_clsi_source.csv",
                    numeric=False).reindex(index=X.index, columns=K.DRUGS)
raw = pd.read_csv(ROOT / "results/gr1_evidence_20261129/external_amr_raw.csv", dtype=str)
gen = raw[(raw.antibiotic == "gentamicin") & raw.genome_id.isin(X.index)]
g = gen[(gen.evidence == "Laboratory Method") & (gen.measurement_unit == "mg/L")].copy()
g["v"] = pd.to_numeric(g.measurement_value, errors="coerce")
co_chu = set(gen[(gen.evidence != "Computational Method") & gen.resistant_phenotype.notna()].genome_id)


def lop1(sign, v, s_max, r_min):
    sg = sign.strip() if isinstance(sign, str) else ""
    if np.isnan(v):
        return None
    if sg in ("<=", "<"):
        return "S" if v <= s_max else None
    if sg == ">":
        return "R" if v >= r_min / 2 else None
    if sg == ">=":
        return "R" if v >= r_min else None
    if sg in ("", "=", "=="):
        return "S" if v <= s_max else ("R" if v >= r_min else "I")
    return None


def xep(s_max, r_min):
    out = {}
    for gid, q in g.groupby("genome_id"):
        cls = [c for c in (lop1(sg, v, s_max, r_min) for sg, v in zip(q.measurement_sign, q.v)) if c]
        if not cls:
            continue
        c = Counter(cls).most_common()
        out[gid] = "hoa" if len(c) > 1 and c[0][1] == c[1][1] else c[0][0]
    return pd.Series(out, dtype=object)


cu, moi = xep(4, 16), xep(2, 8)
doi_duoc = X.index[(src["GEN"] != "kieu_hinh").to_numpy() & X.index.isin(cu.index)]
print(f"gentamicin: {g.genome_id.nunique()} bo gen co MIC mg/L | o co the doi (nguon khong phai chu lab ghi, co MIC): "
      f"{len(doi_duoc)} | trong so ay co chu lab ghi: {len(set(doi_duoc) & co_chu)}")
print(f"nhieu ban ghi MIC mot bo gen: {int((g.groupby('genome_id').size() > 1).sum())} | hoa (cu/moi): "
      f"{int((cu == 'hoa').sum())}/{int((moi == 'hoa').sum())}")

# ------------------------------------------------------------------ tai lap nhan cu
y0 = Y["GEN"].reindex(doi_duoc)
lab_cu = cu.reindex(doi_duoc).map({"S": 0.0, "R": 1.0})
khop = pd.crosstab(y0.fillna(-1).map({-1: "bo", 0: "S", 1: "R"}), cu.reindex(doi_duoc).fillna("khong xep"),
                   rownames=["nhan hien co"], colnames=["xep lai voi nguong cu"])
print("\nkiem tai lap: nhan hien co so voi xep lai bang nguong cu (S den 4, I 8, R tu 16)")
print(khop.to_string())

# ------------------------------------------------------------------ nhan moi
Yn = Y.copy()
Yn.loc[doi_duoc, "GEN"] = moi.reindex(doi_duoc).map({"S": 0.0, "R": 1.0}).to_numpy()
y1 = Yn["GEN"].reindex(doi_duoc)
bang = pd.crosstab(y0.fillna(-1).map({-1: "bo", 0: "S", 1: "R"}), y1.fillna(-1).map({-1: "bo", 0: "S", 1: "R"}),
                   rownames=["nguong cu"], colnames=["nguong moi"])
print("\n" + "=" * 30, "o doi lop giua hai nguong (chi o nguon MIC)")
print(bang.to_string())
sang_R = int(((y0 != 1) & (y1 == 1)).sum())
print(f"ca cohort, GEN co nhan: cu {int(Y['GEN'].notna().sum())} o ({int(Y['GEN'].sum())} khang) | moi "
      f"{int(Yn['GEN'].notna().sum())} o ({int(Yn['GEN'].sum())} khang)")

# ------------------------------------------------------------------ phan bo MIC theo ho
print("\n" + "=" * 30, "phan bo MIC gentamicin (bo gen nguon MIC) theo ho mang")
nhom = pd.Series(np.select([X["ant"] > 0, X["aac"] > 0, X["aph"] > 0], ["ant", "aac (khong ant)", "chi aph"],
                           "khong ho nao trong ba"), index=X.index)


def nhan_mic(q):
    vals = sorted({(s if isinstance(s, str) and s.strip() not in ("=", "") else "") + f"{v:g}"
                   for s, v in zip(q.measurement_sign, q.v) if not np.isnan(v)})
    return vals[0] if len(vals) == 1 else "nhieu gia tri"


mic1 = g[g.genome_id.isin(doi_duoc)].groupby("genome_id").apply(nhan_mic, include_groups=False)
thu_tu = sorted(mic1.unique(), key=lambda s: (float(re.sub(r"[^\d.]", "", s) or 999), s))
pb = pd.crosstab(nhom.reindex(mic1.index), mic1).reindex(columns=thu_tu)
print(pb.to_string())
pb.to_csv(OUT / "ax_mic_theo_ho.csv")


# ------------------------------------------------------------------ do lai
def dong_gen(a):
    return a[(a.thuoc == "GEN") & a.ho.isin(["ant", "aac", "aph"])][
        ["ho", "trong_danh_muc", "n_don", "R_don", "p_don", "p_nen", "liet_sai", "thieu"]]


ket = {}
for ten, Yx in (("cu (R tu 16)", Y), ("moi (R tu 8)", Yn)):
    a1 = K.audit(X, Yx, FAM); c1 = K.revise(a1, FAM)
    a2 = K.audit(X, Yx, c1); c2 = K.revise(a2, c1)
    print("\n" + "=" * 30, f"nguong {ten}")
    print("do mot luot (dot J), dong GEN:")
    print(dong_gen(a1).round(3).to_string(index=False))
    print("dong de nghi, mot luot:\n" + K.fmt_cat_diff(FAM, c1))
    print("do hai luot (dot AT), luot hai, dong GEN:")
    print(dong_gen(a2).round(3).to_string(index=False))
    print("dong de nghi, hai luot:\n" + K.fmt_cat_diff(FAM, c2))
    r_ant = a1[(a1.thuoc == "GEN") & (a1.ho == "ant")].iloc[0]
    r_aph = a1[(a1.thuoc == "GEN") & (a1.ho == "aph")].iloc[0]
    ket[ten] = dict(ant=bool(r_ant.thieu) and "ant" in c2["GEN"], aph=bool(r_aph.liet_sai) and "aph" not in c2["GEN"],
                    c2=c2)
    pd.concat([dong_gen(a1).assign(luot="mot"), dong_gen(a2).assign(luot="hai")]).assign(nguong=ten).to_csv(
        OUT / f"ax_tap_don_{'cu' if ten.startswith('cu') else 'moi'}.csv", index=False)

# ------------------------------------------------------------------ AX4
cat_sua = K.revise(K.audit(X, Y, FAM), FAM)
cat_fox = {d: list(v) + (["blaFOX"] if d in ("AMP", "AUG") and "blaFOX" not in v else []) for d, v in cat_sua.items()}


def gen_sai(Yx, cat):
    y = Yx["GEN"].dropna(); t = y.to_numpy() > 0
    p = K.rule_pred(X.loc[y.index], cat, "GEN")
    return int((t & ~p).sum()), int((~t & p).sum()), int(t.sum()), len(t)


fn0, fp0, r0, n0 = gen_sai(Y, cat_fox); fn1, fp1, r1, n1 = gen_sai(Yn, cat_fox)
print("\n" + "=" * 30, "danh muc sua cong blaFOX, cot GEN")
print(f"nguong cu: {n0} o, {r0} khang, bo sot {fn0}, bao nham {fp0} | nguong moi: {n1} o, {r1} khang, bo sot {fn1}, bao nham {fp1}")

print("\n" + "=" * 30, "cham du doan")
k = ket["moi (R tu 8)"]
print(f"AX1 du doan: nguong moi, ant vao GEN van duoc de nghi (ca mot luot lan hai luot) -> {k['ant']} -> {'dat' if k['ant'] else 'TRUOT'}")
print(f"AX2 du doan: nguong moi, bo aph khoi GEN van duoc de nghi (ca mot luot lan hai luot) -> {k['aph']} -> {'dat' if k['aph'] else 'TRUOT'}")
print(f"AX3 du doan: so o MIC doi tu nhay hoac bo sang khang khong qua 30 -> {sang_R} -> {'dat' if sang_R <= 30 else 'TRUOT'}")
print(f"AX4 du doan: bo sot GEN cua danh muc sua cong blaFOX doi khong qua 5 o -> {fn0} -> {fn1} ({fn1 - fn0:+d}) -> "
      f"{'dat' if abs(fn1 - fn0) <= 5 else 'TRUOT'}")

# ================================================================== HAU NGHIEM (khong cham)
print("\n" + "=" * 30, "HAU NGHIEM, khong cham")
doi = doi_duoc[((y0 != 1) & (y1 == 1)).to_numpy()]
print("cac o sang khang, theo nhom ho mang va serovar:")
print(pd.crosstab(nhom.reindex(doi), sv.reindex(doi)).to_string())
B = pd.read_csv(OUT / "av_bang_allele.csv")
gen_al = set(B[B.thuoc.fillna("").str.split().map(lambda t: "GEN" in t)].allele)
rc = pd.read_csv(ROOT / "results/gr1_reannot_20261120/unified_raw_calls.csv", dtype=str)
al_by = dict(zip(rc.key, rc.AMR_genotypes.fillna("").map(
    lambda s: {re.sub(r"=.*$", "", t.strip().strip('"')) for t in s.strip('"').split(",") if t.strip()})))
for ten, Yx in (("cu", Y), ("moi", Yn)):
    y = Yx["GEN"].dropna(); t = y.to_numpy() > 0
    p = np.array([bool(al_by.get(k_, set()) & gen_al) for k_ in y.index])
    print(f"danh muc may (dot AV), GEN, nguong {ten}: bo sot {int((t & ~p).sum())}, bao nham {int((~t & p).sum())}")
