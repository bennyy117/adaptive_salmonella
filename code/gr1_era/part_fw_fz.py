"""Dem thu bon muoi mot: cham FW, FX, FY, FZ theo PREREGISTRATION_FW_FZ.md.

  /c/Python313/python.exe -P code/gr1_era/part_fw_fz.py > results/lech_mot_20261229/part_fw_fz_console.txt
"""
import re
import sys
import xml.etree.ElementTree as ET
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import fisher_exact

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "results/lech_mot_20261229"
sys.path.insert(0, str(ROOT / "code/gr1_catalog")); sys.path.insert(0, str(ROOT / "code/gr1_era"))
import cat as K      # noqa: E402
import ngoai30 as N  # noqa: E402

K.utf8()
pd.set_option("display.width", 250); pd.set_option("display.max_colwidth", 60)
BANG = ["Anatum", "Enteritidis", "Heidelberg", "Infantis", "Kentucky", "Montevideo", "Newport", "Saintpaul"]


def chuan(s):
    s = str(s)
    for b in BANG + ["Typhimurium"]:
        if b.lower() in s.lower():
            return b
    return "" if s in ("", "nan") else "khac:" + s[:30]


ALS, SV, nam, Xe, Ye, cat_noi, cat_ngoai, Xi, Yi = N.nap()
keys = [str(k) for k in Ye.index]
G = pd.read_csv(ROOT / "results/lech_ban_ghi_20261228/fu_da_so.csv", dtype={"bo_gen": str}).set_index("bo_gen").loc[keys]
HSD = ROOT / "results/dong_20261227/ho_so"
B = np.stack([np.unpackbits(np.load(HSD / f"{k}.npz")["co"])[:200_000] for k in keys]).astype(np.float32)
nB = B.sum(axis=1); sv = np.array([SV.get(k, "") for k in keys])

# ---------------- FW
M = pd.read_csv(OUT / "fw_bvbrc_meta.csv", dtype=str)
M["ghi"] = M.serovar.map(chuan)
M["so"] = M.genome_id.str.split(".").str[1].astype(int)
rows = []
for _, r in M.sort_values("so").iterrows():
    g = r.genome_id
    if g in G.index:
        rows.append(dict(bo_gen=g, trong_cohort=True, ghi=r.ghi, so_kmer=int(G.at[g, "so_kmer"]), da_so=G.at[g, "da_so"], d_gan_nhat=np.nan))
        continue
    f = OUT / "ho_so_fw" / f"{g}.npz"
    if not f.exists():
        rows.append(dict(bo_gen=g, trong_cohort=False, ghi=r.ghi, so_kmer=-1, da_so="", d_gan_nhat=np.nan)); continue
    v = np.unpackbits(np.load(f)["co"])[:200_000].astype(np.float32)
    d = (v.sum() + nB - 2 * (B @ v)) / 200_000
    o = np.argsort(d)[:10]
    rows.append(dict(bo_gen=g, trong_cohort=False, ghi=r.ghi, so_kmer=int(v.sum()), da_so=pd.Series(sv[o]).value_counts().index[0], d_gan_nhat=round(float(d[o[0]]), 5)))
W = pd.DataFrame(rows).merge(M[["genome_id", "serovar", "collection_year", "biosample_accession", "sra_accession", "bioproject_accession", "mlst", "strain", "genome_name"]],
                             left_on="bo_gen", right_on="genome_id", how="left").drop(columns="genome_id")
W.to_csv(OUT / "fw_cua_so.csv", index=False)
print("CUA SO 590.12870 toi 590.12930 (va 590.12643):")
print(W[["bo_gen", "trong_cohort", "ghi", "da_so", "so_kmer", "d_gan_nhat", "collection_year", "bioproject_accession", "mlst", "strain"]].to_string(index=False))
Wi = W.set_index("bo_gen")


def gen(g):
    return (Wi.at[g, "da_so"], int(Wi.at[g, "so_kmer"])) if g in Wi.index else (None, -1)


def ghi(g):
    return Wi.at[g, "ghi"] if g in Wi.index else None


cua = W[W.bo_gen != "590.12643"]
def tan_so(s, tru):
    c = cua[cua.bo_gen != tru].ghi
    return float((c == s).mean())


print("\nFW:")
kq = {}
for ma, g, du in (("FW1", "590.12894", "Enteritidis"), ("FW2", "590.12898", "Enteritidis")):
    ds, nk = gen(g)
    if ds is None or nk < 100_000:
        kq[ma] = "KHONG PHAI PHEP THU"; print(f"  {ma}: {g} da so {ds}, k-mer {nk} -> khong phai phep thu"); continue
    kq[ma] = "DAT" if ds == du else "TRUOT"
    print(f"  {ma}: bo gen {g} da so {ds} (k-mer {nk}), du doan {du} -> {kq[ma]} | tan so {du} trong cua so {tan_so(du, g):.3f}")
g = "590.12894"; s = ghi(g)
kq["FW3"] = "KHONG PHAI PHEP THU" if s is None else ("DAT" if s == "Saintpaul" else "TRUOT")
print(f"  FW3: ban ghi {g} ghi {s!r} (goc {Wi.at[g, 'serovar'] if g in Wi.index else None!r}), du doan Saintpaul -> {kq['FW3']} | tan so Saintpaul trong cua so {tan_so('Saintpaul', g):.3f}")
ds7, nk7 = gen("590.12897"); s8 = ghi("590.12898")
if ds7 is None or nk7 < 100_000 or s8 not in BANG:
    kq["FW4"] = "KHONG PHAI PHEP THU"
    print(f"  FW4: bo gen 590.12897 da so {ds7}, k-mer {nk7}; ban ghi 590.12898 ghi {s8} -> khong phai phep thu")
else:
    kq["FW4"] = "DAT" if ds7 == s8 else "TRUOT"; print(f"  FW4: {ds7} so voi {s8} -> {kq['FW4']}")
ngoai = W[(~W.trong_cohort) & (W.so_kmer >= 100_000) & W.ghi.isin(BANG) & (W.bo_gen != "590.12643")]
ngoai = ngoai[(ngoai.bo_gen.str.split(".").str[1].astype(int) < 12892) | (ngoai.bo_gen.str.split(".").str[1].astype(int) > 12904)]
if len(ngoai) < 5:
    kq["FW5"] = "KHONG PHAI PHEP THU"; print(f"  FW5: chi {len(ngoai)} ban ghi du dieu kien -> khong phai phep thu")
else:
    k = int((ngoai.da_so == ngoai.ghi).sum()); kq["FW5"] = "DAT" if k / len(ngoai) >= 0.8 else "TRUOT"
    print(f"  FW5: khop chinh minh {k}/{len(ngoai)} = {k / len(ngoai):.3f} -> {kq['FW5']}")
print("  ban ghi ngoai cohort trong cua so, moi ban ghi:", len(W[~W.trong_cohort & (W.bo_gen != '590.12643')]),
      "| khong giong S. enterica:", W[(W.so_kmer >= 0) & (W.so_kmer < 100_000)].bo_gen.tolist(),
      "| serovar ghi ngoai bang:", W[~W.ghi.isin(BANG)][["bo_gen", "ghi"]].values.tolist())

# ---------------- FX
meta = pd.read_csv(ROOT / "results/seqgraph_data/external_meta.csv", dtype=str).rename(columns={"Unnamed: 0": "key"}).drop_duplicates("key").set_index("key")
st = pd.Series({k: (str(meta.at[k, "mlst"]).split(".")[-1] if k in meta.index and str(meta.at[k, "mlst"]) not in ("nan", "") else "") for k in keys})
rec = pd.Series(dict(zip(keys, sv)))
print(f"\nFX: bo gen co ST: {int((st != '').sum())} tren {len(keys)}")
lech_mlst = {}
for k in keys:
    if st[k] == "":
        continue
    khac = rec[(st == st[k]) & (rec.index != k)]
    if len(khac) < 3:
        continue
    vc = khac.value_counts()
    if vc.iloc[0] / len(khac) < 0.7:
        continue
    lech_mlst[k] = vc.index[0] != rec[k]
LM = pd.Series(lech_mlst)
G["phan_giai"] = G.index.isin(LM.index); G["lech_mlst"] = G.index.map(LM).fillna(False).astype(bool)
G["st"] = st
for ma, nhom, nguong, can, tin in (("FX1", G.lech, ">=", 10, 0.7), ("FX2", ~G.lech, "<=", 1000, 0.02), ("FX3", G.lech_da_so, ">=", 10, 0.7)):
    pg = G[nhom & G.phan_giai]; k = int(pg.lech_mlst.sum())
    if len(pg) < can:
        kq[ma] = "KHONG PHAI PHEP THU"; print(f"  {ma}: phan giai {len(pg)} < {can} -> khong phai phep thu"); continue
    ti = k / len(pg); ok = ti >= tin if nguong == ">=" else ti <= tin
    kq[ma] = "DAT" if ok else "TRUOT"
    print(f"  {ma}: nhom {int(nhom.sum())}, phan giai {len(pg)}, lech MLST {k} = {ti:.3f} (nguong {nguong} {tin}) -> {kq[ma]}")
pg = G[G.phan_giai]
a = int((pg.o_sai & pg.lech_mlst).sum()); b = int((pg.o_sai & ~pg.lech_mlst).sum()); c = int((~pg.o_sai & pg.lech_mlst).sum()); d = int((~pg.o_sai & ~pg.lech_mlst).sum())
o_, p_ = fisher_exact([[a, b], [c, d]], alternative="greater")
kq["FX4"] = "DAT" if p_ < 0.05 else "TRUOT"
print(f"  FX4: lech MLST o bo gen co o sai {a}/{a + b}, khong co {c}/{c + d}, OR {o_:.2f}, p mot phia {p_:.5f} -> {kq['FX4']}")
print("\n  bang cheo FU (da chot) x MLST, chi bo gen phan giai duoc:")
print(pd.crosstab(pg.lech, pg.lech_mlst, rownames=["lech FU"], colnames=["lech MLST"]).to_string())
print("\n  bo gen lech FU theo quy tac da so: ST, serovar ghi, serovar da so k-mer, lech MLST")
print(G[G.lech_da_so][["serovar", "da_so", "so_kmer", "st", "phan_giai", "lech_mlst", "lech", "o_sai"]].to_string())
print("\n  bo gen lech MLST ma khong lech theo ca hai quy tac k-mer:")
print(G[G.lech_mlst & ~G.lech & ~G.lech_da_so][["serovar", "da_so", "so_kmer", "d_cung_serovar", "st", "o_sai"]].to_string())
G.reset_index().to_csv(OUT / "fx_mlst.csv", index=False)

# ---------------- FY
print("\nFY:")
BV = pd.read_csv(ROOT / "results/gr1_era_20261223/fm_bvbrc_meta.csv", dtype=str).drop_duplicates("genome_id").set_index("genome_id")
R = pd.read_csv(OUT / "fy_ena_run.csv", dtype=str)
bs_info = {}
for f in (OUT / "fy_biosample").glob("*.xml"):
    t = ET.parse(f).getroot()
    for b in t.iter("BioSample"):
        at = {a.get("attribute_name"): (a.text or "") for a in b.iter("Attribute")}
        ids = {i.get("db"): (i.text or "") for i in b.iter("Id")}
        own = b.find(".//Owner/Name"); title = b.find(".//Description/Title")
        bs_info[b.get("accession")] = dict(serovar=at.get("serovar", ""), strain=at.get("strain", ""), isolate=at.get("isolate", ""),
                                          ten_mau=ids.get("Sample name", ""), chu=(own.text if own is not None else ""), tieu_de=(title.text if title is not None else ""),
                                          ngay_thu=at.get("collection_date", ""), sra=ids.get("SRA", ""))
khoi = ["590.12893", "590.12895", "590.12896", "590.12899", "590.12900", "590.12901", "590.12902", "590.12903"]
fy = []
for g in khoi + ["590.12643"]:
    bs = str(BV.at[g, "biosample_accession"]); sra = str(BV.at[g, "sra_accession"])
    rr = R[R.bo_gen == g]
    i = bs_info.get(bs, {})
    fy.append(dict(bo_gen=g, ghi_bvbrc=SV.get(g, ""), biosample=bs, serovar_biosample=i.get("serovar", ""), strain=i.get("strain", ""), isolate=i.get("isolate", ""),
                   ten_mau=i.get("ten_mau", ""), chu=i.get("chu", "")[:30], sra=sra, mau_cua_luot=";".join(rr.sample_accession.fillna("")),
                   srs=";".join(rr.secondary_sample_accession.fillna("")), thu_vien=";".join(rr.library_name.fillna("")), bi_danh_mau=";".join(rr.sample_alias.fillna("")),
                   tieu_de_tn=";".join(rr.experiment_title.fillna(""))[:60], cong_bo=";".join(rr.first_public.fillna("")), trung_tam=";".join(rr.center_name.fillna(""))))
FY = pd.DataFrame(fy)
FY.to_csv(OUT / "fy_chuoi.csv", index=False)
print(FY.drop(columns=["tieu_de_tn"]).to_string(index=False))
k1 = FY[FY.bo_gen.isin(khoi) & (FY.sra != "nan") & (FY.mau_cua_luot != "")]
if len(k1) < 4:
    kq["FY1"] = "KHONG PHAI PHEP THU"
else:
    kq["FY1"] = "DAT" if all(r.biosample in r.mau_cua_luot.split(";") for r in k1.itertuples()) else "TRUOT"
print(f"  FY1: {len(k1)} ban ghi co luot chay; luot chay thuoc dung BioSample: {sum(r.biosample in r.mau_cua_luot.split(';') for r in k1.itertuples())} -> {kq['FY1']}")
k2 = FY[FY.bo_gen.isin(khoi) & (FY.serovar_biosample != "")]
if len(k2) < 4:
    kq["FY2"] = "KHONG PHAI PHEP THU"
else:
    kq["FY2"] = "DAT" if all(chuan(r.serovar_biosample) == chuan(r.ghi_bvbrc) for r in k2.itertuples()) else "TRUOT"
print(f"  FY2: {len(k2)} ban ghi co serovar o BioSample; trung BV-BRC: {sum(chuan(r.serovar_biosample) == chuan(r.ghi_bvbrc) for r in k2.itertuples())} -> {kq['FY2']}")
a, b = FY.set_index("bo_gen").loc["590.12643"], FY.set_index("bo_gen").loc["590.12896"]
co = (a.sra not in ("nan", "") and b.sra not in ("nan", "")) or (a.biosample not in ("nan", "") and b.biosample not in ("nan", ""))
kq["FY3"] = "KHONG PHAI PHEP THU" if not co else ("DAT" if (a.sra == b.sra and a.sra != "nan") or (a.biosample == b.biosample and a.biosample != "nan") else "TRUOT")
print(f"  FY3: 590.12643 sra {a.sra} bs {a.biosample} | 590.12896 sra {b.sra} bs {b.biosample} -> {kq['FY3']}")

# ---------------- FZ
print("\nFZ:")
ref = {r: np.load(OUT / f"fz_kmer_{r}.npy") for r in ("NC_000913.3", "CP009072.1")}
asm = {g: np.load(OUT / f"fz_kmer_{g}.npy") for g in ("590.12643", "590.12896")}
cont = {}
for g, a_ in asm.items():
    for r, rf in ref.items():
        cont[(g, r)] = float(np.isin(rf, a_, assume_unique=True).mean())
        print(f"  {g} chua {cont[(g, r)]:.4f} k-mer cua {r}")
j = np.intersect1d(asm["590.12643"], asm["590.12896"], assume_unique=True).size / np.union1d(asm["590.12643"], asm["590.12896"]).size
print(f"  Jaccard k-mer giua hai ban lap rap: {j:.4f}")
kq["FZ1"] = "DAT" if all(max(cont[(g, r)] for r in ref) >= 0.40 for g in asm) else "TRUOT"
kq["FZ2"] = "DAT" if all(cont[(g, "CP009072.1")] >= 0.95 and cont[(g, "CP009072.1")] > cont[(g, "NC_000913.3")] for g in asm) else "TRUOT"
print(f"  FZ1 -> {kq['FZ1']} | FZ2 -> {kq['FZ2']}")

print("\nTONG KET:", kq)
pd.Series(kq).to_csv(OUT / "fw_fz_ket_qua.csv", header=["ket_qua"])
