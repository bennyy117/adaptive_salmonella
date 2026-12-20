"""Cham dot FG, FH, FJ (dem thu ba muoi bon): gene con trong doc tho khong.

  /c/Python313/python.exe code/gr1_era/part_fg_fh_fj.py > results/doc_tho_20261222/part_fg_fh_fj_console.txt

Moi dinh nghia chep tu results/doc_tho_20261222/PREREGISTRATION_FG_FH_FJ.md.
"""
import csv
import re
import sys
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "results/doc_tho_20261222"
sys.path.insert(0, str(ROOT / "code/gr1_catalog"))
import cat as K  # noqa: E402

K.utf8()
pd.set_option("display.width", 240)
CSDL = Path(r"C:\Users\naryl\AppData\Local\Temp\claude\s\620942994165\scratchpad\csdl_amr")
LOP_THUOC = {"AMP": "BETA-LACTAM", "AUG": "BETA-LACTAM", "AXO": "BETA-LACTAM", "FOX": "BETA-LACTAM",
             "CHL": "PHENICOL", "FIS": "SULFONAMIDE", "TET": "TETRACYCLINE"}
LOP = set(LOP_THUOC.values())
cat = pd.read_csv(CSDL / "ReferenceGeneCatalog.txt", sep="\t", dtype=str)
g = cat[(cat["type"] == "AMR") & (cat["class"].isin(LOP))]
sym2fam = {}
for _, r in g.iterrows():
    for sym in (r["allele"], r["gene_family"]):
        if isinstance(sym, str) and sym:
            sym2fam.setdefault(sym, r["gene_family"])


def ho_du_an(f):
    """Doi ten ho cua NCBI sang ten ho cua danh muc du an."""
    if f == "blaPSE":
        return "blaCARB"
    if f == "blaHER":
        return "blaHERA"
    for p in ("tet", "sul", "cat", "cmlA", "floR"):
        if f.startswith(p):
            return p
    return re.sub(r"-\d+$", "", f)


ds = pd.read_csv(OUT / "danh_sach_bo_gen.csv", dtype=str).fillna("")
tt = []
for p in OUT.glob("tom_tat_*.tsv"):
    for line in open(p, encoding="utf-8"):
        x = line.rstrip("\n").split("\t")
        if len(x) >= 8 and not x[3].startswith("LOI"):
            tt.append(dict(bo_gen=x[0], samn=x[1], run=x[2], doc_doc=int(x[3]), doc_dung=int(x[4]),
                           tong_base=int(x[5]), chuan=float(x[6]), giay=int(x[7])))
TT = pd.DataFrame(tt).drop_duplicates("bo_gen").set_index("bo_gen")
KQ = {}
for p in (OUT / "ket_qua").glob("*.csv"):
    KQ[p.stem] = pd.read_csv(p)
print(f"so bo gen co ket qua: {len(KQ)} tren {ds.bo_gen.nunique()}")
thieu = sorted(set(ds.bo_gen) - set(KQ))
if thieu:
    print("THIEU:", thieu)

# do phu chuan va loai bo gen kem
mds = {bg: int(df[df.ho.isin(["mdsA", "mdsB"])].doc_ung_ho.sum()) for bg, df in KQ.items()}
kem = sorted(bg for bg, n in mds.items() if n < 50)
print(f"bo gen co duoi 50 doc ung ho mdsA cong mdsB (bi loai): {kem if kem else 'khong'}")


def trang_thai(bg, lop):
    df = KQ[bg]
    q = df[(df.lop == lop)]
    co = q[(q.do_phu_tuong_doi >= 0.2) & (q.doc_ung_ho >= 10)]
    if len(co):
        b = co.sort_values("do_phu_tuong_doi", ascending=False).iloc[0]
        return "co mat", b.ho, float(b.do_phu_tuong_doi), int(b.doc_ung_ho)
    vet = q[(q.do_phu_tuong_doi >= 0.01) & (q.do_phu_tuong_doi < 0.2) & (q.doc_ung_ho >= 3)]
    if len(vet):
        b = vet.sort_values("do_phu_tuong_doi", ascending=False).iloc[0]
        return "vet", b.ho, float(b.do_phu_tuong_doi), int(b.doc_ung_ho)
    return "vang", "", 0.0, 0


rows = []
for _, r in ds.iterrows():
    if r.bo_gen not in KQ or r.bo_gen in kem:
        continue
    st, ho, dp, n = trang_thai(r.bo_gen, LOP_THUOC[r.thuoc])
    rows.append(dict(bo_gen=r.bo_gen, nhom=r.nhom, thuoc=r.thuoc, trang_thai=st, ho_tim_thay=ho,
                     do_phu=round(dp, 4), doc=n, ho_trong_luat=r.ho_trong_luat,
                     khong_allele=(r.tap_allele == "")))
O = pd.DataFrame(rows)
O.to_csv(OUT / "fg_moi_o.csv", index=False)
print("\n" + "=" * 30, "moi o, theo nhom")
for nh in ("bo_sot", "dung_khang", "sinh_doi_khong_khang"):
    q = O[O.nhom == nh]
    print(f"\n{nh}: {len(q)} o")
    print(q.trang_thai.value_counts().to_string())
print("\nchi tiet cac o bo sot:")
print(O[O.nhom == "bo_sot"].sort_values(["trang_thai", "thuoc"]).to_string(index=False))

# FG
bs = O[O.nhom == "bo_sot"]
ti_co = float((bs.trang_thai == "co mat").mean())
gf = ds[(ds.nhom == "bo_sot") & (ds.tap_allele == "")].bo_gen.unique()
gf_co = []
for bg in gf:
    if bg in KQ and bg not in kem:
        df = KQ[bg]
        q = df[(df.lop != "DOI_CHUNG") & (df.do_phu_tuong_doi >= 0.2) & (df.doc_ung_ho >= 10)]
        if len(q):
            gf_co.append((bg, "/".join(f"{a}:{b:.2f}" for a, b in zip(q.ho, q.do_phu_tuong_doi))))
co_mat = bs[bs.trang_thai == "co mat"]
fg3_ok = [ho_du_an(r.ho_tim_thay) in K.CN.FAM_DRUG[r.thuoc] for _, r in co_mat.iterrows()]
chuan = {bg: TT.loc[bg, "chuan"] / max(TT.loc[bg, "doc_dung"], 1) * 1e6 for bg in KQ if bg in TT.index}
nhom_bg = dict(zip(ds.bo_gen, ds.nhom))
m_bs = np.median([v for bg, v in chuan.items() if nhom_bg.get(bg) == "bo_sot"])
m_dc = np.median([v for bg, v in chuan.items() if nhom_bg.get(bg) != "bo_sot"])
print("\n" + "=" * 30, "FG")
print(f"ti le o bo sot co gene trong doc tho: {ti_co:.4f} ({int((bs.trang_thai == 'co mat').sum())}/{len(bs)})")
print(f"bo gen bo sot khong allele co gene bat ky trong doc tho: {len(gf_co)} tren {len(gf)}: {gf_co}")
print(f"o co mat ma ho tim thay nam trong danh muc du an: {sum(fg3_ok)} tren {len(fg3_ok)}")
print(f"do phu chuan (tren trieu doc): trung vi bo sot {m_bs:.4f}, doi chung {m_dc:.4f}, ti so {m_bs/m_dc:.3f}")

# FH
dk = O[O.nhom == "dung_khang"]
fh1 = []
for _, r in dk.iterrows():
    df = KQ[r.bo_gen]
    luat = set(r.ho_trong_luat.split("/")) - {""}
    q = df[df.ho.map(ho_du_an).isin(luat)]
    fh1.append(float(q.do_phu_tuong_doi.max()) if len(q) else 0.0)
am = O[O.nhom == "sinh_doi_khong_khang"]
fh3_min = min(mds.values())


def ho_lap_rap(tap):
    fams = set()
    for t in tap.split():
        f = sym2fam.get(t)
        if f:
            fams.add(f)
    return fams


def ho_doc(bg):
    df = KQ[bg]
    q = df[(df.lop != "DOI_CHUNG") & (df.do_phu_tuong_doi >= 0.2) & (df.doc_ung_ho >= 10)]
    return dict(zip(q.ho, q.do_phu_tuong_doi))


fh4_ok = []
for bg in dk.bo_gen.unique():
    tap = ds[ds.bo_gen == bg].tap_allele.iloc[0]
    a = ho_lap_rap(tap); b = set(ho_doc(bg))
    fh4_ok.append((bg, sorted(a - b)))
print("\n" + "=" * 30, "FH")
print(f"do phu lon nhat cua ho trong luat o 10 doi chung duong: {[round(x, 2) for x in fh1]}")
print(f"doi chung am co gene cua lop thuoc: {int((am.trang_thai == 'co mat').sum())} tren {len(am)}")
print(f"doc ung ho mdsA cong mdsB nho nhat tren 50 bo gen: {fh3_min}")
print(f"doi chung duong co ho lap rap ma doc tho khong thay: {[x for x in fh4_ok if x[1]]}")

# FJ
chi_doc, lap_khong_doc = [], []
for bg in KQ:
    if bg in kem:
        continue
    tap = ds[ds.bo_gen == bg].tap_allele.iloc[0]
    a = ho_lap_rap(tap); b = ho_doc(bg)
    for f, dp in b.items():
        if f not in a:
            chi_doc.append((bg, nhom_bg.get(bg), f, round(float(dp), 3), ho_du_an(f) in {ho_du_an(x) for x in a}))
    for f in a:
        if f not in b:
            lap_khong_doc.append((bg, nhom_bg.get(bg), f))
CD = pd.DataFrame(chi_doc, columns=["bo_gen", "nhom", "ho", "do_phu", "cung_ho_du_an_voi_mot_ho_lap_rap"])
CD.to_csv(OUT / "fj_chi_co_trong_doc.csv", index=False)
print("\n" + "=" * 30, "FJ")
print(f"cap chi co trong doc tho: {len(CD)}")
if len(CD):
    print(CD.to_string(index=False))
print(f"ho lap rap goi ma doc tho khong thay: {len(lap_khong_doc)} {lap_khong_doc[:10]}")
vet_bs = bs[bs.trang_thai == "vet"]

print("=" * 30, "cham du doan")
P = [("FG1", ti_co < 0.25, f"ti le o bo sot co gene {ti_co:.4f}, can duoi 0,25", 70),
     ("FG2", len(gf_co) <= 2, f"{len(gf_co)} bo gen khong allele co gene trong doc tho, can nhieu nhat 2", 65),
     ("FG3", (all(fg3_ok) if fg3_ok else None), f"{sum(fg3_ok)} tren {len(fg3_ok)} ho tim thay co trong danh muc", 60),
     ("FG4", abs(m_bs / m_dc - 1) <= 0.20, f"ti so do phu chuan bo sot tren doi chung {m_bs/m_dc:.3f}", 50),
     ("FH1", all(x >= 0.5 for x in fh1) and len(fh1) == 10, f"{sum(x >= 0.5 for x in fh1)} tren {len(fh1)} doi chung duong dat 0,5", 88),
     ("FH2", int((am.trang_thai == "co mat").sum()) == 0, f"{int((am.trang_thai == 'co mat').sum())} doi chung am co gene", 80),
     ("FH3", fh3_min >= 50, f"doc ung ho mds nho nhat {fh3_min}", 70),
     ("FH4", all(not x[1] for x in fh4_ok), f"{sum(1 for x in fh4_ok if x[1])} doi chung duong thieu ho lap rap trong doc tho", 60),
     ("FJ1", len(CD) < 5, f"{len(CD)} cap chi co trong doc tho, can duoi 5", 65),
     ("FJ2", len(lap_khong_doc) == 0, f"{len(lap_khong_doc)} ho lap rap khong thay trong doc tho", 60),
     ("FJ3", (bool((CD.do_phu < 1.0).all()) if len(CD) else None), "moi cap chi co trong doc tho co do phu duoi 1,0", 55),
     ("FJ4", len(vet_bs) >= 1, f"{len(vet_bs)} o bo sot mang vet", 40)]
for n, ok, vi, tin in P:
    kq = "KHONG PHAI PHEP THU" if ok is None else ("DAT" if ok else "TRUOT")
    print(f"{n} (tin {tin}): {kq} | {vi}")
