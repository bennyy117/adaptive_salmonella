"""Kiem lai doc lap dot AQ (08/12/2026): lo Anatum nam 2016 la thoi gian hay la mot nguon nop khac.

  /c/Python313/python.exe code/gr1_audit/recheck_aq.py > results/gr1_audit_20261208/recheck_aq_console.txt

Duong doc lap, mu voi ban chinh (khong mo part_aq.py, part_aq_console.txt, aq_*.csv):
  - KHONG nhap cat.py, common.py, cohort.py. Tu doc tep tho bang dtype=str, tu viet lai tung dinh nghia
    theo chu cua results/gr1_era_20261208/PREREGISTRATION_AQ.md.
  - Danh muc sua 08/12 ghi cung tu FAM_DRUG goc (chi nhap canon.py de doc FAM_DRUG): bo blaHERA khoi AXO,
    bo gyrA khoi CIP, bo aph khoi GEN, them ant vao GEN. Khong suy bang K.audit.
  - Dot AQ chi dung cohort ngoai. Khong dinh nghia nao cham toi cohort noi bo, nen cac tep noi bo
    (source_samples.csv, SAMN2GCA.txt, accessory_original.npz, folds.csv) khong duoc nap o day.
Cho nao de bai mo ho thi lay cach doc sat chu nhat lam phep chinh; cac cach doc khac chi in SAU moi con so
chot truoc, duoi bang HAU NGHIEM. Khong mo hinh nao duoc khop trong tep nay (khong can n_jobs).
"""
import sys

sys.stdout.reconfigure(encoding="utf-8")
sys.dont_write_bytecode = True   # khong de lai __pycache__ khi nhap canon.py
from collections import Counter  # noqa: E402
from pathlib import Path  # noqa: E402

import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

pd.set_option("display.width", 250)
pd.set_option("display.max_columns", 80)
pd.set_option("display.max_rows", 500)
pd.set_option("display.max_colwidth", 140)

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "results/gr1_audit_20261208"
OUT.mkdir(parents=True, exist_ok=True)
F_UNI = ROOT / "results/gr1_reannot_20261120/unified_family_amr.csv"
F_LAB = ROOT / "results/gr1_residual_20261206/external_labels_lab_plus_mic_clsi.csv"
F_SRC = ROOT / "results/gr1_residual_20261206/external_labels_lab_plus_mic_clsi_source.csv"
F_META = ROOT / "results/seqgraph_data/external_meta.csv"
F_RAW = ROOT / "results/gr1_evidence_20261129/external_amr_raw.csv"
F_AG = ROOT / "results/gr1_era_20261208/ag_serovars.csv"   # dau ra cua dot AG, chi de doi chieu ten serovar

sys.path.insert(0, str(ROOT / "code/seqgraph_pipeline"))
import canon  # noqa: E402  (chi de doc FAM_DRUG)

KQ = []          # (ma, 'dat' | 'truot' | 'khong danh gia duoc', mo ta)
CANH_BAO = []    # cho mo ho gap phai trong luc chay


def pct(k, n):
    return f"{k}/{n} = {100 * k / n:.2f}%" if n else f"{k}/0 (khong co mau so)"


def tu(k, n, p):          # 'tu p phan tram' : k/n >= p%
    return n > 0 and k * 100 >= p * n


def duoi(k, n, p):        # 'duoi p phan tram' : k/n < p%
    return n > 0 and k * 100 < p * n


def khong_qua(k, n, p):   # 'khong qua p phan tram' : k/n <= p%
    return n > 0 and k * 100 <= p * n


def chot(ma, dat, mo_ta):
    nhan = "dat" if dat is True else "truot" if dat is False else "khong danh gia duoc"
    KQ.append((ma, nhan, mo_ta))
    print(f">>> {ma}: {mo_ta} -> {nhan.upper()}")


def dong_nhat(counter, bo=("nhieu",)):
    """Gia tri dong nhat (bo qua cac gia tri trong `bo`). Tra (gia tri, so dem, co hoa hay khong)."""
    items = sorted(((c, s) for s, c in counter.items() if not (isinstance(s, str) and s in bo)),
                   key=lambda t: (-t[0], str(t[1])))
    if not items:
        return None, 0, False
    hoa = len(items) > 1 and items[0][0] == items[1][0]
    return items[0][1], items[0][0], hoa


def fmt_sig(s):
    if s is None:
        return "(khong co ban ghi lab tetracycline)"
    if isinstance(s, str):
        return s
    return " / ".join(x if x != "" else "(trong)" for x in s)


# ====================================================================================================
print("=" * 100)
print("0. KIEM TRA DAU VAO (moi khoa doc bang chuoi, o trong giu la chuoi rong)")
uni = pd.read_csv(F_UNI, dtype=str, keep_default_na=False)
HO = [c for c in uni.columns if c not in ("cohort", "key")]
print(f"unified_family_amr.csv: {uni.shape} | cohort {uni.cohort.value_counts().to_dict()} | so cot ho {len(HO)}")
assert len(HO) == 30, "ma tran ho phai co 30 cot"
ext = uni[uni.cohort == "external"]
assert ext.key.is_unique, "khoa ngoai trung"
vals = sorted(set(ext[HO].to_numpy().ravel().tolist()))
print(f"  gia tri trong ma tran ho ngoai: {vals} | khoa ngoai duy nhat: {ext.key.is_unique} | "
      f"kieu khoa: {type(ext.key.iloc[0]).__name__}")
assert set(vals) <= {"0", "1"}
Xe = ext.set_index("key")[HO] == "1"          # bool, chi so la chuoi

lab = pd.read_csv(F_LAB, dtype=str, keep_default_na=False)
lab = lab.set_index(lab.columns[0])
srcl = pd.read_csv(F_SRC, dtype=str, keep_default_na=False)
srcl = srcl.set_index(srcl.columns[0])
meta = pd.read_csv(F_META, dtype=str, keep_default_na=False)
meta = meta.set_index(meta.columns[0])
assert lab.index.is_unique and srcl.index.is_unique and meta.index.is_unique
print(f"nhan {lab.shape} | nguon nhan {srcl.shape} | meta {meta.shape} | cot meta {list(meta.columns)}")
print(f"  khoa nhan == khoa nguon nhan (ca thu tu): {list(lab.index) == list(srcl.index)} | "
      f"khoa nhan == khoa meta (ca thu tu): {list(lab.index) == list(meta.index)}")
print(f"  gia tri nhan TET: {lab.TET.value_counts().to_dict()} | nguon nhan TET: {srcl.TET.value_counts().to_dict()}")
assert set(lab.TET.unique()) <= {"", "0.0", "1.0"}
assert set(srcl.TET.unique()) <= {"", "MIC", "kieu_hinh"}
print(f"  o TET co nhan <=> co nguon: {bool(((lab.TET != '') == (srcl.TET != '')).all())}")
fl = pd.Series(meta.index.astype(float), index=meta.index)
va = fl[fl.duplicated(keep=False)]
print(f"  bay khoa: neu doc khoa thanh so thuc thi {int(fl.duplicated().sum())} cap sap vao nhau "
      f"({len(va)} khoa, serovar {meta.serovar.reindex(va.index).value_counts().to_dict()}); o day giu chuoi")

sl, sm = set(lab.index), set(meta.index)
IDX = [k for k in Xe.index if k in sl and k in sm]      # tap cua K.load_external, thu tu ma tran ho
print(f"tap cua K.load_external (ma tran ho giao nhan giao meta): {len(IDX)} bo gen | "
      f"serovar {Counter(meta.serovar.reindex(IDX)).most_common()}")
assert len(set(IDX)) == len(IDX)
bad_year = [v for v in meta.year.unique() if v != "" and not v.isdigit()]
assert not bad_year, bad_year
NAM = {k: (int(meta.at[k, "year"]) if meta.at[k, "year"] != "" else None) for k in IDX}
SV = {k: meta.at[k, "serovar"] for k in IDX}
GEO = {k: meta.at[k, "geo"] for k in IDX}
MLST = {k: meta.at[k, "mlst"] for k in IDX}
n_co_nam = sum(v is not None for v in NAM.values())
print(f"  co nam: {n_co_nam} tren {len(IDX)} (dot AG ghi 2.463 tren 2.518: {n_co_nam == 2463 and len(IDX) == 2518}) | "
      f"nam tu {min(v for v in NAM.values() if v is not None)} toi {max(v for v in NAM.values() if v is not None)}")

GOC = {d: list(v) for d, v in canon.FAM_DRUG.items()}
SUA = {d: list(v) for d, v in GOC.items()}
SUA["AXO"].remove("blaHERA")
SUA["CIP"].remove("gyrA")
SUA["GEN"].remove("aph")
SUA["GEN"].append("ant")
print("danh muc sua 08/12 (ghi cung tu FAM_DRUG goc):")
for d in GOC:
    if GOC[d] != SUA[d]:
        print(f"  {d}: goc {GOC[d]} -> sua {SUA[d]}")
print(f"  TET: goc {GOC['TET']} -> sua {SUA['TET']} (khong doi) | 'tet' co trong 30 cot: {'tet' in HO}")
assert SUA["TET"] == ["tet"] and "tet" in HO

raw = pd.read_csv(F_RAW, dtype=str, keep_default_na=False)
print(f"external_amr_raw.csv: {raw.shape} | so khoa (chuoi) {raw.genome_id.nunique()} | "
      f"so khoa neu doc so thuc {raw.genome_id.astype(float).nunique()} | "
      f"khoa cua tap 2.518 co ban ghi: {len(set(IDX) & set(raw.genome_id))}")
print(f"  evidence: {raw.evidence.value_counts().to_dict()}")
print("doi chieu cac so 'da biet truoc khi chay' trong ban chot truoc:")
geo_all = meta.geo[meta.geo != ""].value_counts().to_dict()
GEO_BIET = {"North America": 734, "Oceania": 265, "Europe": 32, "Asia": 11}
khop_geo = int((meta.geo != "").sum()) == 1042 and len(meta) == 2675 and geo_all == GEO_BIET
print(f"  geo co gia tri {int((meta.geo != '').sum())} tren {len(meta)}: {geo_all} | khop 1.042 tren 2.675, "
      f"734/265/32/11: {khop_geo}")
m_all = raw.laboratory_typing_method.value_counts().to_dict()
v_all = raw.vendor.value_counts().to_dict()
s_all = raw.source[raw.source != ""].value_counts().to_dict()
print(f"  phuong phap: {m_all} | khop 30.889/3.445/2.482: "
      f"{(m_all.get('Broth dilution'), m_all.get('Agar dilution'), m_all.get('Disk diffusion')) == (30889, 3445, 2482)}")
print(f"  hang: {v_all} | khop 23.602/7.089/1.786: "
      f"{(v_all.get('Thermo Fisher Scientific'), v_all.get('Trek Diagnostic Systems'), v_all.get('Bio-Rad')) == (23602, 7089, 1786)}")
print(f"  source: {s_all} | khop hai ma 6.255 va 155: {sorted(s_all.values(), reverse=True) == [6255, 155]}")
print(f"  testing_standard: {raw.testing_standard.value_counts().to_dict()}")
print(f"  testing_standard_year: {raw.testing_standard_year.value_counts().to_dict()}")

# ====================================================================================================
print("\n" + "=" * 100)
print("1. ANATUM, LO MUON L (nam == 2016), NHOM SOM E (nam <= 2015)")
AN = [k for k in IDX if SV[k] == "Anatum"]
L = [k for k in AN if NAM[k] == 2016]
E = [k for k in AN if NAM[k] is not None and NAM[k] <= 2015]
SAU = [k for k in AN if NAM[k] is not None and NAM[k] >= 2017]
THIEU = [k for k in AN if NAM[k] is None]
assert len(L) + len(E) + len(SAU) + len(THIEU) == len(AN)
print(f"Anatum trong tap 2.518: {len(AN)} bo gen (trong meta day du co {int((meta.serovar == 'Anatum').sum())})")
_idx_set = set(IDX)
for k in meta.index[(meta.serovar == "Anatum") & ~meta.index.isin(_idx_set)]:
    print(f"  Anatum nam ngoai tap 2.518: {k} | nam '{meta.at[k, 'year']}' | geo '{meta.at[k, 'geo']}' | "
          f"co trong ma tran ho: {k in Xe.index} | co trong bang nhan: {k in sl} -> khong thuoc L, khong thuoc E")
print(f"  L (2016): {len(L)} | E (<= 2015): {len(E)} | de ngoai: tu 2017 {len(SAU)} "
      f"(nam {sorted(Counter(NAM[k] for k in SAU).items())}), thieu nam {len(THIEU)}")
print(f"  phan bo nam cua Anatum: {sorted(Counter(NAM[k] for k in AN if NAM[k] is not None).items())}")

YT = {k: (1 if lab.at[k, "TET"] == "1.0" else 0 if lab.at[k, "TET"] == "0.0" else None) for k in IDX}
RT = {k: bool(Xe.at[k, "tet"]) for k in IDX}             # luat cho TET: danh muc sua, TET = ['tet']
NHO = {k: int(v) for k, v in Xe.loc[IDX].sum(axis=1).items()}   # so ho gene (tren 30) cua tung bo gen
assert list(NHO) == IDX

# doi chieu voi dot AG (trung vi nam cua chinh serovar, nua som <= trung vi, nua muon > trung vi)
an_nam = [k for k in AN if NAM[k] is not None]
med = float(np.median([NAM[k] for k in an_nam]))
som = [k for k in an_nam if NAM[k] <= med]
muon = [k for k in an_nam if NAM[k] > med]
print(f"doi chieu dot AG: trung vi nam {med:.0f}, nua som {len(som)}, nua muon {len(muon)} "
      f"(da biet: 2015, 215, 132: {(med, len(som), len(muon)) == (2015.0, 215, 132)}) | "
      f"nua muon co {sum(NAM[k] == 2016 for k in muon)} bo gen nam 2016")
for ten, ks in (("nua som", som), ("nua muon", muon)):
    c = [k for k in ks if YT[k] is not None]
    r = sum(YT[k] for k in c)
    fn = sum(1 for k in c if YT[k] == 1 and not RT[k])
    print(f"  {ten}: o TET co nhan {len(c)}, khang {pct(r, len(c))}, luat bo sot {fn} tren {r}")

# ====================================================================================================
print("\n" + "=" * 100)
print("2. BAN GHI LAB CUA TETRACYCLINE VA CHU KY NGUON")
SIG_COLS = ["laboratory_typing_method", "vendor", "testing_standard", "testing_standard_year"]
tet_all = raw[raw.antibiotic == "tetracycline"]
la = raw.antibiotic.str.strip().str.lower()
print(f"ban ghi antibiotic == 'tetracycline': {len(tet_all)} | viet khac (hoa thuong, khoang trang) ma van la "
      f"tetracycline: {int(((la == 'tetracycline') & (raw.antibiotic != 'tetracycline')).sum())}")
print(f"  evidence cua cac ban ghi tetracycline: {tet_all.evidence.value_counts().to_dict()}")
tet_lab = tet_all[tet_all.evidence == "Laboratory Method"]
BY = {gid: g for gid, g in tet_lab.groupby("genome_id", sort=False)}   # moi serovar, dung lai cho AQ7
SIG, NGUON, NREC = {}, {}, {}
for k in IDX:
    g = BY.get(k)
    if g is None:
        SIG[k], NGUON[k], NREC[k] = None, None, 0
        continue
    ts = set(map(tuple, g[SIG_COLS].to_numpy().tolist()))
    SIG[k] = next(iter(ts)) if len(ts) == 1 else "nhieu"
    ss = set(g["source"].tolist())
    NGUON[k] = (next(iter(ss)) if next(iter(ss)) != "" else "(trong)") if len(ss) == 1 else "nhieu"
    NREC[k] = len(g)
an_set = set(AN)
rt_an = tet_lab[tet_lab.genome_id.isin(an_set)]
print(f"ban ghi lab tetracycline cua Anatum: {len(rt_an)} dong tren {rt_an.genome_id.nunique()} bo gen "
      f"(Anatum co {len(AN)} bo gen)")
print(f"  so ban ghi moi bo gen Anatum: {sorted(Counter(NREC[k] for k in AN).items())}")
print(f"  ban ghi tetracycline cua Anatum co evidence trong (khong tinh la ban ghi lab): "
      f"{int(((tet_all.genome_id.isin(an_set)) & (tet_all.evidence == '')).sum())}")
for ten, ks in (("L", L), ("E", E), ("tu 2017", SAU), ("thieu nam", THIEU)):
    print(f"  {ten}: {len(ks)} bo gen, co ban ghi lab tetracycline {sum(SIG[k] is not None for k in ks)}, "
          f"chu ky 'nhieu' {sum(SIG[k] == 'nhieu' for k in ks)}")


def bang_chu_ky(ks, ten):
    c = Counter(SIG[k] for k in ks if SIG[k] is not None)
    n_rec = sum(c.values())
    rows = []
    for s, n in sorted(c.items(), key=lambda t: (-t[1], str(t[0]))):
        sc = Counter(NGUON[k] for k in ks if SIG[k] is not None and SIG[k] == s)
        rows.append(dict(chu_ky=fmt_sig(s), n=n, trong_so_co_ban_ghi=f"{100 * n / n_rec:.2f}%",
                         trong_ca_nhom=f"{100 * n / len(ks):.2f}%", cot_source=dict(sc.most_common())))
    print(f"\nchu ky nguon cua {ten}: {len(ks)} bo gen, {n_rec} co ban ghi lab tetracycline "
          f"(chu ky = phuong phap / hang / chuan / nam cua chuan)")
    print(pd.DataFrame(rows).to_string(index=False) if rows else "  (khong co ban ghi nao)")
    return c


cL = bang_chu_ky(L, "L (Anatum 2016)")
cE = bang_chu_ky(E, "E (Anatum <= 2015)")

# ====================================================================================================
print("\n" + "=" * 100)
print("3. CAC DU DOAN CHOT TRUOC")

# ---------------------------------------------------------------- AQ1
print("\n--- AQ1 (phep chinh): lo muon la mot nguon nop")
L_rec = [k for k in L if SIG[k] is not None]
E_rec = [k for k in E if SIG[k] is not None]
top, n_top, hoa = dong_nhat(cL)
if hoa:
    CANH_BAO.append("AQ1/AQ2: hai chu ky dong hang dau trong L, lay chu ky dung truoc theo thu tu chu")
n_nhieu_L = cL.get("nhieu", 0)
if n_nhieu_L > n_top:
    CANH_BAO.append("AQ1: 'nhieu' dong hon moi chu ky that trong L")
n_top_E = sum(1 for k in E if SIG[k] is not None and SIG[k] == top)
print(f"L co ban ghi lab tetracycline: {len(L_rec)} tren {len(L)} | chu ky dong nhat cua L: [{fmt_sig(top)}] "
      f"| hoa hang dau: {hoa} | 'nhieu' trong L: {n_nhieu_L}")
print(f"  ve 1: chu ky ay trong L (mau so = L co ban ghi lab tetracycline): {pct(n_top, len(L_rec))} "
      f"-> tu 80%: {tu(n_top, len(L_rec), 80)}")
print(f"  ve 2: chu ky ay trong E (mau so = moi bo gen cua E, doc sat chu): {pct(n_top_E, len(E))} "
      f"-> duoi 20%: {duoi(n_top_E, len(E), 20)}")
aq1 = None if (len(L_rec) == 0 or top is None) else bool(tu(n_top, len(L_rec), 80) and duoi(n_top_E, len(E), 20))
chot("AQ1", aq1, f"chu ky dong nhat cua L [{fmt_sig(top)}] chiem {pct(n_top, len(L_rec))} cua L (can tu 80%) "
                 f"va {pct(n_top_E, len(E))} cua E (can duoi 20%)")

# ---------------------------------------------------------------- AQ2
print("\n--- AQ2: chu ky dong nhat cua L co phuong phap la Agar dilution")
pp = top[0] if isinstance(top, tuple) else None
aq2 = None if top is None else bool(pp == "Agar dilution")
chot("AQ2", aq2, f"phuong phap cua chu ky dong nhat cua L la '{pp if pp != '' else '(trong)'}' (can 'Agar dilution')")

# ---------------------------------------------------------------- AQ3
print("\n--- AQ3: geo cua L")
L_geo = [k for k in L if GEO[k] != ""]
E_geo = [k for k in E if GEO[k] != ""]
cgL = Counter(GEO[k] for k in L_geo)
cgE = Counter(GEO[k] for k in E_geo)
print(f"L co geo: {len(L_geo)} tren {len(L)} -> {dict(cgL.most_common())} | "
      f"E co geo: {len(E_geo)} tren {len(E)} -> {dict(cgE.most_common())}")
gL, n_gL, hoa_gL = dong_nhat(cgL, bo=())
gE, n_gE, hoa_gE = dong_nhat(cgE, bo=())
if len(L_geo) < 30:
    aq3 = None
    mo = f"L chi co {len(L_geo)} bo gen co geo (cong kiem: tu 30)"
else:
    ve1 = tu(n_gL, len(L_geo), 80)
    if not ve1:
        aq3 = False
    elif gE is None:
        aq3 = None
        CANH_BAO.append("AQ3: E khong co bo gen nao co geo, ve 'khac gia tri dong nhat cua E' khong co gi de so")
    else:
        if hoa_gE:
            CANH_BAO.append("AQ3: hai gia tri geo dong hang dau trong E")
        aq3 = bool(gL != gE)
    mo = (f"L co geo {len(L_geo)} (tu 30: co) | gia tri dong nhat cua L '{gL}' {pct(n_gL, len(L_geo))} (can tu 80%) | "
          f"gia tri dong nhat cua E '{gE}' {pct(n_gE, len(E_geo))} (can khac gia tri cua L)")
chot("AQ3", aq3, mo)

# ---------------------------------------------------------------- AQ4
print("\n--- AQ4: kieu MLST dong nhat cua L trung kieu dong nhat cua E (gia tri cot mlst, doc nguyen van)")
L_ml = [k for k in L if MLST[k] != ""]
E_ml = [k for k in E if MLST[k] != ""]
cmL = Counter(MLST[k] for k in L_ml)
cmE = Counter(MLST[k] for k in E_ml)
print(f"L co mlst: {len(L_ml)} tren {len(L)} -> {dict(cmL.most_common(8))}")
print(f"E co mlst: {len(E_ml)} tren {len(E)} -> {dict(cmE.most_common(8))}")
mL, n_mL, hoa_mL = dong_nhat(cmL, bo=())
mE, n_mE, hoa_mE = dong_nhat(cmE, bo=())
if hoa_mL or hoa_mE:
    CANH_BAO.append("AQ4: co hoa hang dau trong kieu MLST")
dang = sorted(set(v.rsplit(".", 1)[0] if "." in v else "(chi co so)" for v in list(cmL) + list(cmE)))
print(f"  cac dang ghi cua cot mlst trong L va E: {dang}")
if len(dang) > 1:
    CANH_BAO.append("AQ4: cot mlst cua Anatum co nhieu dang ghi; phep chinh so chuoi nguyen van, "
                    "ban doi ve so ST in o HAU NGHIEM")
aq4 = None if (mL is None or mE is None) else bool(mL == mE)
chot("AQ4", aq4, f"kieu dong nhat cua L '{mL}' ({pct(n_mL, len(L_ml))}) | cua E '{mE}' ({pct(n_mE, len(E_ml))}) "
                 f"(can trung nhau)")

# ---------------------------------------------------------------- AQ5
print("\n--- AQ5: L ngheo gene AMR toan dien (mang 0 tren 30 ho)")
z_L = sum(1 for k in L if NHO[k] == 0)
z_E = sum(1 for k in E if NHO[k] == 0)
print(f"so ho moi bo gen, L: {sorted(Counter(NHO[k] for k in L).items())}")
print(f"so ho moi bo gen, E: {sorted(Counter(NHO[k] for k in E).items())}")
aq5 = bool(tu(z_L, len(L), 80) and khong_qua(z_E, len(E), 35))
chot("AQ5", aq5, f"mang 0 ho: L {pct(z_L, len(L))} (can tu 80%) | E {pct(z_E, len(E))} (can khong qua 35%)")

# ---------------------------------------------------------------- AQ6
print("\n--- AQ6: tren L, luat va nhan trung nhau o tetracycline")
cl = [k for k in L if YT[k] is not None]
tp = sum(1 for k in cl if YT[k] == 1 and RT[k])
fn = sum(1 for k in cl if YT[k] == 1 and not RT[k])
fp = sum(1 for k in cl if YT[k] == 0 and RT[k])
tn = sum(1 for k in cl if YT[k] == 0 and not RT[k])
assert tp + fn + fp + tn == len(cl)
print(f"o TET cua L co nhan: {len(cl)} tren {len(L)} | khang {tp + fn}, nhay {fp + tn} | "
      f"luat goi khang {tp + fp} | TP {tp}, FN {fn}, FP {fp}, TN {tn}")
print(f"  nguon nhan cua cac o ay: {dict(Counter(srcl.at[k, 'TET'] for k in cl).most_common())}")
aq6 = None if len(cl) == 0 else bool(tu(tp + tn, len(cl), 98))
chot("AQ6", aq6, f"luat trung nhan o {pct(tp + tn, len(cl))} so o TET cua L (can tu 98%)")

# ---------------------------------------------------------------- AQ7
print("\n--- AQ7: sau serovar con lai cua dot AG, co nam don le nao chiem tu 30% va mang chu ky rieng khong")
# tai tao phep chon serovar cua dot AG: co nam, tu 160 bo gen, moi nua (<= trung vi, > trung vi) tu 80
ag = []
for sv in sorted(set(SV.values())):
    ks = [k for k in IDX if SV[k] == sv and NAM[k] is not None]
    if len(ks) < 160:
        continue
    md = float(np.median([NAM[k] for k in ks]))
    a = sum(1 for k in ks if NAM[k] <= md)
    b = sum(1 for k in ks if NAM[k] > md)
    if min(a, b) >= 80:
        ag.append((sv, md, a, b))
print(f"tai tao phep chon cua dot AG: {len(ag)} serovar: {ag}")
ag_file = pd.read_csv(F_AG)
khop_ag = [(r.serovar, float(r.moc), int(r.n_som), int(r.n_muon)) for r in ag_file.itertuples()] == ag
print(f"  khop voi ag_serovars.csv cua dot AG: {khop_ag}")
SAU_SV = [t[0] for t in ag if t[0] != "Anatum"]
assert len(SAU_SV) == 6, SAU_SV
print(f"  sau serovar con lai: {SAU_SV}")


def xet_nam(ks_sv, y):
    """Phep AQ7 doc sat chu cho mot (serovar, nam): mau so la MOI bo gen cua nam ay / cua cac nam khac."""
    yk = [k for k in ks_sv if NAM[k] == y]
    ok = [k for k in ks_sv if NAM[k] is not None and NAM[k] != y]
    c = Counter(SIG[k] for k in yk if SIG[k] is not None)
    t, n_t, h = dong_nhat(c)
    n_o = sum(1 for k in ok if SIG[k] is not None and SIG[k] == t) if t is not None else 0
    return dict(nam=y, n_nam=len(yk), n_co_ban_ghi=sum(c.values()), n_nhieu=c.get("nhieu", 0), chu_ky=t,
                n_chu_ky=n_t, hoa=h, n_khac=len(ok), n_khac_co_ban_ghi=sum(1 for k in ok if SIG[k] is not None),
                n_chu_ky_khac=n_o)


aq7_rows, co_rieng = [], []
for sv in SAU_SV:
    ks = [k for k in IDX if SV[k] == sv]
    cy = Counter(NAM[k] for k in ks if NAM[k] is not None)
    xep = sorted(cy.items(), key=lambda t: (-t[1], t[0]))
    print(f"\n  {sv}: {len(ks)} bo gen (co nam {sum(cy.values())}) | ba nam dong nhat: "
          + ", ".join(f"{y}: {pct(n, len(ks))}" for y, n in xep[:3]))
    ung = [(y, n) for y, n in xep if tu(n, len(ks), 30)]
    if not ung:
        print("    khong nam nao chiem tu 30% so bo gen cua serovar -> khong co ung vien")
    for y, n in xep:
        r = xet_nam(ks, y)
        r.update(serovar=sv, n_serovar=len(ks), tu_30=bool(tu(n, len(ks), 30)))
        r["rieng"] = bool(r["tu_30"] and r["chu_ky"] is not None and tu(r["n_chu_ky"], r["n_nam"], 80)
                          and duoi(r["n_chu_ky_khac"], r["n_khac"], 20))
        aq7_rows.append(r)
        if r["tu_30"]:
            print(f"    ung vien nam {y}: {pct(n, len(ks))} so bo gen | co ban ghi lab tetracycline {r['n_co_ban_ghi']} | "
                  f"chu ky dong nhat [{fmt_sig(r['chu_ky'])}]")
            print(f"      trong nam ay: {pct(r['n_chu_ky'], r['n_nam'])} (can tu 80%) | o cac nam khac: "
                  f"{pct(r['n_chu_ky_khac'], r['n_khac'])} (can duoi 20%) -> chu ky rieng: {r['rieng']}")
            if r["hoa"]:
                CANH_BAO.append(f"AQ7: {sv} {y} co hoa hang dau giua hai chu ky")
        if r["rieng"]:
            co_rieng.append((sv, y))
n_ung = sum(1 for r in aq7_rows if r["tu_30"])
aq7 = bool(len(co_rieng) == 0)
chot("AQ7", aq7, f"so (serovar, nam) chiem tu 30%: {n_ung} | trong do mang chu ky rieng: {len(co_rieng)} {co_rieng} "
                 f"(can 0 serovar)")

# ---------------------------------------------------------------- bang diem
print("\n" + "=" * 100)
print("4. BANG DIEM (cham sat chu)")
for ma, nhan, mo in KQ:
    print(f"  {ma}: {nhan.upper():22s} | {mo}")
print("cho mo ho gap phai trong luc chay:")
for c in CANH_BAO:
    print(f"  - {c}")
if not CANH_BAO:
    print("  (khong co)")
print("luat doc ket qua da chot: AQ1 dat -> goi lai muc phat 0,2109 la 'khac nguon nop'; "
      "AQ1 truot va AQ4 dat -> van la dich theo thoi gian; AQ6 truot -> nhan cua lo ay co van de")
d = {ma: nhan for ma, nhan, _ in KQ}
print(f"  o day: AQ1 {d['AQ1']}, AQ4 {d['AQ4']}, AQ6 {d['AQ6']}")

# tep ket qua cua duong kiem lai
tab = pd.DataFrame([dict(genome_id=k, nam=NAM[k] if NAM[k] is not None else "", nhom=("L" if NAM[k] == 2016 else "E" if (NAM[k] is not None and NAM[k] <= 2015)
                                                         else "tu_2017" if NAM[k] is not None else "thieu_nam"),
                         n_ban_ghi_tet_lab=NREC[k], chu_ky=fmt_sig(SIG[k]) if SIG[k] is not None else "",
                         source=NGUON[k] if NGUON[k] is not None else "", geo=GEO[k], mlst=MLST[k], so_ho=NHO[k],
                         co_tet=int(RT[k]), nhan_TET="" if YT[k] is None else YT[k], nguon_nhan_TET=srcl.at[k, "TET"])
                    for k in AN])
tab.to_csv(OUT / "recheck_aq_anatum.csv", index=False)
t7 = pd.DataFrame(aq7_rows)
t7["chu_ky"] = [fmt_sig(s) if isinstance(s, (tuple, str)) else "" for s in t7["chu_ky"].tolist()]
t7[["serovar", "n_serovar", "nam", "n_nam", "tu_30", "n_co_ban_ghi", "n_nhieu", "chu_ky", "n_chu_ky", "hoa", "n_khac",
    "n_khac_co_ban_ghi", "n_chu_ky_khac", "rieng"]].to_csv(OUT / "recheck_aq_aq7_nam.csv", index=False)
print(f"da ghi: {OUT / 'recheck_aq_anatum.csv'} ({len(tab)} dong), {OUT / 'recheck_aq_aq7_nam.csv'} ({len(t7)} dong)")

# ====================================================================================================
print("\n" + "#" * 100)
print("HAU NGHIEM (post hoc): moi thu tu day tro xuong KHONG chot truoc, khong doi phan cham diem o tren")
print("#" * 100)

# ---------------------------------------------------------------- H1
print("\nH1. AQ1 duoi cac cach doc khac")
print(f"  (a) mau so cua E = E co ban ghi lab tetracycline: {pct(n_top_E, len(E_rec))} -> duoi 20%: "
      f"{duoi(n_top_E, len(E_rec), 20)} | AQ1 theo cach doc nay: "
      f"{'dat' if tu(n_top, len(L_rec), 80) and duoi(n_top_E, len(E_rec), 20) else 'truot'}")
print(f"  (b) mau so cua L = moi bo gen cua L: {pct(n_top, len(L))} -> tu 80%: {tu(n_top, len(L), 80)}")


def sig_kieu(k, kieu):
    """kieu 'khac_dong': 'nhieu' neu co tu hai ban ghi khong giong het nhau o MOI cot; 'tu_hai': 'nhieu' neu co tu hai ban ghi."""
    g = BY.get(k)
    if g is None:
        return None
    if kieu == "tu_hai":
        if len(g) > 1:
            return "nhieu"
    elif kieu == "khac_dong":
        if len(g.drop_duplicates()) > 1:
            return "nhieu"
    ts = set(map(tuple, g[SIG_COLS].to_numpy().tolist()))
    return next(iter(ts)) if len(ts) == 1 else "nhieu"


for kieu, ten in (("khac_dong", "'nhieu' = co tu hai ban ghi khac nhau o bat ky cot nao"),
                  ("tu_hai", "'nhieu' = co tu hai ban ghi")):
    sL = {k: sig_kieu(k, kieu) for k in L}
    sE = {k: sig_kieu(k, kieu) for k in E}
    c = Counter(v for v in sL.values() if v is not None)
    t, n_t, _ = dong_nhat(c)
    n_e = sum(1 for k in E if sE[k] is not None and sE[k] == t)
    n_lr = sum(c.values())
    ok = tu(n_t, n_lr, 80) and duoi(n_e, len(E), 20)
    print(f"  (c) {ten}: L 'nhieu' {c.get('nhieu', 0)} | dong nhat [{fmt_sig(t)}] {pct(n_t, n_lr)} cua L, "
          f"{pct(n_e, len(E))} cua E -> {'dat' if ok else 'truot'}")
print(f"  (d) bo gen co tu hai ban ghi lab tetracycline: L {sum(NREC[k] > 1 for k in L)}, E {sum(NREC[k] > 1 for k in E)}")
print("  (e) tung cot cua chu ky, gia tri dong nhat cua L va ti le cua gia tri ay o L va o E (mau so = co ban ghi):")
for j, col in enumerate(SIG_COLS):
    vL = Counter(SIG[k][j] if isinstance(SIG[k], tuple) else "nhieu" for k in L_rec)
    vE = Counter(SIG[k][j] if isinstance(SIG[k], tuple) else "nhieu" for k in E_rec)
    v, n_v, _ = dong_nhat(vL)
    print(f"      {col}: L '{v if v != '' else '(trong)'}' {pct(n_v, len(L_rec))} | E cung gia tri "
          f"{pct(vE.get(v, 0), len(E_rec))} | E: {dict((a if a != '' else '(trong)', b) for a, b in vE.most_common(5))}")

# ---------------------------------------------------------------- H2
print("\nH2. AQ4 khi doi cot mlst ve so ST (phan sau dau cham cuoi)")


def st(v):
    return v.rsplit(".", 1)[1] if "." in v else v


sL = Counter(st(MLST[k]) for k in L_ml)
sE = Counter(st(MLST[k]) for k in E_ml)
a, n_a, h_a = dong_nhat(sL, bo=())
b, n_b, h_b = dong_nhat(sE, bo=())
print(f"  L: {dict(sL.most_common(8))}")
print(f"  E: {dict(sE.most_common(8))}")
print(f"  ST dong nhat cua L: {a} ({pct(n_a, len(L_ml))}) | cua E: {b} ({pct(n_b, len(E_ml))}) | trung: {a == b} "
      f"| hoa: {h_a or h_b}")
print(f"  ST dong nhat cua L chiem bao nhieu o E: {pct(sE.get(a, 0), len(E_ml))} | "
      f"ST dong nhat cua E chiem bao nhieu o L: {pct(sL.get(b, 0), len(L_ml))}")
print(f"  dang ghi cua cot mlst theo nhom: L {dict(Counter(MLST[k].rsplit('.', 1)[0] if '.' in MLST[k] else '(chi co so)' for k in L_ml))} "
      f"| E {dict(Counter(MLST[k].rsplit('.', 1)[0] if '.' in MLST[k] else '(chi co so)' for k in E_ml))}")

# ---------------------------------------------------------------- H3
print("\nH3. AQ7 duoi cac cach doc khac, va cung phep ay ap len chinh Anatum")
print("  cach doc P1 (phep chinh): mau so la moi bo gen cua nam ay va cua cac nam khac")
print("  cach doc P2 (theo khuon AQ1): nam ay tinh trong so co ban ghi lab tetracycline, cac nam khac tinh tren moi bo gen")
print("  cach doc P3: ca hai ve tinh trong so co ban ghi lab tetracycline")
print("  nguong 30% tinh tren (i) moi bo gen cua serovar, (ii) cac bo gen co nam")
for sv in SAU_SV + ["Anatum"]:
    ks = [k for k in IDX if SV[k] == sv]
    n_cn = sum(1 for k in ks if NAM[k] is not None)
    cy = Counter(NAM[k] for k in ks if NAM[k] is not None)
    y, n = sorted(cy.items(), key=lambda t: (-t[1], t[0]))[0]
    r = xet_nam(ks, y)
    p1 = r["chu_ky"] is not None and tu(r["n_chu_ky"], r["n_nam"], 80) and duoi(r["n_chu_ky_khac"], r["n_khac"], 20)
    p2 = r["chu_ky"] is not None and tu(r["n_chu_ky"], r["n_co_ban_ghi"], 80) and duoi(r["n_chu_ky_khac"], r["n_khac"], 20)
    p3 = (r["chu_ky"] is not None and tu(r["n_chu_ky"], r["n_co_ban_ghi"], 80)
          and duoi(r["n_chu_ky_khac"], r["n_khac_co_ban_ghi"], 20))
    print(f"  {sv}: nam dong nhat {y}: (i) {pct(n, len(ks))} tu 30%: {tu(n, len(ks), 30)} | (ii) {pct(n, n_cn)} tu 30%: "
          f"{tu(n, n_cn, 30)}")
    print(f"      chu ky dong nhat cua nam ay [{fmt_sig(r['chu_ky'])}]: trong nam {r['n_chu_ky']} tren {r['n_nam']} bo gen "
          f"({r['n_co_ban_ghi']} co ban ghi) | cac nam khac {r['n_chu_ky_khac']} tren {r['n_khac']} bo gen "
          f"({r['n_khac_co_ban_ghi']} co ban ghi) | chu ky rieng theo P1 {p1}, P2 {p2}, P3 {p3}")
# moi (serovar, nam) co tu 30 bo gen: co nam nao mang chu ky rieng du khong dat nguong 30% khong
print("  moi (serovar, nam) co tu 30 bo gen ma chu ky dong nhat chiem tu 80% (P2) va duoi 20% o cac nam khac (P1/P2):")
dem = 0
for sv in SAU_SV + ["Anatum"]:
    ks = [k for k in IDX if SV[k] == sv]
    cy = Counter(NAM[k] for k in ks if NAM[k] is not None)
    for y, n in sorted(cy.items()):
        if n < 30:
            continue
        r = xet_nam(ks, y)
        if r["chu_ky"] is not None and tu(r["n_chu_ky"], r["n_co_ban_ghi"], 80) and duoi(r["n_chu_ky_khac"], r["n_khac"], 20):
            dem += 1
            print(f"      {sv} {y}: {pct(n, len(ks))} so bo gen | [{fmt_sig(r['chu_ky'])}] {r['n_chu_ky']} tren "
                  f"{r['n_co_ban_ghi']} co ban ghi ({r['n_nam']} bo gen) | cac nam khac {pct(r['n_chu_ky_khac'], r['n_khac'])}")
if dem == 0:
    print("      (khong co)")

# ---------------------------------------------------------------- H4
print("\nH4. Anatum: nam x chu ky nguon (so bo gen)")
rows = []
for k in AN:
    rows.append(dict(nam=NAM[k] if NAM[k] is not None else -1,
                     chu_ky=fmt_sig(SIG[k]) if SIG[k] is not None else "(khong co ban ghi)"))
h4 = pd.DataFrame(rows)
print(pd.crosstab(h4.chu_ky, h4.nam).rename(columns={-1: "thieu"}).to_string())

# ---------------------------------------------------------------- H5
print("\nH5. Chu ky dong nhat cua L xuat hien o dau trong ca cohort ngoai (serovar x nam, so bo gen)")
rows = [dict(serovar=SV[k], nam=NAM[k] if NAM[k] is not None else -1)
        for k in IDX if SIG[k] is not None and SIG[k] == top]
h5 = pd.DataFrame(rows)
if len(h5):
    print(f"  [{fmt_sig(top)}]: {len(h5)} bo gen")
    print(pd.crosstab(h5.serovar, h5.nam).rename(columns={-1: "thieu"}).to_string())
    ks5 = [k for k in IDX if SIG[k] is not None and SIG[k] == top]
    print(f"  geo cua {len(ks5)} bo gen ay: {dict(Counter(GEO[k] if GEO[k] != '' else '(trong)' for k in ks5).most_common())} | "
          f"mang 0 ho gene: {pct(sum(1 for k in ks5 if NHO[k] == 0), len(ks5))} | "
          f"tien to ma bo gen: {dict(Counter(k.split('.')[0] for k in ks5).most_common())}")
    for sv5 in sorted(set(SV[k] for k in ks5)):
        s5 = [k for k in ks5 if SV[k] == sv5]
        c5 = [k for k in s5 if YT[k] is not None]
        print(f"    {sv5}: {len(s5)} bo gen | geo {dict(Counter(GEO[k] if GEO[k] != '' else '(trong)' for k in s5).most_common())} | "
              f"0 ho gene {sum(1 for k in s5 if NHO[k] == 0)} | o TET co nhan {len(c5)}, khang {sum(YT[k] for k in c5)}")
print("  chu ky nguon theo serovar (moi bo gen cua tap 2.518 co ban ghi lab tetracycline):")
rows = [dict(serovar=SV[k], chu_ky=fmt_sig(SIG[k])) for k in IDX if SIG[k] is not None]
h5b = pd.DataFrame(rows)
print(pd.crosstab(h5b.chu_ky, h5b.serovar).to_string())

# ---------------------------------------------------------------- H6
print("\nH6. Nhan TET cua L va E: nguon nhan, va so voi kieu hinh ghi trong ban ghi lab tho")
for ten, ks in (("L", L), ("E", E)):
    c = [k for k in ks if YT[k] is not None]
    print(f"  {ten}: o co nhan {len(c)} tren {len(ks)} | khang {sum(YT[k] for k in c)} | nguon nhan "
          f"{dict(Counter(srcl.at[k, 'TET'] for k in c).most_common())} | khong nhan {len(ks) - len(c)}")
    ph = Counter()
    for k in ks:
        g = BY.get(k)
        if g is None:
            ph[("(khong ban ghi)", "co nhan" if YT[k] is not None else "khong nhan")] += 1
            continue
        p = "+".join(sorted(set(x if x != "" else "(trong)" for x in g.resistant_phenotype)))
        ph[(p, "nhan khang" if YT[k] == 1 else "nhan nhay" if YT[k] == 0 else "khong nhan")] += 1
    print(f"      kieu hinh trong ban ghi lab tho x nhan: {dict(ph.most_common())}")
    mv = Counter()
    for k in ks:
        g = BY.get(k)
        if g is None:
            continue
        for s, v in zip(g.measurement_sign, g.measurement_value):
            mv[f"{s}{v}"] += 1
    print(f"      gia tri do (dau + gia tri) cua cac ban ghi lab tetracycline: {dict(mv.most_common(12))}")

# ---------------------------------------------------------------- H7
print("\nH7. Doi chieu muc D3 dem 06/12: ban ghi chloramphenicol cua Anatum do bang agar dilution ghi nhay")
chl = raw[(raw.genome_id.isin(an_set)) & (raw.antibiotic == "chloramphenicol")]
agS = chl[(chl.evidence == "Laboratory Method") & (chl.laboratory_typing_method == "Agar dilution")
          & (chl.resistant_phenotype == "Susceptible")]
compR = set(chl[(chl.evidence == "Computational Method") & (chl.resistant_phenotype == "Resistant")].genome_id)
sub = agS[agS.genome_id.isin(compR)]
Ls, Es = set(L), set(E)
print(f"  ban ghi lab chloramphenicol, agar dilution, ghi nhay, cua Anatum: {len(agS)} dong tren {agS.genome_id.nunique()} bo gen "
      f"| trong do bo gen co ban ghi mo hinh BV-BRC goi khang: {len(sub)} dong tren {sub.genome_id.nunique()} bo gen (da biet: 129)")
gs = set(sub.genome_id)
print(f"  cac bo gen ay roi vao: L {len(gs & Ls)}, E {len(gs & Es)}, tu 2017 {len(gs & set(SAU))}, thieu nam {len(gs & set(THIEU))}")
ga = set(agS.genome_id)
print(f"  moi bo gen Anatum co ban ghi chloramphenicol agar dilution ghi nhay: L {len(ga & Ls)}, E {len(ga & Es)}, "
      f"tu 2017 {len(ga & set(SAU))}, thieu nam {len(ga & set(THIEU))}")
agar_tet = {k for k in AN if isinstance(SIG[k], tuple) and SIG[k][0] == "Agar dilution"}
print(f"  Anatum co chu ky tetracycline la agar dilution: {len(agar_tet)} bo gen -> L {len(agar_tet & Ls)}, E {len(agar_tet & Es)}, "
      f"tu 2017 {len(agar_tet & set(SAU))}, thieu nam {len(agar_tet & set(THIEU))}")

# ---------------------------------------------------------------- H8
print("\nH8. L so voi E: tan suat tung ho gene (chi ho co mat o it nhat mot nhom), va so ho o cac bo gen khong trong")
fr = pd.DataFrame({"L": Xe.loc[L].mean(), "E": Xe.loc[E].mean(), "n_L": Xe.loc[L].sum(), "n_E": Xe.loc[E].sum()})
print(fr[(fr.n_L > 0) | (fr.n_E > 0)].sort_values("n_E", ascending=False).round(4).to_string())
print(f"  L: co 'tet' {sum(RT[k] for k in L)} tren {len(L)} | E: co 'tet' {sum(RT[k] for k in E)} tren {len(E)}")
print(f"  L khong trong ho gene: {[(k, [h for h in HO if Xe.at[k, h]]) for k in L if NHO[k] > 0][:30]}")

# ---------------------------------------------------------------- H9
print("\nH9. Anatum: geo theo nhom, va moi cot metadata con lai cua ban ghi lab tetracycline theo nhom")
for ten, ks in (("L", L), ("E", E), ("tu 2017", SAU), ("thieu nam", THIEU)):
    print(f"  {ten}: geo {dict(Counter(GEO[k] if GEO[k] != '' else '(trong)' for k in ks).most_common())}")
for col in ("measurement_unit", "computational_method", "resistant_phenotype"):
    for ten, ks in (("L", L), ("E", E)):
        ss = set(ks)
        g = rt_an[rt_an.genome_id.isin(ss)]
        print(f"  {col} | {ten}: {dict((a if a != '' else '(trong)', b) for a, b in g[col].value_counts().items())}")

# ---------------------------------------------------------------- H10
print("\nH10. Chu ky nguon cua L co giong nhau qua cac thuoc khong (moi ban ghi lab cua bo gen L, moi thuoc)")
labL = raw[(raw.genome_id.isin(Ls)) & (raw.evidence == "Laboratory Method")]
t10 = labL.groupby(["antibiotic"] + SIG_COLS).genome_id.nunique().reset_index(name="so_bo_gen")
print(t10.to_string(index=False))
labE = raw[(raw.genome_id.isin(Es)) & (raw.evidence == "Laboratory Method")]
t10e = labE.groupby(SIG_COLS).agg(so_ban_ghi=("genome_id", "size"), so_bo_gen=("genome_id", "nunique")).reset_index()
print("  E, moi thuoc gop lai (chu ky x so ban ghi, so bo gen):")
print(t10e.to_string(index=False))

# ---------------------------------------------------------------- H11
print("\nH11. Tien to cua ma bo gen (ma taxon cua BV-BRC, phan truoc dau cham) theo nhom cua Anatum")
for ten, ks in (("L", L), ("E", E), ("tu 2017", SAU), ("thieu nam", THIEU)):
    print(f"  {ten}: {dict(Counter(k.split('.')[0] for k in ks).most_common())}")
print(f"  L: tien to x dang ghi mlst: "
      f"{dict(Counter((k.split('.')[0], MLST[k].rsplit('.', 1)[0] if '.' in MLST[k] else MLST[k]) for k in L).most_common())}")

# ---------------------------------------------------------------- H12
print("\nH12. Nhom som E khong dong nhat ve nguon: tung chu ky cua E, so bo gen, khang TET, mang 0 ho gene, nam")
for s, n in sorted(cE.items(), key=lambda t: (-t[1], str(t[0]))):
    ks = [k for k in E if SIG[k] is not None and SIG[k] == s]
    c = [k for k in ks if YT[k] is not None]
    r = sum(YT[k] for k in c)
    print(f"  [{fmt_sig(s)}]: {n} bo gen | TET khang {pct(r, len(c))} | 0 ho gene {pct(sum(1 for k in ks if NHO[k] == 0), len(ks))} "
          f"| co 'tet' {sum(RT[k] for k in ks)} | nam {sorted(Counter(NAM[k] for k in ks).items())}")
print("  cac bo gen 'nhieu' cua E gom nhung cap chu ky nao (va cot source cua tung ban ghi):")
cap = Counter()
for k in E:
    if SIG[k] != "nhieu":
        continue
    g = BY[k]
    key = tuple(sorted(fmt_sig(tuple(r)) + " {source " + (sr if sr != "" else "(trong)") + "}"
                       for r, sr in zip(g[SIG_COLS].to_numpy().tolist(), g["source"].tolist())))
    cap[key] += 1
for key, n in cap.most_common():
    print(f"    {n} bo gen: " + "  ++  ".join(key))
print("  Anatum theo nam (tu 2012): so bo gen, khang TET, mang 0 ho gene")
for y in sorted(set(NAM[k] for k in AN if NAM[k] is not None and NAM[k] >= 2012)):
    ks = [k for k in AN if NAM[k] == y]
    c = [k for k in ks if YT[k] is not None]
    print(f"    {y}: {len(ks)} bo gen | TET khang {pct(sum(YT[k] for k in c), len(c))} | "
          f"0 ho gene {pct(sum(1 for k in ks if NHO[k] == 0), len(ks))}")

print("\nxong.")
