"""Kiem toan doc lap, ho claim cat_jo, phan 1: cac claim ve LUAT (C1 toi C5).

  /c/Python313/python.exe code/gr1_audit/audit_cat_jo_1.py > results/gr1_audit_20261208/cat_jo_1_console.txt

Duong doc lap: doc thang tep goc (unified_family_amr.csv, bang nhan, bang nguon nhan, external_meta,
source_samples.csv, unified_raw_calls.csv), KHONG import cat.py / common.py / cohort.py / canon.py.
Danh muc goc duoc chep tay tu canon.py roi doi chieu bang cach doc van ban tep do (khong import).
Khong sua, khong ghi de tep nao cua du an.
"""
import sys
import re
import ast
from pathlib import Path
import numpy as np
import pandas as pd

sys.stdout.reconfigure(encoding="utf-8")
pd.set_option("display.width", 250)
pd.set_option("display.max_columns", 60)
pd.set_option("display.max_rows", 500)

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "results/gr1_audit_20261208"
DRUGS = ["AMP", "AUG", "AXO", "CHL", "FIS", "FOX", "TET", "CIP", "NAL", "GEN"]

# ----------------------------------------------------------------------------- danh muc
# chep tay; ben duoi doi chieu voi van ban canon.py
ORIG = {
    "AMP": ["blaTEM", "blaCARB", "blaOXA", "blaSHV", "blaCMY", "blaCTX-M", "blaHERA", "blaDHA", "blaACC",
            "blaNDM", "blaVIM", "blaKPC"],
    "AUG": ["blaCMY", "blaDHA", "blaACC", "blaNDM", "blaVIM", "blaKPC"],
    "AXO": ["blaCTX-M", "blaSHV", "blaCMY", "blaFOX", "blaDHA", "blaACC", "blaNDM", "blaVIM", "blaKPC", "blaHERA"],
    "FOX": ["blaCMY", "blaFOX", "blaDHA", "blaACC", "blaNDM", "blaVIM", "blaKPC"],
    "CHL": ["floR", "cat", "cmlA"],
    "FIS": ["sul"],
    "TET": ["tet"],
    "CIP": ["qnr", "gyrA", "parC", "aac6Ib-cr", "oqx"],
    "NAL": ["qnr", "gyrA", "parC", "oqx"],
    "GEN": ["aac", "aph"],
}
txt = (ROOT / "code/seqgraph_pipeline/canon.py").read_text(encoding="utf-8")
m = re.search(r"FAM_DRUG\s*=\s*(\{.*?\n\})", txt, flags=re.S)
FROM_FILE = ast.literal_eval(m.group(1))
assert FROM_FILE == ORIG, "danh muc chep tay khac canon.py"
print("danh muc goc chep tay khop van ban canon.py:", FROM_FILE == ORIG,
      "| so cap:", sum(len(v) for v in ORIG.values()))


def revised_fixed():
    c = {d: list(v) for d, v in ORIG.items()}
    c["AXO"].remove("blaHERA")
    c["CIP"].remove("gyrA")
    c["GEN"].remove("aph")
    c["GEN"].append("ant")
    return c


REV = revised_fixed()


def wilson(k, n, z=1.959963984540054):
    if n == 0:
        return (float("nan"), float("nan"))
    p = k / n
    den = 1 + z * z / n
    mid = (p + z * z / (2 * n)) / den
    half = z * np.sqrt(p * (1 - p) / n + z * z / (4 * n * n)) / den
    return (max(0.0, mid - half), min(1.0, mid + half))


# ----------------------------------------------------------------------------- nap cohort ngoai
uni = pd.read_csv(ROOT / "results/gr1_reannot_20261120/unified_family_amr.csv", dtype=str)
FAMS = [c for c in uni.columns if c not in ("cohort", "key")]
assert len(FAMS) == 30
ext = uni[uni.cohort == "external"].copy()
assert ext.key.is_unique
Xe = ext.set_index("key")[FAMS].astype(int)
assert set(np.unique(Xe.to_numpy())) <= {0, 1}

lab = pd.read_csv(ROOT / "results/gr1_residual_20261206/external_labels_lab_plus_mic_clsi.csv", dtype=str)
lab = lab.set_index(lab.columns[0])
src = pd.read_csv(ROOT / "results/gr1_residual_20261206/external_labels_lab_plus_mic_clsi_source.csv", dtype=str)
src = src.set_index(src.columns[0])
meta = pd.read_csv(ROOT / "results/seqgraph_data/external_meta.csv", dtype=str)
meta = meta.set_index(meta.columns[0])
for name, fr in (("nhan", lab), ("nguon", src), ("meta", meta)):
    assert fr.index.is_unique, name
print(f"\nNGOAI: ma tran ho {Xe.shape} | bang nhan {lab.shape} | bang nguon {src.shape} | meta {meta.shape}")
print("khoa bang nhan == khoa bang nguon (cung thu tu):", list(lab.index) == list(src.index))
keys = [k for k in Xe.index if k in lab.index and k in meta.index]
print(f"bo gen co ca ma tran ho, nhan va meta: {len(keys)} | co trong ma tran ho ma thieu nhan: "
      f"{sum(k not in lab.index for k in Xe.index)} | co nhan ma thieu ma tran ho: {sum(k not in Xe.index for k in lab.index)}")
Xe = Xe.loc[keys]
Ye = lab.loc[keys, DRUGS].apply(pd.to_numeric)
Se = src.loc[keys, DRUGS].fillna("")
sero = meta.loc[keys, "serovar"]
assert set(np.unique(Ye.to_numpy()[~np.isnan(Ye.to_numpy())])) <= {0.0, 1.0}
# nguon va nhan phai khop tung o
print("o co nhan ma nguon rong:", int(((Ye.notna()) & (Se == "")).to_numpy().sum()),
      "| o co nguon ma nhan rong:", int(((Ye.isna()) & (Se != "")).to_numpy().sum()))
print("nhan theo thuoc:", {d: int(Ye[d].notna().sum()) for d in DRUGS})
print("khang theo thuoc:", {d: int((Ye[d] == 1).sum()) for d in DRUGS})
print("nguon nhan theo thuoc (MIC / kieu_hinh):",
      {d: (int((Se[d] == "MIC").sum()), int((Se[d] == "kieu_hinh").sum())) for d in DRUGS})
print("serovar:", sero.value_counts().to_dict())
# khoa bi sap neu doc bang float
kf = pd.Series(lab.index).astype(float)
print("so khoa bang nhan se trung nhau neu doc bang float:", int(kf.duplicated(keep=False).sum()))
# bo gen bi loai (co nhan, khong co ma tran ho): xem CIP
out_keys = [k for k in lab.index if k not in Xe.index]
lo = lab.loc[out_keys, DRUGS].apply(pd.to_numeric)
print(f"{len(out_keys)} bo gen co nhan nhung khong co trong ma tran ho thong nhat: "
      f"nhan CIP {int(lo.CIP.notna().sum())}, khang CIP {int((lo.CIP == 1).sum())} | "
      f"serovar cua cac bo gen khang CIP bi loai: {meta.loc[[k for k in out_keys if lo.at[k, 'CIP'] == 1], 'serovar'].value_counts().to_dict()}")

XA = Xe.to_numpy()
FIDX = {f: i for i, f in enumerate(FAMS)}


def scan(rows, catalog):
    """Quet 300 cap tren tap dong `rows` (mang bool tren Xe). Vong lap tu viet."""
    recs = []
    for d in DRUGS:
        y = Ye[d].to_numpy()
        has = ~np.isnan(y) & rows
        listed = [f for f in catalog[d] if f in FIDX]
        car = {f: XA[:, FIDX[f]] == 1 for f in FAMS}
        any_listed = np.zeros(len(y), bool)
        for f in listed:
            any_listed |= car[f]
        bg = has & ~any_listed
        n_bg = int(bg.sum())
        p_bg = float(np.nansum(y[bg]) / n_bg) if n_bg else float("nan")
        for f in FAMS:
            other = np.zeros(len(y), bool)
            for g in listed:
                if g != f:
                    other |= car[g]
            solo = has & car[f] & ~other
            n = int(solo.sum())
            k = int(np.nansum(y[solo])) if n else 0
            recs.append(dict(thuoc=d, ho=f, liet=f in catalog[d], n_don=n, R_don=k,
                             p_don=(k / n if n else np.nan), n_nen=n_bg, p_nen=p_bg))
    a = pd.DataFrame(recs)
    return a


def flags(a, n_min=10, p_sai=0.25, p_thieu=0.75, p_nen=0.25):
    sai = a.liet & (a.n_don >= n_min) & (a.p_don <= p_sai)
    thieu = (~a.liet) & (a.n_don >= n_min) & (a.p_don >= p_thieu) & (a.p_nen < p_nen)
    return sai, thieu


def apply_flags(a, catalog, **kw):
    sai, thieu = flags(a, **kw)
    c = {d: list(v) for d, v in catalog.items()}
    for _, r in a[sai].iterrows():
        c[r.thuoc].remove(r.ho)
    for _, r in a[thieu].iterrows():
        c[r.thuoc].append(r.ho)
    return c


def calls(catalog, d):
    out = np.zeros(len(XA), bool)
    for f in catalog[d]:
        if f in FIDX:
            out |= XA[:, FIDX[f]] == 1
    return out


def count_cells(catalog, rows, only_src=None):
    """Dem o: tra ve dict thuoc -> (n, R, FN, FP)."""
    res = {}
    for d in DRUGS:
        y = Ye[d].to_numpy()
        has = ~np.isnan(y) & rows
        if only_src is not None:
            has &= (Se[d].to_numpy() == only_src)
        c = calls(catalog, d)
        r = has & (y == 1)
        s_ = has & (y == 0)
        res[d] = (int(has.sum()), int(r.sum()), int((r & ~c).sum()), int((s_ & c).sum()))
    return res


ALL = np.ones(len(Xe), bool)

# ============================================================================= C1
print("\n" + "=" * 100)
print("C1. Quet 300 cap (30 ho x 10 thuoc) tren cohort ngoai, nguong chot truoc")
a = scan(ALL, ORIG)
print(f"so cap quet: {len(a)} | cap co tap don khong rong: {int((a.n_don > 0).sum())} | tap don tu 10: {int((a.n_don >= 10).sum())}")
sai, thieu = flags(a)
a["liet_sai"] = sai
a["thieu"] = thieu
a["lo"] = [wilson(k, n)[0] for k, n in zip(a.R_don, a.n_don)]
a["hi"] = [wilson(k, n)[1] for k, n in zip(a.R_don, a.n_don)]
a.round(4).to_csv(OUT / "cat_jo_c1_scan300.csv", index=False)
print(f"LIET SAI: {int(sai.sum())} cap")
print(a[sai][["thuoc", "ho", "n_don", "R_don", "p_don", "lo", "hi", "p_nen"]].round(4).to_string(index=False))
print(f"THIEU: {int(thieu.sum())} cap")
print(a[thieu][["thuoc", "ho", "n_don", "R_don", "p_don", "lo", "hi", "p_nen"]].round(4).to_string(index=False))
print("nen theo thuoc:", {d: round(float(a.p_nen[a.thuoc == d].iloc[0]), 4) for d in DRUGS})
ho_khong_co_cot = sorted({f for v in ORIG.values() for f in v if f not in FIDX})
cap_khong_do_duoc = [(d, f) for d, v in ORIG.items() for f in v if f not in FIDX]
print(f"ho co trong danh muc ma KHONG co cot trong ma tran 30 ho: {ho_khong_co_cot} -> "
      f"{len(cap_khong_do_duoc)} tren 51 cap danh muc khong the soat")
inn = a[a.liet]
print(f"cap danh muc co cot: {len(inn)} | trong do tap don tu 10: {int((inn.n_don >= 10).sum())} | "
      f"tap don 1 toi 9 (khong du dieu kien xet): {int(((inn.n_don > 0) & (inn.n_don < 10)).sum())} | "
      f"tap don rong: {int((inn.n_don == 0).sum())}")
print("cac cap DANG LIET co tap don 1 toi 9 (thu tuc khong the ket luan gi ve chung):")
print(inn[(inn.n_don > 0) & (inn.n_don < 10)][["thuoc", "ho", "n_don", "R_don", "p_don"]].round(3).to_string(index=False))

print("\n-- do nhay cua so co theo nguong (n_min, p_sai, p_thieu)")
for n_min in (5, 10, 20):
    for p_s, p_t in ((0.25, 0.75), (0.10, 0.90), (0.50, 0.50)):
        s2, t2 = flags(a, n_min=n_min, p_sai=p_s, p_thieu=p_t)
        print(f"  n_min {n_min:2d} p_sai {p_s:.2f} p_thieu {p_t:.2f}: liet sai "
              f"{[(r.ho, r.thuoc) for _, r in a[s2].iterrows()]} | thieu {[(r.ho, r.thuoc) for _, r in a[t2].iterrows()]}")
print("cap sat nguong nhat (dang liet, n_don tu 10, xep theo p_don):")
print(inn[inn.n_don >= 10].sort_values("p_don")[["thuoc", "ho", "n_don", "R_don", "p_don"]].head(6).round(4).to_string(index=False))
print("cap sat nguong nhat (chua liet, n_don tu 10, xep p_don giam dan):")
print(a[(~a.liet) & (a.n_don >= 10)].sort_values("p_don", ascending=False)[["thuoc", "ho", "n_don", "R_don", "p_don", "p_nen"]].head(8).round(4).to_string(index=False))

# ============================================================================= C2
print("\n" + "=" * 100)
print("C2. Bang bang chung + nguon nhan cua tung tap don")
CAP = [("blaHERA", "AXO"), ("gyrA", "CIP"), ("aph", "GEN"), ("ant", "GEN")]
solo_mask = {}
for f, d in CAP:
    y = Ye[d].to_numpy()
    has = ~np.isnan(y)
    other = np.zeros(len(y), bool)
    for g in ORIG[d]:
        if g != f and g in FIDX:
            other |= XA[:, FIDX[g]] == 1
    solo = has & (XA[:, FIDX[f]] == 1) & ~other
    solo_mask[(f, d)] = solo
    n = int(solo.sum()); k = int((y[solo] == 1).sum())
    lo_, hi_ = wilson(k, n)
    sr = Se[d].to_numpy()[solo]
    by_src = {s_: (int((sr == s_).sum()), int(((sr == s_) & (y[solo] == 1)).sum())) for s_ in sorted(set(sr))}
    by_sero = pd.DataFrame({"sv": sero.to_numpy()[solo], "y": y[solo]}).groupby("sv").y.agg(["size", "sum"])
    print(f"{f} mot minh, {d}: n_don {n}, khang {k}, p {k / n:.4f}, Wilson [{lo_:.3f}; {hi_:.3f}]")
    print(f"     theo nguon nhan (n, khang): {by_src}")
    print(f"     theo serovar (n, khang): { {i: (int(r['size']), int(r['sum'])) for i, r in by_sero.iterrows()} }")

# ---- MIC tho cua cac tap don: doc external_amr_raw.csv truc tiep
print("\n-- ban ghi tho (external_amr_raw.csv) cua cac tap don, de xem nhan den tu dau")
rawp = ROOT / "results/gr1_evidence_20261129/external_amr_raw.csv"
raw = pd.read_csv(rawp, dtype=str)
AB = {"ceftriaxone": "AXO", "ciprofloxacin": "CIP", "gentamicin": "GEN"}
raw = raw[raw.antibiotic.isin(AB)].copy()
raw["drug"] = raw.antibiotic.map(AB)
print("gia tri cot evidence (3 thuoc):", raw.evidence.value_counts(dropna=False).to_dict())
keys_arr = np.array(keys)
for f, d in CAP:
    g = set(keys_arr[solo_mask[(f, d)]])
    r = raw[(raw.drug == d) & raw.genome_id.isin(g)]
    rl = r[r.evidence != "Computational Method"]
    print(f"{f} mot minh, {d}: {len(g)} bo gen | ban ghi khong phai may: {len(rl)} tren {rl.genome_id.nunique()} bo gen | "
          f"ban ghi may: {int((r.evidence == 'Computational Method').sum())}")
    print("     phuong phap x kieu hinh ghi san (ban ghi khong phai may):",
          rl.groupby([rl.laboratory_typing_method.fillna('(trong)'), rl.resistant_phenotype.fillna('(trong)')]).size().to_dict())
    print("     tieu chuan / nam:", rl.groupby([rl.testing_standard.fillna('(trong)'), rl.testing_standard_year.fillna('(trong)')]).size().to_dict())
    mm = rl[rl.measurement_unit == "mg/L"].copy()
    mm["v"] = (mm.measurement_sign.fillna("") + mm.measurement_value.fillna(""))
    print("     MIC (dau+gia tri) x kieu hinh:", mm.groupby([mm.v, mm.resistant_phenotype.fillna('(trong)')]).size().to_dict())

# gyrA va CIP: neu ap nguong CLSI Salmonella hien hanh (S <= 0,06; I 0,12 toi 0,5; R >= 1) len MIC do duoc
print("\n-- gyrA mot minh va CIP: xep lop theo MIC do duoc, nguong CLSI hien hanh cho Salmonella")
rc = pd.read_csv(rawp, dtype=str)
rc = rc[(rc.antibiotic == "ciprofloxacin") & (rc.evidence != "Computational Method") & (rc.measurement_unit == "mg/L")].copy()
rc["mic"] = pd.to_numeric(rc.measurement_value, errors="coerce")
rc = rc[rc.mic.notna()]
rc["sign"] = rc.measurement_sign.fillna("=")


def clsi_cip(mic, sign):
    lo_ = mic * 2 if sign == ">" else (0.0 if sign in ("<", "<=") else mic)
    hi_ = np.inf if sign in (">", ">=") else (mic / 2 if sign == "<" else mic)
    if lo_ >= 1:
        return "R"
    if hi_ <= 0.06:
        return "S"
    if lo_ > 0.06 and hi_ < 1:
        return "I"
    return "?"


rc["cls"] = [clsi_cip(m_, s_) for m_, s_ in zip(rc.mic, rc.sign)]
per = rc.groupby("genome_id").cls.agg(lambda x: x.iloc[0] if x.nunique() == 1 else "xung dot")
gy = XA[:, FIDX["gyrA"]] == 1
oth = np.zeros(len(XA), bool)
for g_ in ORIG["CIP"]:
    if g_ != "gyrA" and g_ in FIDX:
        oth |= XA[:, FIDX[g_]] == 1
gy_solo_all = keys_arr[gy & ~oth]
nen_all = keys_arr[~gy & ~oth]
for name, grp in (("gyrA mot minh (co hay khong co nhan CIP)", gy_solo_all), ("nen CIP (khong ho nao duoc liet)", nen_all)):
    c = per.reindex(grp).dropna().value_counts().to_dict()
    print(f"  {name}: {len(grp)} bo gen | co MIC CIP: {int(per.reindex(grp).notna().sum())} | lop CLSI: {c}")
lab_cip = Ye["CIP"]
x = pd.DataFrame({"nhan_du_an": lab_cip.reindex(gy_solo_all), "lop_CLSI_tu_MIC": per.reindex(gy_solo_all)})
print("  gyrA mot minh: nhan du an x lop CLSI tu MIC:")
print(pd.crosstab(x.nhan_du_an.fillna(-1).map({-1: "khong nhan", 0.0: "nhay (0)", 1.0: "khang (1)"}),
                  x.lop_CLSI_tu_MIC.fillna("khong MIC")).to_string())

# ============================================================================= C3
print("\n" + "=" * 100)
print("C3. Giu lai mot serovar de suy danh muc, cham tren serovar do, gop 8 lan")
SV = sorted(sero.unique())
tot = {k: np.zeros(4, int) for k in ("goc", "loso", "trong_mau")}
rows = []
full_cat = apply_flags(a, ORIG)
print("danh muc suy tren toan bo cohort ngoai == bon dong da cong bo:", full_cat == REV)
for s_ in SV:
    te = (sero == s_).to_numpy()
    a_tr = scan(~te, ORIG)
    cat_lo = apply_flags(a_tr, ORIG)
    sai_tr, thieu_tr = flags(a_tr)
    diff = sorted([("bo", r.ho, r.thuoc) for _, r in a_tr[sai_tr].iterrows()] + [("them", r.ho, r.thuoc) for _, r in a_tr[thieu_tr].iterrows()])
    ant_row = a_tr[(a_tr.thuoc == "GEN") & (a_tr.ho == "ant")].iloc[0]
    rec = dict(serovar=s_, n_bo_gen=int(te.sum()), so_dong=len(diff), ant_n_don_tap_suy=int(ant_row.n_don), ant_R=int(ant_row.R_don))
    for name, c in (("goc", ORIG), ("loso", cat_lo), ("trong_mau", full_cat)):
        cc = count_cells(c, te)
        v = np.array([sum(x_[i] for x_ in cc.values()) for i in range(4)])
        tot[name] += v
        rec[f"FN_{name}"] = int(v[2]); rec[f"FP_{name}"] = int(v[3])
        rec["n_o"] = int(v[0]); rec["R"] = int(v[1])
    rows.append(rec)
    print(f"  giu lai {s_:12s}: {diff}")
K1 = pd.DataFrame(rows)
print(K1.to_string(index=False))
K1.to_csv(OUT / "cat_jo_c3_loso.csv", index=False)
for name in ("goc", "loso", "trong_mau"):
    n, R_, fn, fp = tot[name]
    S_ = n - R_
    print(f"gop 8 serovar, danh muc {name:9s}: o {n} | khang {R_} | nhay {S_} | BO SOT {fn} ({fn / R_:.4f}) | BAO NHAM {fp} ({fp / S_:.4f}) | "
          f"F1 {2 * (R_ - fn) / (2 * (R_ - fn) + fn + fp):.4f} | o sai {fn + fp}")
print("theo thuoc (FN goc, FN loso, FN trong mau | FP goc, FP loso, FP trong mau):")
by = {}
for name, getcat in (("goc", lambda te: ORIG), ("loso", lambda te: apply_flags(scan(~te, ORIG), ORIG)), ("trong_mau", lambda te: full_cat)):
    acc = {d: np.zeros(4, int) for d in DRUGS}
    for s_ in SV:
        te = (sero == s_).to_numpy()
        cc = count_cells(getcat(te), te)
        for d in DRUGS:
            acc[d] += np.array(cc[d])
    by[name] = acc
for d in DRUGS:
    print(f"  {d}: FN {by['goc'][d][2]:3d} {by['loso'][d][2]:3d} {by['trong_mau'][d][2]:3d} | FP {by['goc'][d][3]:3d} {by['loso'][d][3]:3d} {by['trong_mau'][d][3]:3d}")

# doi chieu voi tep al_loso.csv cua dot AL (doc so da luu, khong chay lai)
al = pd.read_csv(ROOT / "results/gr1_catalog_20261208/al_loso.csv")
print("\ndoi chieu voi al_loso.csv cua dot AL (tong 8 serovar):")
print("  ", {c: int(al[c].sum()) for c in ["FN_goc", "FN_boS", "FN_trong_mau", "FP_goc", "FP_boS", "FP_trong_mau", "sai_goc", "sai_boS", "sai_trong_mau"]})
print("  => cot boS (bo mot serovar) cua chinh dot AL: FN", int(al.FN_boS.sum()), "FP", int(al.FP_boS.sum()),
      "| cot trong_mau: FN", int(al.FN_trong_mau.sum()), "FP", int(al.FP_trong_mau.sum()))
# tach rieng o Saintpaul GEN
te = (sero == "Saintpaul").to_numpy()
y = Ye["GEN"].to_numpy(); has = ~np.isnan(y) & te
ant = XA[:, FIDX["ant"]] == 1; aac = XA[:, FIDX["aac"]] == 1; aph = XA[:, FIDX["aph"]] == 1
print(f"Saintpaul, GEN: o co nhan {int(has.sum())}, khang {int((has & (y == 1)).sum())} | mang ant khong aac: "
      f"{int((has & ant & ~aac).sum())} (khang {int((has & ant & ~aac & (y == 1)).sum())}, nhay {int((has & ant & ~aac & (y == 0)).sum())})"
      f" | trong do khong aph: {int((has & ant & ~aac & ~aph).sum())} (khang {int((has & ant & ~aac & ~aph & (y == 1)).sum())})")
for s_ in SV:
    te = (sero == s_).to_numpy(); has = ~np.isnan(y) & te
    n1 = int((has & ant & ~aac & ~aph).sum())
    if n1:
        print(f"  tap don ant (khong aac, khong aph) co nhan GEN o {s_}: {n1}, khang {int((has & ant & ~aac & ~aph & (y == 1)).sum())}")

# cham rieng o MIC do that (nhanh phu cua AL)
for name, getcat in (("goc", lambda te: ORIG), ("loso", lambda te: apply_flags(scan(~te, ORIG), ORIG)), ("trong_mau", lambda te: full_cat)):
    v = np.zeros(4, int)
    for s_ in SV:
        te = (sero == s_).to_numpy()
        cc = count_cells(getcat(te), te, only_src="MIC")
        v += np.array([sum(x_[i] for x_ in cc.values()) for i in range(4)])
    print(f"chi o nguon MIC, danh muc {name:9s}: o {v[0]} khang {v[1]} | FN {v[2]} FP {v[3]} | sai {v[2] + v[3]}")

# ============================================================================= C4
print("\n" + "=" * 100)
print("C4. Cohort noi bo (1.167 Typhimurium), nhan dung lai tu source_samples.csv")
ss = pd.read_csv(ROOT / "data/gr1_gcn/source_samples.csv", dtype=str)
mp = pd.read_csv(ROOT / "data/gr1_gcn/SAMN2GCA.txt", sep="\t", dtype=str)
assert mp.BioSample.is_unique and mp.GenBank.is_unique
ss["gid"] = ss["NCBI Accession Number"].map(dict(zip(mp.BioSample, mp.GenBank)))
assert ss.gid.notna().all() and ss.gid.is_unique
ss["year"] = ss["Data Year"].str.replace("*", "", regex=False).astype(int)
Xi = uni[uni.cohort == "internal"].set_index("key")[FAMS].astype(int)
assert set(Xi.index) == set(ss.gid), "khoa noi bo khong khop"
ss = ss.set_index("gid").loc[Xi.index]
print(f"NOI BO: {len(ss)} bo gen, khop khoa 1-1 voi ma tran ho | thoi ky 2015-2016: {int((ss.year <= 2016).sum())}, 2017-2022: {int((ss.year >= 2017).sum())}")
print("AST Approved:", ss["AST Approved"].value_counts(dropna=False).to_dict(), "| Serotype:", ss["Serotype"].value_counts(dropna=False).to_dict())


def tokens(p):
    """Tach token kieu hinh. Token la mot chu hoa theo sau boi cac chu thuong."""
    if p.startswith("No "):
        return []
    t = re.findall(r"[A-Z][a-z]*", p)
    assert "".join(t) == p, p
    return t


ss["tok"] = ss["Resistance Pattern"].map(tokens)


def internal_labels(mode="bo_I"):
    Y = pd.DataFrame(index=ss.index, columns=DRUGS, dtype=float)
    for d in ["AMP", "AUG", "AXO", "CHL", "FIS", "FOX", "TET"]:
        c = ss[f"{d} Concl"]
        assert set(c.unique()) <= {"S", "I", "R"}
        if mode == "bo_I":
            Y[d] = np.where(c == "R", 1.0, np.where(c == "S", 0.0, np.nan))
        elif mode == "I_la_khang":
            Y[d] = np.where(c.isin(["R", "I"]), 1.0, 0.0)
        elif mode == "I_la_nhay":
            Y[d] = np.where(c == "R", 1.0, 0.0)
    for d, t in (("CIP", "Cip"), ("NAL", "Nal"), ("GEN", "Gen")):
        Y[d] = ss.tok.map(lambda p: float(t in p)).to_numpy()
    return Y


XIA = Xi.to_numpy()


def icalls(catalog, d):
    out = np.zeros(len(XIA), bool)
    for f in catalog[d]:
        if f in FIDX:
            out |= XIA[:, FIDX[f]] == 1
    return out


def iscore(Y, catalog, rows=None):
    res = {}
    for d in DRUGS:
        y = Y[d].to_numpy()
        has = ~np.isnan(y)
        if rows is not None:
            has &= rows
        c = icalls(catalog, d)
        res[d] = (int(has.sum()), int((has & (y == 1)).sum()), int((has & (y == 1) & ~c).sum()), int((has & (y == 0) & c).sum()))
    return res


Yi = internal_labels("bo_I")
print("nhan theo thuoc:", {d: int(Yi[d].notna().sum()) for d in DRUGS})
print("khang theo thuoc:", {d: int((Yi[d] == 1).sum()) for d in DRUGS})
print("o I bi bo:", {d: int((ss[f'{d} Concl'] == 'I').sum()) for d in ["AMP", "AUG", "AXO", "CHL", "FIS", "FOX", "TET"]})
g0 = iscore(Yi, ORIG); g1 = iscore(Yi, REV)
print("thuoc    n    R  FN_goc FN_sua  FP_goc FP_sua")
for d in DRUGS:
    print(f"  {d} {g0[d][0]:5d} {g0[d][1]:4d}  {g0[d][2]:5d} {g1[d][2]:5d}  {g0[d][3]:6d} {g1[d][3]:5d}")
t0 = np.array([sum(v[i] for v in g0.values()) for i in range(4)])
t1 = np.array([sum(v[i] for v in g1.values()) for i in range(4)])
print(f"GOP 10 thuoc: o {t0[0]} | khang {t0[1]} | nhay {t0[0] - t0[1]} | BAO NHAM {t0[3]} -> {t1[3]} "
      f"(ha {(t0[3] - t1[3]) / t0[3]:.1%}) | BO SOT {t0[2]} -> {t1[2]}")
t0p = np.array([sum(g0[d][i] for d in DRUGS[:7]) for i in range(4)])
t1p = np.array([sum(g1[d][i] for d in DRUGS[:7]) for i in range(4)])
print(f"chi 7 thuoc co MIC: BAO NHAM {t0p[3]} -> {t1p[3]} | BO SOT {t0p[2]} -> {t1p[2]}")
for mode in ("I_la_khang", "I_la_nhay"):
    Ym = internal_labels(mode)
    h0 = iscore(Ym, ORIG); h1 = iscore(Ym, REV)
    u0 = np.array([sum(v[i] for v in h0.values()) for i in range(4)])
    u1 = np.array([sum(v[i] for v in h1.values()) for i in range(4)])
    print(f"  do nhay, muc I {mode}: BAO NHAM {u0[3]} -> {u1[3]} | BO SOT {u0[2]} -> {u1[2]}")
# cac o doi giua hai danh muc
for d in ("AXO", "CIP", "GEN"):
    y = Yi[d].to_numpy(); c0 = icalls(ORIG, d); c1 = icalls(REV, d)
    ch = (c0 != c1) & ~np.isnan(y)
    print(f"  {d}: o doi {int(ch.sum())} | goc goi khang -> sua goi nhay: {int((ch & c0).sum())} (trong do that su khang {int((ch & c0 & (y == 1)).sum())})"
          f" | goc nhay -> sua khang: {int((ch & c1).sum())} (that su khang {int((ch & c1 & (y == 1)).sum())})")
# token Gen / Nal / Cip co duoc bao deu qua cac nam khong (streptomycin da ngung bao tu 2020)
print("token theo nam (so bo gen co token) va so bo gen mang ho gene tuong ung:")
yr = ss.year.to_numpy()
for y_ in sorted(set(yr)):
    mk = yr == y_
    print(f"  {y_}: n {int(mk.sum()):4d} | Gen {int(Yi.GEN[mk].sum())} (mang aac hoac ant: {int(((XIA[:, FIDX['aac']] == 1) | (XIA[:, FIDX['ant']] == 1))[mk].sum())})"
          f" | Nal {int(Yi.NAL[mk].sum())} (mang gyrA/parC/qnr/oqx: {int(icalls(ORIG, 'NAL')[mk].sum())})"
          f" | Cip {int(Yi.CIP[mk].sum())} (mang ho CIP goc: {int(icalls(ORIG, 'CIP')[mk].sum())})"
          f" | S {int(ss.tok[mk].map(lambda p: 'S' in p).sum())}")
# aph mot minh o noi bo
y = Yi.GEN.to_numpy()
aphi = XIA[:, FIDX["aph"]] == 1; aaci = XIA[:, FIDX["aac"]] == 1; anti = XIA[:, FIDX["ant"]] == 1
print(f"noi bo: aph khong aac: {int((aphi & ~aaci).sum())}, khang GEN {int((aphi & ~aaci & (y == 1)).sum())} | "
      f"ant khong aac khong aph: {int((anti & ~aaci & ~aphi).sum())}, khang {int((anti & ~aaci & ~aphi & (y == 1)).sum())} | "
      f"ant khong aac: {int((anti & ~aaci).sum())}, khang {int((anti & ~aaci & (y == 1)).sum())}")

# ============================================================================= C5
print("\n" + "=" * 100)
print("C5. 229 bo gen mang operon strA strB, 0 khang gentamicin, luat goc goi ca 229 la khang")
calls_raw = pd.read_csv(ROOT / "results/gr1_reannot_20261120/unified_raw_calls.csv", dtype=str)
cr = calls_raw[calls_raw.cohort == "external"].set_index("key")
assert cr.index.is_unique
DROP = {"MISTRANSLATION", "HMM"}


def alleles(cell):
    if not isinstance(cell, str) or cell in ("", "NULL"):
        return set()
    out = set()
    for t in cell.strip('"').split(","):
        t = t.strip()
        if not t:
            continue
        nm, _, suf = t.partition("=")
        if suf in DROP:
            continue
        out.add(nm)
    return out


AL = {k: alleles(cr.AMR_genotypes.get(k)) for k in keys}
suffixes = {}
for k in keys:
    cell = cr.AMR_genotypes.get(k)
    if isinstance(cell, str):
        for t in cell.strip('"').split(","):
            if "=" in t:
                suffixes[t.split("=")[1]] = suffixes.get(t.split("=")[1], 0) + 1
print("hau to gap trong AMR_genotypes (ngoai):", suffixes)


def is_amg(t):
    tl = t.lower()
    return tl.startswith("aac") or tl.startswith("aph") or tl.startswith("ant") or tl.startswith("aada") or tl in ("stra", "strb")


y = Ye["GEN"]
STRA, STRB = "aph(3'')-Ib", "aph(6)-Id"
n_a = sum(STRA in AL[k] for k in keys); n_b = sum(STRB in AL[k] for k in keys)
both = [k for k in keys if STRA in AL[k] and STRB in AL[k]]
print(f"cohort ngoai (2.518): mang {STRA}: {n_a} | mang {STRB}: {n_b} | mang ca hai: {len(both)}")
both_lab = [k for k in both if not np.isnan(y[k])]
print(f"mang ca hai VA co nhan GEN: {len(both_lab)} | khang: {int(sum(y[k] == 1 for k in both_lab))}")
exact = [k for k in keys if {t for t in AL[k] if is_amg(t)} == {STRA, STRB}]
exact_lab = [k for k in exact if not np.isnan(y[k])]
print(f"to hop aminoglycoside DUNG BANG {{strA, strB}} (khong aac/aph/ant/aadA nao khac): {len(exact)} bo gen | co nhan GEN: {len(exact_lab)} | "
      f"khang GEN: {int(sum(y[k] == 1 for k in exact_lab))}")
orig_call = calls(ORIG, "GEN"); rev_call = calls(REV, "GEN")
pos = {k: i for i, k in enumerate(keys)}
print(f"  luat goc goi khang: {int(sum(orig_call[pos[k]] for k in exact_lab))} tren {len(exact_lab)} | luat sua goi khang: {int(sum(rev_call[pos[k]] for k in exact_lab))}")
print(f"  nguon nhan GEN cua {len(exact_lab)} bo gen do: {pd.Series([Se.at[k, 'GEN'] for k in exact_lab]).value_counts().to_dict()}")
print(f"  serovar: {sero.loc[exact_lab].value_counts().to_dict()}")
noacc = [k for k in both_lab if not any(t.lower().startswith('aac') or t.lower().startswith('ant') for t in AL[k])]
print(f"mang ca strA va strB, co nhan GEN, khong aac va khong ant (bat ke aph/aadA khac): {len(noacc)} | khang: {int(sum(y[k] == 1 for k in noacc))}")
# cac to hop khac duoc neu trong bang muc 2 cua SUMMARY
pat = {}
for k in keys:
    if np.isnan(y[k]):
        continue
    p = " + ".join(sorted(t for t in AL[k] if is_amg(t))) or "(khong mang gi)"
    pat.setdefault(p, []).append(k)
tb = pd.DataFrame([dict(to_hop=p, n=len(v), R=int(sum(y[k] == 1 for k in v))) for p, v in pat.items()]).sort_values("n", ascending=False)
print(tb.head(12).to_string(index=False))
tb.to_csv(OUT / "cat_jo_c5_amg_patterns.csv", index=False)
print("operon streptomycin bi doc thanh khang gentamicin (3 to hop chi-aph dau bang): ",
      int(tb[tb.to_hop.isin([f"{STRA} + {STRB}", f"{STRA} + aph(3')-IIa + aph(6)-Ic + {STRB}", STRA])].n.sum()), "bo gen")
# kiem ma tran ho co khop voi allele tu phan tich lai khong (ho aph, aac, ant)
for fam, pre in (("aph", "aph"), ("aac", "aac"), ("ant", "ant")):
    mine = np.array([any(t.lower().startswith(pre) and "aac(6')-ib-cr" not in t.lower() for t in AL[k]) for k in keys])
    print(f"  cot ho {fam} trong unified_family_amr.csv khop voi viec tu doc allele: {int((mine == (XA[:, FIDX[fam]] == 1)).sum())}/{len(keys)}")
