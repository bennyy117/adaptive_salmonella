"""Dem thu bon muoi tam, HAU NGHIEM: doi chung cho GI. Voi bo gen cohort khang dung cung kieu (co gene, goi dung) trong cung du an, lang gieng (+-2 luot)
co khang du cac thuoc ay khong (doc tu khang sinh do BV-BRC, khong tim gene). So voi bay bo gen Z theo cung cach doc kieu hinh.

  /c/Python313/python.exe -P code/gr1_era/part_gi_doi_chung.py > results/z_lang_gieng_20270105/part_gi_doi_chung_console.txt
"""
import json
import re
import ssl
import sys
import time
import urllib.request
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "results/z_lang_gieng_20270105"
sys.path.insert(0, str(ROOT / "code/gr1_catalog")); sys.path.insert(0, str(ROOT / "code/gr1_era"))
import cat as K      # noqa: E402
import ngoai30 as N  # noqa: E402

K.utf8()
CTX = ssl.create_default_context(); CTX.verify_flags &= ~ssl.VERIFY_X509_STRICT
ALS, SV, nam, Xe, Ye, cat_noi, cat_ngoai, Xi, Yi = N.nap()
THUOC = ["AMP", "AUG", "AXO", "CHL", "FIS", "FOX", "TET"]
TEN = {"ampicillin": "AMP", "amoxicillin/clavulanic acid": "AUG", "ceftriaxone": "AXO", "chloramphenicol": "CHL", "sulfisoxazole": "FIS",
       "cefoxitin": "FOX", "tetracycline": "TET"}
NG = {"AMP": 16, "AUG": 16, "AXO": 2, "CHL": 16, "FIS": 512, "FOX": 16, "TET": 8}
Ys = Ye.copy(); Ys.index = [str(k) for k in Ye.index]
Xs = Xe.copy(); Xs.index = [str(k) for k in Xe.index]
BV = pd.read_csv(ROOT / "results/gr1_era_20261223/fm_bvbrc_meta.csv", dtype=str).drop_duplicates("genome_id").set_index("genome_id")
G = pd.read_csv(ROOT / "results/lech_ban_ghi_20261228/fu_da_so.csv", dtype={"bo_gen": str}).set_index("bo_gen")


def api(q):
    for lan in range(6):
        try:
            return json.loads(urllib.request.urlopen(urllib.request.Request("https://www.bv-brc.org/api/" + q, headers={"Accept": "application/json", "User-Agent": "research-script"}),
                                                     timeout=300, context=CTX).read())
        except Exception:  # noqa: BLE001
            time.sleep(10 * (lan + 1))
    return []


def luat(g):
    return {t: int(Xs.loc[g, [f for f in cat_noi[t] if f in Xs.columns]].gt(0).any()) for t in THUOC}


Z = {"590.12350": "SRR3056931", "590.14838": "SRR3182552", "590.15276": "SRR3184189", "590.16068": "SRR3194564", "590.16138": "SRR3194571",
     "590.13676": "SRR3224091", "590.15818": "SRR3295878"}
rng = np.random.default_rng(2026)
dc = []
for z in Z:
    khang = [t for t in THUOC if pd.notna(Ys.at[z, t]) and Ys.at[z, t] == 1]
    bp = BV.at[z, "bioproject_accession"]
    ung = [k for k in Xs.index if k != z and k in BV.index and BV.at[k, "bioproject_accession"] == bp and not G.at[k, "o_sai"]
           and all(pd.notna(Ys.at[k, t]) and Ys.at[k, t] == 1 for t in khang) and all(luat(k)[t] for t in khang)
           and re.match(r"^[SED]RR\d+$", str(BV.at[k, "sra_accession"]).split(",")[0].strip())]
    for k in (rng.choice(ung, min(5, len(ung)), replace=False) if ung else []):
        dc.append((z, k, str(BV.at[k, "sra_accession"]).split(",")[0].strip(), " ".join(khang)))
print(f"doi chung: {len(dc)} bo gen khang dung kieu, cung du an voi bo gen Z")
rows = []
for z, k, run, kh in dc:
    pre, n = run[:3], int(run[3:])
    for d in (-2, -1, 1, 2):
        for x in api(f"genome/?eq(sra_accession,{pre}{n + d})&select(genome_id)&limit(20)"):
            rows.append(dict(bo_gen_z=z, doi_chung=k, khang=kh, lech=d, genome_id=x["genome_id"]))
L = pd.DataFrame(rows)
ids = sorted(set(L.genome_id)) if len(L) else []
amr = []
for i in range(0, len(ids), 100):
    amr += api(f"genome_amr/?in(genome_id,({','.join(ids[i:i + 100])}))&eq(evidence,Laboratory%20Method)&select(genome_id,antibiotic,resistant_phenotype,measurement_sign,measurement_value)&limit(5000)")
A = pd.DataFrame(amr)
for c in ("resistant_phenotype", "measurement_sign", "measurement_value"):
    if c not in A.columns:
        A[c] = None
A["thuoc"] = A.antibiotic.str.lower().map(TEN); A = A[A.thuoc.notna()]


def goi(r):
    ph = str(r.resistant_phenotype).lower()
    if ph in ("resistant", "intermediate"):
        return 1
    if ph == "susceptible":
        return 0
    try:
        v = float(r.measurement_value)
    except (TypeError, ValueError):
        return None
    if str(r.measurement_sign) in ("<=", "<"):
        return 0
    return int(v * (2 if str(r.measurement_sign) == ">" else 1) >= NG[r.thuoc])


A["goi"] = [goi(r) for r in A.itertuples()]
kh = {}
for (g, d), x in A.groupby(["genome_id", "thuoc"]):
    v = set(x.goi.dropna().astype(int))
    if len(v) == 1:
        kh.setdefault(g, {})[d] = v.pop()
# bo gen Z: doc kieu hinh lang gieng tu tep cua dot GI
AZ = pd.read_csv(OUT / "gi_bvbrc_amr.csv", dtype=str)
for c in ("resistant_phenotype", "measurement_sign", "measurement_value"):
    if c not in AZ.columns:
        AZ[c] = None
AZ["thuoc"] = AZ.antibiotic.str.lower().map(TEN); AZ = AZ[AZ.thuoc.notna()]
AZ["goi"] = [goi(r) for r in AZ.itertuples()]
for (g, d), x in AZ.groupby(["genome_id", "thuoc"]):
    v = set(x.goi.dropna().astype(int))
    if len(v) == 1:
        kh.setdefault(g, {})[d] = v.pop()
LZ = pd.read_csv(OUT / "gi_lang_gieng.csv", dtype=str)


def co_lang_gieng_khang(lg, khang):
    xs = [g for g in lg if kh.get(g)]
    return (any(all(kh[g].get(t) == 1 for t in khang) for g in xs), len(xs))


kqz = []
for z in Z:
    khang = [t for t in THUOC if pd.notna(Ys.at[z, t]) and Ys.at[z, t] == 1]
    ok, n = co_lang_gieng_khang(LZ[LZ.bo_gen_z == z].genome_id.unique(), khang)
    kqz.append((z, ok, n))
kqd = []
for (z, k), x in L.groupby(["bo_gen_z", "doi_chung"]):
    khang = x.khang.iloc[0].split()
    ok, n = co_lang_gieng_khang(x.genome_id.unique(), khang)
    kqd.append((z, k, ok, n))
zz = [r for r in kqz if r[2] > 0]; dd = [r for r in kqd if r[3] > 0]
print(f"bo gen Z co lang gieng khang du cac thuoc ay (theo khang sinh do): {sum(r[1] for r in zz)} tren {len(zz)}")
print(f"doi chung khang dung kieu co lang gieng khang du cac thuoc ay: {sum(r[2] for r in dd)} tren {len(dd)}")
for z in Z:
    x = [r for r in dd if r[0] == z]
    print(f"  {z}: doi chung {sum(r[2] for r in x)} tren {len(x)}")
