"""Dem thu ba muoi sau: chon cac o BO SOT o cohort ngoai thuoc bo gen CO allele (chua soi o dem 34), tim luot doc ENA.

  /c/Python313/python.exe -P code/gr1_era/doc_tho_fp_chon.py > results/doc_tho_20261224/doc_tho_fp_chon_console.txt
"""
import io
import ssl
import sys
import time
import urllib.parse
import urllib.request
from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "results/doc_tho_20261224"
sys.path.insert(0, str(ROOT / "code/gr1_catalog")); sys.path.insert(0, str(ROOT / "code/gr1_era"))
import cat as K      # noqa: E402
import ngoai30 as N  # noqa: E402

K.utf8()
ALS, SV, nam, Xe, Ye, cat_noi, cat_ngoai, Xi, Yi = N.nap()
BV = pd.read_csv(ROOT / "results/gr1_era_20261223/fm_bvbrc_meta.csv", dtype=str).drop_duplicates("genome_id")
sm = dict(zip(BV.genome_id, BV.biosample_accession))
rows = []
for d in K.PRIMARY:
    if d not in Ye.columns:
        continue
    y = Ye[d].dropna(); lu = K.rule_pred(Xe.loc[y.index], cat_noi, d)
    base = [f for f in K.CN.FAM_DRUG[d] if f in Xe.columns]
    for k, a, b in zip(y.index, y.to_numpy() > 0, lu):
        k = str(k)
        if a and not b and ALS.get(k, "") != "":
            rows.append(dict(bo_gen=k, thuoc=d, serovar=SV.get(k, ""), tap_allele=ALS.get(k, ""), samn=sm.get(k, ""),
                             ho_danh_muc_goc_co_mang="/".join(f for f in base if float(Xe.at[k, f]) > 0)))
T = pd.DataFrame(rows)
print(f"o bo sot ngoai o bo gen co allele: {len(T)} o tren {T.bo_gen.nunique()} bo gen")
print(T.groupby("thuoc").size().to_dict())
print(f"o ma bo gen mang mot ho cua danh muc goc cho thuoc ay (tuc danh muc soat da bo ho ay): {int((T.ho_danh_muc_goc_co_mang != '').sum())}")
T.to_csv(OUT / "danh_sach_fp.csv", index=False)
CTX = ssl.create_default_context(); CTX.verify_flags &= ~ssl.VERIFY_X509_STRICT
sam = sorted({x for x in T.samn if isinstance(x, str) and x.startswith("SAM")})
data = urllib.parse.urlencode(dict(result="read_run", includeAccessionType="sample", includeAccessions=",".join(sam),
                                   fields="run_accession,sample_accession,fastq_ftp,read_count,instrument_platform", format="tsv", limit="0")).encode()
for lan in range(5):
    try:
        req = urllib.request.Request("https://www.ebi.ac.uk/ena/portal/api/search", data=data,
                                     headers={"User-Agent": "research-script", "Content-Type": "application/x-www-form-urlencoded"})
        txt = urllib.request.urlopen(req, timeout=180, context=CTX).read().decode(); break
    except Exception as e:  # noqa: BLE001
        print("thu lai", lan, type(e).__name__); time.sleep(10)
R = pd.read_csv(io.StringIO(txt), sep="\t", dtype=str).fillna("")
R = R[(R.instrument_platform == "ILLUMINA") & (R.fastq_ftp != "")].copy()
R["fastq_r1"] = R.fastq_ftp.map(lambda f: next((x for x in f.split(";") if x.endswith("_1.fastq.gz")), f.split(";")[0]))
R["n"] = pd.to_numeric(R.read_count, errors="coerce")
R = R.sort_values("n", ascending=False).drop_duplicates("sample_accession")
V = T.drop_duplicates("bo_gen")[["bo_gen", "samn"]].merge(R[["sample_accession", "run_accession", "fastq_r1", "read_count"]],
                                                          left_on="samn", right_on="sample_accession", how="left")
print(f"bo gen co luot doc Illumina: {int(V.run_accession.notna().sum())} tren {len(V)} | thieu: {V[V.run_accession.isna()].bo_gen.tolist()}")
V["cohort"] = "ngoai"
V[V.run_accession.notna()][["bo_gen", "cohort", "samn", "run_accession", "fastq_r1", "read_count"]].to_csv(OUT / "ena_run_fp.tsv", sep="\t", index=False)
