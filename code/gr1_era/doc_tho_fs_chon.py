"""Dem thu ba muoi tam: chon them bo gen noi bo co o goi khang dung, chia hoi cuu (do tre tu 2) va giai trinh tu ngay, cho dot FS.

  /c/Python313/python.exe -P code/gr1_era/doc_tho_fs_chon.py > results/doc_tho_20261226/doc_tho_fs_chon_console.txt

Moi nhom boc 40 bo gen moi (hat 2027) trong cac bo gen chua soi; cong voi bo gen noi bo cua dot FQ (19 hoi cuu, 21 ngay). Khong doc ket qua nao.
"""
import io
import ssl
import sys
import time
import urllib.parse
import urllib.request
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "results/doc_tho_20261226"
sys.path.insert(0, str(ROOT / "code/gr1_catalog")); sys.path.insert(0, str(ROOT / "code/gr1_era")); sys.path.insert(0, str(ROOT / "code/gr1_residual"))
import cat as K      # noqa: E402
import common as C   # noqa: E402
import ngoai30 as N  # noqa: E402

K.utf8()
ALS, SV, nam, Xe, Ye, cat_noi, cat_ngoai, Xi, Yi = N.nap()
s, _, _ = C.load()
lag = dict(zip(s.index.astype(str), s.lag)); samn = dict(zip(s.index.astype(str), s["NCBI Accession Number"]))
da = set()
for f in ("results/doc_tho_20261222/danh_sach_bo_gen.csv", "results/doc_tho_20261224/danh_sach_fo.csv", "results/doc_tho_20261225/danh_sach_fq_fr.csv"):
    da |= set(pd.read_csv(ROOT / f, dtype=str).bo_gen)
rows = []
for d in K.PRIMARY:
    y = Yi[d].dropna(); lu = K.rule_pred(Xi.loc[y.index], cat_ngoai, d)
    cols = [f for f in cat_ngoai[d] if f in Xi.columns]
    for k, a, b in zip(y.index, y.to_numpy() > 0, lu):
        if a and b and str(k) not in da:
            rows.append(dict(bo_gen=str(k), cohort="noi", thuoc=d, ho_trong_luat="/".join(f for f in cols if float(Xi.at[k, f]) > 0),
                             samn=samn.get(str(k), ""), hoi_cuu=bool(lag[str(k)] >= 2)))
D = pd.DataFrame(rows)
rng = np.random.default_rng(2027)
chon = []
for hc in (True, False):
    gens = sorted(D[D.hoi_cuu == hc].bo_gen.unique())
    chon += list(rng.choice(gens, size=min(40, len(gens)), replace=False))
    print(f"hoi cuu {hc}: {len(gens)} bo gen chua soi, chon {min(40, len(gens))}")
T = D[D.bo_gen.isin(set(chon))].copy()
T.to_csv(OUT / "danh_sach_fs.csv", index=False)
print(f"o: {len(T)} | bo gen: {T.bo_gen.nunique()}")
CTX = ssl.create_default_context(); CTX.verify_flags &= ~ssl.VERIFY_X509_STRICT
sam = sorted({x for x in T.samn if isinstance(x, str) and x.startswith("SAM")})
parts = []
for i in range(0, len(sam), 100):
    data = urllib.parse.urlencode(dict(result="read_run", includeAccessionType="sample", includeAccessions=",".join(sam[i:i + 100]),
                                       fields="run_accession,sample_accession,fastq_ftp,read_count,instrument_platform", format="tsv", limit="0")).encode()
    for lan in range(6):
        try:
            req = urllib.request.Request("https://www.ebi.ac.uk/ena/portal/api/search", data=data,
                                         headers={"User-Agent": "research-script", "Content-Type": "application/x-www-form-urlencoded"})
            txt = urllib.request.urlopen(req, timeout=180, context=CTX).read().decode(); break
        except Exception as e:  # noqa: BLE001
            print("thu lai", lan, type(e).__name__); time.sleep(10)
    parts.append(pd.read_csv(io.StringIO(txt), sep="\t", dtype=str))
R = pd.concat(parts, ignore_index=True).fillna("")
R = R[(R.instrument_platform == "ILLUMINA") & (R.fastq_ftp != "")].copy()
R["fastq_r1"] = R.fastq_ftp.map(lambda f: next((x for x in f.split(";") if x.endswith("_1.fastq.gz")), f.split(";")[0]))  # khong them https
R["n"] = pd.to_numeric(R.read_count, errors="coerce")
R = R.sort_values("n", ascending=False).drop_duplicates("sample_accession")
V = T.drop_duplicates("bo_gen")[["bo_gen", "cohort", "samn", "hoi_cuu"]].merge(R[["sample_accession", "run_accession", "fastq_r1", "read_count"]],
                                                                            left_on="samn", right_on="sample_accession", how="left")
print(f"bo gen co luot doc Illumina: {int(V.run_accession.notna().sum())} tren {len(V)} | thieu: {V[V.run_accession.isna()].bo_gen.tolist()}")
V["nhom"] = "fs"
V[V.run_accession.notna()][["bo_gen", "cohort", "nhom", "samn", "run_accession", "fastq_r1", "read_count", "hoi_cuu"]].to_csv(OUT / "ena_run_fs.tsv", sep="\t", index=False)
