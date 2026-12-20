"""Dem thu ba muoi sau: chon cac o BAO NHAM (luat goi khang, nhan nhay) cua ca hai cohort de soi doc tho, va tim luot doc ENA.

  /c/Python313/python.exe -P code/gr1_era/doc_tho_fo_chon.py > results/doc_tho_20261224/doc_tho_fo_chon_console.txt

Noi bo: danh muc soat tren cohort ngoai (nhu dem 34). Ngoai: danh muc soat tren cohort noi bo (cat_noi). Khong doc ket qua doc tho nao.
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
sys.path.insert(0, str(ROOT / "code/gr1_catalog")); sys.path.insert(0, str(ROOT / "code/gr1_era")); sys.path.insert(0, str(ROOT / "code/gr1_residual"))
import cat as K      # noqa: E402
import common as C   # noqa: E402
import ngoai30 as N  # noqa: E402

K.utf8()
ALS, SV, nam, Xe, Ye, cat_noi, cat_ngoai, Xi, Yi = N.nap()
s, _, _ = C.load()
samn_noi = dict(zip(s.index.astype(str), s["NCBI Accession Number"]))
BV = pd.read_csv(ROOT / "results/gr1_era_20261223/fm_bvbrc_meta.csv", dtype=str).drop_duplicates("genome_id")
samn_ngoai = dict(zip(BV.genome_id, BV.biosample_accession))
rows = []
for coh, X, Y, CAT, sm in (("noi", Xi, Yi, cat_ngoai, samn_noi), ("ngoai", Xe, Ye, cat_noi, samn_ngoai)):
    for d in K.PRIMARY:
        if d not in Y.columns:
            continue
        y = Y[d].dropna()
        lu = K.rule_pred(X.loc[y.index], CAT, d)
        cols = [f for f in CAT[d] if f in X.columns]
        for k, a, b in zip(y.index, y.to_numpy() > 0, lu):
            if (not a) and b:
                ho = [f for f in cols if float(X.at[k, f]) > 0]
                rows.append(dict(bo_gen=str(k), cohort=coh, thuoc=d, ho_trong_luat="/".join(ho), samn=sm.get(str(k), ""),
                                 serovar=SV.get(str(k), "Typhimurium") if coh == "ngoai" else "Typhimurium"))
T = pd.DataFrame(rows)
print(f"o bao nham: noi bo {int((T.cohort == 'noi').sum())} o tren {T[T.cohort == 'noi'].bo_gen.nunique()} bo gen | "
      f"ngoai {int((T.cohort == 'ngoai').sum())} o tren {T[T.cohort == 'ngoai'].bo_gen.nunique()} bo gen")
print(T.groupby(["cohort", "thuoc"]).size().to_string())
T.to_csv(OUT / "danh_sach_fo.csv", index=False)

CTX = ssl.create_default_context(); CTX.verify_flags &= ~ssl.VERIFY_X509_STRICT
sam = sorted({x for x in T.samn if isinstance(x, str) and x.startswith("SAM")})
parts = []
for i in range(0, len(sam), 100):
    data = urllib.parse.urlencode(dict(result="read_run", includeAccessionType="sample", includeAccessions=",".join(sam[i:i + 100]),
                                       fields="run_accession,sample_accession,fastq_ftp,read_count,library_layout,instrument_platform",
                                       format="tsv", limit="0")).encode()
    for lan in range(5):
        try:
            req = urllib.request.Request("https://www.ebi.ac.uk/ena/portal/api/search", data=data,
                                         headers={"User-Agent": "research-script", "Content-Type": "application/x-www-form-urlencoded"})
            txt = urllib.request.urlopen(req, timeout=180, context=CTX).read().decode()
            break
        except Exception as e:  # noqa: BLE001
            print("thu lai", lan, type(e).__name__); time.sleep(10)
    if txt.strip():
        parts.append(pd.read_csv(io.StringIO(txt), sep="\t", dtype=str))
R = pd.concat(parts, ignore_index=True).fillna("")
R = R[(R.instrument_platform == "ILLUMINA") & (R.fastq_ftp != "")]


def r1(ftp):
    fs = ftp.split(";")
    one = [f for f in fs if f.endswith("_1.fastq.gz")]
    return one[0] if one else fs[0]  # doc_tho_kmer tu them https://


R["fastq_r1"] = R.fastq_ftp.map(r1)
R["n"] = pd.to_numeric(R.read_count, errors="coerce")
R = R.sort_values("n", ascending=False).drop_duplicates("sample_accession")
g2s = T.drop_duplicates("bo_gen")[["bo_gen", "cohort", "samn"]]
V = g2s.merge(R[["sample_accession", "run_accession", "fastq_r1", "read_count"]], left_on="samn", right_on="sample_accession", how="left")
print(f"bo gen co luot doc Illumina: {int(V.run_accession.notna().sum())} tren {len(V)} | thieu: {V[V.run_accession.isna()].bo_gen.tolist()}")
V[V.run_accession.notna()][["bo_gen", "cohort", "samn", "run_accession", "fastq_r1", "read_count"]].to_csv(OUT / "ena_run_fo.tsv", sep="\t", index=False)
