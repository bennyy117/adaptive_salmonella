"""Dem thu ba muoi bay: chon bo gen cho dot FQ (o goi khang DUNG, de biet ti le nen cua gene duoi muc mot ban sao) va FR (bon bo gen dich).

  /c/Python313/python.exe -P code/gr1_era/doc_tho_fq_chon.py > results/doc_tho_20261225/doc_tho_fq_chon_console.txt

- FQ noi bo: 40 bo gen boc ngau nhien (hat 2026) trong cac bo gen noi bo co it nhat mot o nhan khang ma luat (danh muc soat tren cohort ngoai)
  goi khang, tru bo gen da soi o dem 34 va 36.
- FQ ngoai: 20 bo gen nhu vay o cohort ngoai (danh muc soat tren cohort noi bo).
- FR: ba bo gen noi bo co gene bao nham duoi muc mot ban sao (dem 36) va bo gen Kentucky 192955.369 co blaVIM.
Khong doc ket qua doc tho nao o day.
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
OUT = ROOT / "results/doc_tho_20261225"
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
da_soi = set()
for f in ("results/doc_tho_20261222/danh_sach_bo_gen.csv", "results/doc_tho_20261222/danh_sach_ngoai.csv",
          "results/doc_tho_20261224/danh_sach_fo.csv", "results/doc_tho_20261224/danh_sach_fp.csv"):
    da_soi |= set(pd.read_csv(ROOT / f, dtype=str).bo_gen)
rows = []
rng = np.random.default_rng(2026)
for coh, X, Y, CAT, sm, n_chon in (("noi", Xi, Yi, cat_ngoai, samn_noi, 40), ("ngoai", Xe, Ye, cat_noi, samn_ngoai, 20)):
    dung = []
    for d in K.PRIMARY:
        if d not in Y.columns:
            continue
        y = Y[d].dropna(); lu = K.rule_pred(X.loc[y.index], CAT, d)
        cols = [f for f in CAT[d] if f in X.columns]
        for k, a, b in zip(y.index, y.to_numpy() > 0, lu):
            if a and b and str(k) not in da_soi:
                dung.append(dict(bo_gen=str(k), cohort=coh, thuoc=d, ho_trong_luat="/".join(f for f in cols if float(X.at[k, f]) > 0),
                                 samn=sm.get(str(k), ""), serovar=SV.get(str(k), "Typhimurium") if coh == "ngoai" else "Typhimurium"))
    Dg = pd.DataFrame(dung)
    gens = sorted(Dg.bo_gen.unique())
    chon = set(rng.choice(gens, size=min(n_chon, len(gens)), replace=False))
    rows.append(Dg[Dg.bo_gen.isin(chon)].assign(nhom="fq"))
    print(f"{coh}: {len(gens)} bo gen co o goi khang dung chua soi | chon {len(chon)} bo gen, {int(Dg.bo_gen.isin(chon).sum())} o")
T = pd.concat(rows, ignore_index=True)
fr = [("GCA_011219865.1_PDT000669545.1", "noi"), ("GCA_011209365.1_PDT000672878.1", "noi"), ("GCA_007078245.1_PDT000250431.2", "noi"), ("192955.369", "ngoai")]
for bg, coh in fr:
    T = pd.concat([T, pd.DataFrame([dict(bo_gen=bg, cohort=coh, thuoc="", ho_trong_luat="", samn=(samn_noi if coh == "noi" else samn_ngoai).get(bg, ""),
                                         serovar="Typhimurium" if coh == "noi" else SV.get(bg, ""), nhom="fr")])], ignore_index=True)
T.to_csv(OUT / "danh_sach_fq_fr.csv", index=False)
print("serovar cua FQ ngoai:", T[(T.nhom == "fq") & (T.cohort == "ngoai")].drop_duplicates("bo_gen").serovar.value_counts().to_dict())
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
V = T.drop_duplicates("bo_gen")[["bo_gen", "cohort", "nhom", "samn"]].merge(R[["sample_accession", "run_accession", "fastq_r1", "read_count"]],
                                                                        left_on="samn", right_on="sample_accession", how="left")
print(f"bo gen co luot doc Illumina: {int(V.run_accession.notna().sum())} tren {len(V)} | thieu: {V[V.run_accession.isna()].bo_gen.tolist()}")
V[V.run_accession.notna()][["bo_gen", "cohort", "nhom", "samn", "run_accession", "fastq_r1", "read_count"]].to_csv(OUT / "ena_run_fq_fr.tsv", sep="\t", index=False)
