"""Dem 65 (GW): luot nao doc it hon han 600.000 doc thi doi chieu voi so doc ma kho luu tru ghi cho luot ay, de biet tep het that
hay luong bi cat. Chi hoi metadata (ENA portal, du phong NCBI E-utilities), khong tai tep nao.

so_doc trong ket qua chi dem doc dai tu 50 base trong 600.000 ban ghi dau, nen mot luot doc tron thuong ra 592.000 toi 600.000.
Vi vay chi luot duoi 590.000 moi can doi chieu. Tieu chi "tep het that": kho ghi duoi 600.000 doc VA so_doc tu 95 phan tram so ay.

  C:\\Python313\\python.exe -P code/gr1_era/gw_so_doc_ena.py > results/nhiem_sac_the_20270119/gw_so_doc_ena_console.txt
"""
import re
import sys
import time
import urllib.request
from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "results/nhiem_sac_the_20270119"
sys.stdout.reconfigure(encoding="utf-8")
UA = {"User-Agent": "research-script"}


def lay(url, timeout=120):
    with urllib.request.urlopen(urllib.request.Request(url, headers=UA), timeout=timeout) as r:
        return r.read().decode()


def so_doc_kho(luot):
    try:
        t = lay("https://www.ebi.ac.uk/ena/portal/api/filereport?accession=" + luot +
                "&result=read_run&fields=run_accession,read_count&format=tsv").strip().splitlines()
        return int(dict(zip(t[0].split("\t"), t[1].split("\t")))["read_count"]), "ENA"
    except Exception as e:
        print(f"  ENA loi voi {luot} ({type(e).__name__}), sang NCBI")
    ids = re.findall(r"<Id>(\d+)</Id>", lay("https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi?db=sra&term=" + luot))
    time.sleep(0.5)
    t = lay("https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=sra&rettype=runinfo&id=" + ids[0]).strip().splitlines()
    h = t[0].split(",")
    for d in t[1:]:
        v = dict(zip(h, d.split(",")))
        if v.get("Run") == luot:
            return int(v["spots"]), "NCBI"
    raise SystemExit("khong tim thay " + luot)


tep = sorted(p for p in (OUT / "ket_qua").glob("*.csv") if not p.stem.endswith(("_dieu_hoa", "_su_kien")))
R = pd.concat([pd.read_csv(f, dtype=str).iloc[:1] for f in tep], ignore_index=True)[["bo_gen", "luot", "nhom", "so_doc"]]
R["so_doc"] = R.so_doc.astype(int)
print(f"luot: {len(R)} | doc tu 590.000 tro len: {int((R.so_doc >= 590_000).sum())} | duoi 590.000: {int((R.so_doc < 590_000).sum())}")
N = R[R.so_doc < 590_000].copy()
kq = [so_doc_kho(l) for l in N.luot]
N["so_doc_kho"] = [k[0] for k in kq]; N["nguon"] = [k[1] for k in kq]
N["ti_le"] = (N.so_doc / N.so_doc_kho).round(4)
N["tep_het_that"] = (N.so_doc_kho < 600_000) & (N.so_doc >= 0.95 * N.so_doc_kho)
N.to_csv(OUT / "gw_so_doc_ena.csv", index=False)
print(N[["bo_gen", "luot", "nhom", "so_doc", "so_doc_kho", "nguon", "ti_le", "tep_het_that"]].to_string(index=False))
print(f"\nluot ngan vi tep het that: {int(N.tep_het_that.sum())}/{len(N)} | luot nghi bi cat: {int((~N.tep_het_that).sum())}")
