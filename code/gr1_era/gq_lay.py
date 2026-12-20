"""Dot GQ: lay BioSample cua chin ung vien va doc tho cua hai ung vien manh nhat. SAU khi viet PREREGISTRATION_GQ.md.

  C:\\Python313\\python.exe -P code\\gr1_era\\gq_lay.py
"""
import datetime as dt
import json
import ssl
import sys
import time
import traceback
import urllib.parse
import urllib.request
from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "results/ung_vien_moi_20270113"
OUT.mkdir(exist_ok=True)
sys.path.insert(0, str(ROOT / "code/gr1_era"))
import doc_tho_kmer as D  # noqa: E402

CSDL = r"C:\Users\naryl\AppData\Local\Temp\claude\s\620942994165\scratchpad\csdl_amr"
LOG = open(OUT / "gq_lay_log.txt", "a", encoding="utf-8")


def log(*a):
    LOG.write(dt.datetime.now().strftime("%H:%M:%S ") + " ".join(str(x) for x in a) + "\n"); LOG.flush()


CTX = ssl.create_default_context(); CTX.verify_flags &= ~ssl.VERIFY_X509_STRICT


def tai(url, lan=5):
    for k in range(lan):
        try:
            return urllib.request.urlopen(urllib.request.Request(url, headers={"User-Agent": "research-script"}), timeout=300, context=CTX).read()
        except Exception as e:  # noqa: BLE001
            log("thu lai", k + 1, type(e).__name__, url[:80]); time.sleep(8 * (k + 1))
    return b""


UNG = ["590.12216", "590.12690", "590.13762", "590.15405", "590.15759", "590.16236", "590.16351", "590.16407", "590.17313"]
E = pd.read_csv(ROOT / "results/quet_csdl_20270103/gg_ban_ghi.csv", dtype=str).drop_duplicates("genome_id").set_index("genome_id")
C = pd.read_csv(ROOT / "results/lang_gieng_csdl_20270111/go_o_phan_biet.csv", dtype={"bo_gen": str, "lang_gieng": str})
rows = []
for g in UNG:
    if g not in E.index:
        log("khong co trong bang quet:", g); continue
    r = E.loc[g]
    lg = sorted(set(C[C.bo_gen == g].lang_gieng))
    rows.append(dict(bo_gen=g, luot=r.luot, biosample=r.biosample_accession, sv_ghi=r.sv, st=r.st, ss_bo_gen=r.ss,
                     du_an=r.bioproject_accession, hang_xom=";".join(lg)))
U = pd.DataFrame(rows)
U.to_csv(OUT / "gq_ung_vien.csv", index=False)
log(f"ung vien: {len(U)}")
f_bs = OUT / "gq_biosample.csv"
if not f_bs.exists():
    out = []
    for r in U.itertuples():
        if not isinstance(r.biosample, str) or not r.biosample:
            out.append(dict(bo_gen=r.bo_gen, biosample=None, xml=None)); continue
        x = tai("https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi?db=biosample&term="
                + urllib.parse.quote(r.biosample) + "&retmode=json")
        try:
            uid = json.loads(x)["esearchresult"]["idlist"][0]
        except Exception:  # noqa: BLE001
            out.append(dict(bo_gen=r.bo_gen, biosample=r.biosample, xml=None)); log("khong tim thay uid", r.biosample); continue
        xml = tai(f"https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=biosample&id={uid}&retmode=xml").decode("utf-8", "replace")
        out.append(dict(bo_gen=r.bo_gen, biosample=r.biosample, xml=xml))
        log(f"biosample {r.biosample}: {len(xml)} ky tu")
        time.sleep(0.5)
    pd.DataFrame(out).to_csv(f_bs, index=False)
log("xong BioSample")
# doc tho hai ung vien manh nhat theo so o phan biet
manh = C[C.bo_gen.isin(UNG)].groupby("bo_gen").size().sort_values(ascending=False)
hai = list(manh.index[:2])
log(f"hai ung vien manh nhat: {hai} (so o phan biet {manh.head(2).to_dict()})")
db = D.nap_csdl(CSDL)
for g in hai:
    f = OUT / f"gq_doc_tho_{g}.csv"
    if f.exists():
        continue
    luot = U[U.bo_gen == g].luot.iloc[0]
    j = tai(f"https://www.ebi.ac.uk/ena/portal/api/filereport?accession={luot}&result=read_run&fields=run_accession,fastq_ftp&format=json")
    try:
        ftp = json.loads(j)[0]["fastq_ftp"].split(";")[0]
    except Exception:  # noqa: BLE001
        log("khong co fastq cho", luot); continue
    log(f"doc tho {g} luot {luot}: bat dau")
    try:
        kq = D.dem_mot_run(ftp, db, toi_da=800_000)
        df, chuan = D.do_phu_tuong_doi(kq, db)
        df.insert(0, "bo_gen", g); df.insert(1, "luot", luot)
        df["so_doc_doc"] = kq["so_doc_doc"]; df["so_doc_dung"] = kq["so_doc_dung"]; df["chuan_mdsAB"] = chuan
        df.to_csv(f, index=False)
        log(f"doc tho {g}: xong, {kq['so_doc_dung']} doc dung, chuan mdsAB {chuan:.4f}")
    except Exception:  # noqa: BLE001
        log("loi doc tho", g, traceback.format_exc().splitlines()[-1])
log("XONG")
