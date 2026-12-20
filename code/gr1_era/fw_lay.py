"""Dem thu bon muoi mot: lay du lieu cho dot FW, FY, FZ SAU khi da viet PREREGISTRATION_FW_FZ.md. Chi lay va luu, khong phan tich.

  /c/Python313/python.exe -P code/gr1_era/fw_lay.py > results/lech_mot_20261229/fw_lay_console.txt
"""
import json
import ssl
import sys
import time
import urllib.parse
import urllib.request
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "results/lech_mot_20261229"
sys.path.insert(0, str(ROOT / "code/gr1_era"))
import doc_tho_kmer as D  # noqa: E402
import ft_ho_so as F      # noqa: E402

sys.stdout.reconfigure(encoding="utf-8")
CTX = ssl.create_default_context(); CTX.verify_flags &= ~ssl.VERIFY_X509_STRICT
UA = {"User-Agent": "research-script"}


def lay(url, accept="application/json", lan=6):
    for i in range(lan):
        try:
            req = urllib.request.Request(url, headers=dict(UA, Accept=accept))
            return urllib.request.urlopen(req, timeout=300, context=CTX).read().decode("utf-8")
        except Exception as e:  # noqa: BLE001
            print(f"  thu lai {i + 1}: {type(e).__name__} {str(e)[:80]}", flush=True)
            time.sleep(5 * (i + 1))
    raise RuntimeError("het lan thu: " + url[:100])


# 1. FW: metadata BV-BRC cua cua so 590.12870 toi 590.12930, va hai ban ghi cua FY3/FZ
ids = [f"590.{i}" for i in range(12870, 12931)] + ["590.12643"]
truong = ("genome_id,genome_name,serovar,collection_year,biosample_accession,sra_accession,bioproject_accession,assembly_accession,mlst,"
          "genome_status,genome_length,contigs,species,strain,date_inserted,sequencing_centers,isolation_source,host_name")
rows = json.loads(lay("https://www.bv-brc.org/api/genome/?" + f"in(genome_id,({','.join(ids)}))&select({truong})&limit(200)"))
M = pd.DataFrame(rows)
M.to_csv(OUT / "fw_bvbrc_meta.csv", index=False)
print(f"ban ghi BV-BRC tim thay trong cua so va hai ban ghi FY3: {len(M)} tren {len(ids)} so hieu")

# 2. FW: ho so k-mer cho ban ghi ngoai cohort (thu muc rieng)
coh = set(pd.read_csv(ROOT / "results/lech_ban_ghi_20261228/fu_da_so.csv", dtype={"bo_gen": str}).bo_gen)
F.HS = OUT / "ho_so_fw"; F.HS.mkdir(exist_ok=True)
can = [g for g in M.genome_id.astype(str) if g not in coh]
print(f"ban ghi ngoai cohort can tinh ho so: {len(can)}")
with ThreadPoolExecutor(max_workers=4) as ex:
    for bg, kq in ex.map(F.mot, can):
        print(f"  {bg}\t{kq}", flush=True)

# 3. FZ: k-mer day du cua hai ban lap rap khong phai Salmonella
def kmer_cua(seqs):
    kms = []
    for sq in seqs:
        code = D.MA[np.frombuffer(sq.upper().encode(), dtype=np.uint8)]
        bad = np.flatnonzero(code == 255); edges = np.concatenate([[-1], bad, [len(code)]])
        for a, b in zip(edges[:-1], edges[1:]):
            seg = code[a + 1:b]
            if len(seg) >= D.K:
                kms.append(D._kmer_chinh_tac(seg[None, :])[0])
    return np.unique(np.concatenate(kms)) if kms else np.zeros(0, dtype=np.uint64)


for bg in ("590.12643", "590.12896"):
    d = F.lay(bg)
    km = kmer_cua([c.get("sequence") or "" for c in d])
    np.save(OUT / f"fz_kmer_{bg}.npy", km)
    print(f"FZ {bg}: {len(d)} contig, {sum(len(c.get('sequence') or '') for c in d)} base, {len(km)} k-mer")

# 4. FZ: tham chieu E. coli, xac nhan ten ban ghi truoc
E = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/"
for acc in ("NC_000913.3", "CP009072.1"):
    s = json.loads(lay(E + f"esummary.fcgi?db=nuccore&id={acc}&retmode=json"))
    uid = [k for k in s["result"] if k != "uids"][0]
    print(f"tham chieu {acc}: {s['result'][uid]['title']} | do dai {s['result'][uid]['slen']}")
    fa = lay(E + f"efetch.fcgi?db=nuccore&id={acc}&rettype=fasta&retmode=text", accept="text/plain")
    sq = "".join(l.strip() for l in fa.splitlines() if not l.startswith(">"))
    km = kmer_cua([sq])
    np.save(OUT / f"fz_kmer_{acc}.npy", km)
    print(f"  {len(sq)} base, {len(km)} k-mer")
    time.sleep(1)

# 5. FY: BioSample NCBI va luot chay ENA cho ban ghi trong khoi va hai ban ghi FY3
BV = pd.read_csv(ROOT / "results/gr1_era_20261223/fm_bvbrc_meta.csv", dtype=str).drop_duplicates("genome_id").set_index("genome_id")
khoi = ["590.12893", "590.12895", "590.12896", "590.12899", "590.12900", "590.12901", "590.12902", "590.12903", "590.12643"]
bs_rows, run_rows = [], []
for g in khoi:
    bs = str(BV.at[g, "biosample_accession"]) if g in BV.index else ""
    sra = str(BV.at[g, "sra_accession"]) if g in BV.index else ""
    if bs and bs != "nan":
        x = lay(E + f"efetch.fcgi?db=biosample&id={bs}&retmode=xml", accept="text/xml")
        (OUT / "fy_biosample").mkdir(exist_ok=True)
        (OUT / "fy_biosample" / f"{bs}.xml").write_text(x, encoding="utf-8")
        bs_rows.append(dict(bo_gen=g, biosample=bs, xml_do_dai=len(x)))
        time.sleep(0.5)
    for r in [s for s in sra.replace(";", ",").split(",") if s and s != "nan"]:
        t = lay("https://www.ebi.ac.uk/ena/portal/api/filereport?" + urllib.parse.urlencode(dict(
            accession=r.strip(), result="read_run", format="tsv",
            fields="run_accession,sample_accession,secondary_sample_accession,library_name,run_alias,experiment_alias,sample_alias,experiment_title,study_accession,first_public,center_name")), accept="text/plain")
        lines = [l for l in t.splitlines() if l.strip()]
        if len(lines) > 1:
            h = lines[0].split("\t")
            for l in lines[1:]:
                run_rows.append(dict(zip(h, l.split("\t")), bo_gen=g, sra_trong_ban_ghi=r.strip()))
pd.DataFrame(bs_rows).to_csv(OUT / "fy_biosample.csv", index=False)
pd.DataFrame(run_rows).to_csv(OUT / "fy_ena_run.csv", index=False)
print(f"FY: BioSample lay duoc {len(bs_rows)}, luot chay ENA {len(run_rows)}")
print("XONG")
