"""Dot GA: lay 25 luot chay quanh luot chay cua moi ban ghi lech (27) va doi chung (100), SAU khi da viet PREREGISTRATION_GA_GB.md. Chi lay va luu.

  /c/Python313/python.exe -P code/gr1_era/ga_lay.py > results/xoay_20261230/ga_lay_console.txt
"""
import io
import re
import ssl
import sys
import time
import urllib.parse
import urllib.request
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "results/xoay_20261230"
sys.stdout.reconfigure(encoding="utf-8")
CTX = ssl.create_default_context(); CTX.verify_flags &= ~ssl.VERIFY_X509_STRICT
G = pd.read_csv(ROOT / "results/lech_ban_ghi_20261228/fu_da_so.csv", dtype={"bo_gen": str})
BV = pd.read_csv(ROOT / "results/gr1_era_20261223/fm_bvbrc_meta.csv", dtype=str).drop_duplicates("genome_id").set_index("genome_id")
G["sra"] = G.bo_gen.map(BV.sra_accession).fillna("")
BO = {"590.12893", "590.12895", "590.12896", "590.12899", "590.12900", "590.12901", "590.12902", "590.12903", "28901.8768"}
lech = G[G.lech_da_so & ~G.bo_gen.isin(BO)].copy(); lech["vai_tro"] = "lech"
du = G[~G.lech & ~G.lech_da_so & (G.sra != "") & (G.sra != "nan")]
rng = np.random.default_rng(2026)
dc = du.iloc[np.sort(rng.choice(len(du), 100, replace=False))].copy(); dc["vai_tro"] = "doi_chung"
V = pd.concat([lech, dc])
print(f"ban ghi lech ngoai bo 13 luot: {len(lech)} | doi chung: {len(dc)}")
THO = OUT / "ga_tho"; THO.mkdir(exist_ok=True)


def mot(r):
    f = THO / f"{r.bo_gen}.tsv"
    if f.exists():
        return r.bo_gen, "da co"
    run = re.split(r"[,; ]+", str(r.sra).strip())[0] if str(r.sra) not in ("", "nan") else ""
    m = re.match(r"^([A-Z]RR)(\d+)$", run)
    if not m:
        return r.bo_gen, f"khong co so SRA dung ({r.sra!r})"
    pre, n, w = m.group(1), int(m.group(2)), len(m.group(2))
    accs = [f"{pre}{str(k).zfill(w)}" for k in range(n - 12, n + 13) if k > 0]
    url = "https://www.ebi.ac.uk/ena/portal/api/search?" + urllib.parse.urlencode(dict(
        result="read_run", includeAccessions=",".join(accs), format="tsv", limit=0,
        fields="run_accession,study_accession,sample_accession,serovar,serotype,strain,scientific_name,library_name"))
    t = None
    for i in range(6):
        try:
            t = urllib.request.urlopen(urllib.request.Request(url, headers={"User-Agent": "research-script"}), timeout=300, context=CTX).read().decode()
            break
        except Exception as e:  # noqa: BLE001
            time.sleep(10 * (i + 1)); err = e
    if t is None:
        return r.bo_gen, f"LOI {type(err).__name__}"
    d = pd.read_csv(io.StringIO(t), sep="\t", dtype=str) if t.strip() else pd.DataFrame()
    d["bo_gen"] = r.bo_gen; d["vai_tro"] = r.vai_tro; d["luot_goc"] = run
    d.to_csv(f, sep="\t", index=False)
    return r.bo_gen, f"xong {len(d)} luot"


from concurrent.futures import ThreadPoolExecutor  # noqa: E402
with ThreadPoolExecutor(max_workers=4) as ex:
    for bg, kq in ex.map(mot, [r for _, r in V.iterrows()]):
        print(f"  {bg}\t{kq}", flush=True)
A = pd.concat([pd.read_csv(f, sep="\t", dtype=str) for f in sorted(THO.glob("*.tsv"))], ignore_index=True)
A.to_csv(OUT / "ga_lang_gieng.tsv", sep="\t", index=False)
print(f"luot chay lay duoc: {len(A)} cho {A.bo_gen.nunique()} ban ghi")
print("XONG")
