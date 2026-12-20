"""Dot HAG, buoc 1: lay MIC do that cua Salmonella (taxon 590) tu BV-BRC, kem serovar tung bo gen.

Chi de DEM KHA THI truoc khi chot truoc. Khong tinh ket qua nao cua mo hinh.

Hai bay da biet, xu ly ngay tai day:
  1. `genome_amr` tron MIC do that voi du doan XGBoost cua chinh BV-BRC. Loc
     `evidence = Laboratory Method` NGAY TRONG CAU TRUY VAN, va giu cot `evidence` trong tep ghi ra
     de buoc sau kiem lai duoc.
  2. Mot lan doc HTTP rong co the cat cut du lieu ma khong bao loi. Nen: hoi `numFound` truoc,
     phan trang co `sort(+id)` de thu tu on dinh, roi doi chieu so ban ghi DUY NHAT voi `numFound`.
     Lech la dung, khong ghi tep.

  /c/Python313/python.exe code/gr1_mic/hag_lay.py
"""
from pathlib import Path
import concurrent.futures as cf
import json
import sys
import time

import pandas as pd
import requests

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "results/mic_kiem_dinh_ngoai_20270221"
API = "https://www.bv-brc.org/api"
HJ = {"Accept": "application/json", "Content-Type": "application/x-www-form-urlencoded",
      "User-Agent": "research-script"}
HS = dict(HJ, Accept="application/solr+json")
Q_AMR = ("and(eq(taxon_id,590),eq(evidence,%22Laboratory%20Method%22),"
         "eq(measurement_unit,mg%2FL))")
F_AMR = ["id", "genome_id", "genome_name", "taxon_id", "antibiotic", "evidence", "measurement",
         "measurement_sign", "measurement_value", "measurement_unit", "laboratory_typing_method",
         "laboratory_typing_platform", "vendor", "testing_standard", "testing_standard_year",
         "resistant_phenotype", "source", "pmid"]
F_GEN = ["genome_id", "genome_name", "taxon_id", "species", "serovar", "mlst", "biosample_accession",
         "isolation_country", "geographic_group", "collection_year", "isolation_source", "host_name",
         "genome_status", "antimicrobial_resistance_evidence"]
TRANG = 25000


def post(ep, body, headers=HJ, tries=6):
    """POST co thu lai. Het luot thi NEM LOI, khong bao gio tra ve rong de che."""
    last = None
    for t in range(tries):
        try:
            r = requests.post(f"{API}/{ep}/", data=body, headers=headers, timeout=300)
            if r.status_code == 200:
                return r.json()
            last = f"HTTP {r.status_code}: {r.text[:120]}"
        except Exception as e:                            # noqa: BLE001
            last = f"{type(e).__name__}: {str(e)[:120]}"
        print(f"    thu lai {t + 1} {ep}: {last}", flush=True)
        time.sleep(3 + 5 * t)
    raise RuntimeError(f"het luot thu: {ep} {body[:100]} ({last})")


def dem(ep, q):
    js = post(ep, q + "&limit(1)", headers=HS)
    return int(js["response"]["numFound"])


def lay_amr():
    n = dem("genome_amr", Q_AMR)
    print(f"genome_amr numFound = {n}", flush=True)
    sel = "select(" + ",".join(F_AMR) + ")"
    offs = list(range(0, n, TRANG))

    def trang(off):
        js = post("genome_amr", f"{Q_AMR}&{sel}&sort(+id)&limit({TRANG},{off})")
        print(f"  trang {off}: {len(js)} dong", flush=True)
        return off, js

    rows = []
    with cf.ThreadPoolExecutor(max_workers=4) as ex:
        for off, js in sorted(ex.map(trang, offs)):
            ky_vong = min(TRANG, n - off)
            if len(js) != ky_vong:
                raise RuntimeError(f"trang {off}: {len(js)} dong, ky vong {ky_vong}")
            rows += js
    A = pd.DataFrame(rows)
    for c in F_AMR:
        if c not in A.columns:
            A[c] = None
    A["pmid"] = A["pmid"].map(lambda v: ";".join(map(str, v)) if isinstance(v, list) else v)
    A = A[F_AMR]
    if A["id"].nunique() != n or len(A) != n:
        raise RuntimeError(f"so ban ghi duy nhat {A['id'].nunique()} / {len(A)} khac numFound {n}")
    sai = A[A.evidence != "Laboratory Method"]
    if len(sai):
        raise RuntimeError(f"{len(sai)} ban ghi khong phai Laboratory Method lot vao")
    return A, n


def lay_genome(gids):
    sel = "select(" + ",".join(F_GEN) + ")"
    lo = [gids[i:i + 40] for i in range(0, len(gids), 40)]

    def mot(b):
        js = post("genome", f"in(genome_id,({','.join(b)}))&{sel}&limit(100)")
        return b, js

    rows, thieu = [], []
    with cf.ThreadPoolExecutor(max_workers=4) as ex:
        for k, (b, js) in enumerate(ex.map(mot, lo)):
            got = {d["genome_id"] for d in js}
            thieu += [g for g in b if g not in got]
            rows += js
            if k % 25 == 0:
                print(f"  genome lo {k}/{len(lo)}: {len(rows)} dong, thieu {len(thieu)}", flush=True)
    G = pd.DataFrame(rows)
    for c in F_GEN:
        if c not in G.columns:
            G[c] = None
    G = G[F_GEN].drop_duplicates("genome_id")
    return G, thieu


def main():
    sys.stdout.reconfigure(encoding="utf-8")
    OUT.mkdir(parents=True, exist_ok=True)
    t0 = time.time()
    f_amr = OUT / "hag_amr_lab_raw.csv"
    if f_amr.exists():
        A = pd.read_csv(f_amr, dtype=str)
        print(f"da co {f_amr.name}: {len(A)} dong", flush=True)
    else:
        A, n = lay_amr()
        A.to_csv(f_amr, index=False)
        print(f"ghi {f_amr.name}: {len(A)} dong = numFound {n} ({time.time() - t0:.0f}s)", flush=True)
    gids = sorted(A.genome_id.astype(str).unique())
    print(f"bo gen co MIC do that mg/L: {len(gids)}", flush=True)
    G, thieu = lay_genome(gids)
    G.to_csv(OUT / "hag_genome_meta.csv", index=False)
    (OUT / "hag_genome_thieu.json").write_text(json.dumps(thieu))
    print(f"ghi hag_genome_meta.csv: {len(G)} bo gen, thieu {len(thieu)} ({time.time() - t0:.0f}s)",
          flush=True)


if __name__ == "__main__":
    main()
