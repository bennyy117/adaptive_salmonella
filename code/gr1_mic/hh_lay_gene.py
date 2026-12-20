"""Dot HH: lay chu giai gene mac phai va kieu trinh tu cho ba loai khac, de chay duoc du phep so mo hinh.

Dot HE moi lap lai duoc phan MOT THAM SO tren ba loai khac, vi chua co dac trung bo gen cho chung.
Tep nay lay hai thu tu BV-BRC:
  1. sp_gene, chi dong source = NDARO, tuc gene khang thu nhan, so sanh duoc voi phep goi kieu
     AMRFinderPlus. Luu y bay da ghi trong so: truong `gene` thuong RONG, phai doc ho gene ra tu `product`.
  2. mlst, de chia fold theo DONG thay vi ngau nhien, giong vai tro cua serovar o Salmonella.

Khong co du doan nao o day; day la buoc lay du lieu.

  /c/Python313/python.exe code/gr1_mic/hh_lay_gene.py --out results/mic_bon_loai_20270127
"""
from pathlib import Path
import argparse
import json
import re
import sys
import time
import urllib.request

ROOT = Path(__file__).resolve().parents[2]
UA = {"Accept": "application/json", "User-Agent": "research-script",
      "Content-Type": "application/x-www-form-urlencoded"}
LOAI = {"573": "Klebsiella pneumoniae", "562": "Escherichia coli", "287": "Pseudomonas aeruginosa"}
CU = ROOT / "results/mic_kiem_duyet_20270124"


def post(ep, body, tries=4):
    for t in range(tries):
        try:
            rq = urllib.request.Request(f"https://www.bv-brc.org/api/{ep}/", data=body.encode(), headers=UA)
            with urllib.request.urlopen(rq, timeout=240) as r:
                return json.loads(r.read().decode())
        except Exception as e:                       # noqa: BLE001
            print(f"    lai {t} {type(e).__name__} {str(e)[:70]}", flush=True)
            time.sleep(2 + 3 * t)
    return []


def bo_gen_can(tx):
    """Bo gen co MIC do that o thuoc dat quy tac rong cua dot HE."""
    sys.path.insert(0, str(ROOT / "code/gr1_mic"))
    import chay_hc as H
    import pandas as pd
    d = pd.DataFrame(json.loads((CU / f"he_mic_{tx}.json").read_text()))
    d["genome_id"] = d.genome_id.astype(str)
    d["v"] = pd.to_numeric(d.measurement.map(
        lambda x: (re.match(r"^(<=|>=|<|>|=)?\s*([0-9.]+)$", x.strip()).group(2)
                   if isinstance(x, str) and re.match(r"^(<=|>=|<|>|=)?\s*([0-9.]+)$", x.strip())
                   else None)), errors="coerce")
    d = d[d.v.notna() & (d.measurement_unit == "mg/L")]
    ok = [ab for ab, g in d.groupby("antibiotic")
          if g.genome_id.nunique() >= 300 and g.v.map(H.snap).nunique() >= 4]
    return sorted(d[d.antibiotic.isin(ok)].genome_id.unique()), ok


def main(args):
    sys.stdout.reconfigure(encoding="utf-8")
    out = Path(args.out)
    if not out.is_absolute():
        out = ROOT / out
    out.mkdir(parents=True, exist_ok=True)
    for tx, ten in LOAI.items():
        ids, thuoc = bo_gen_can(tx)
        (out / f"hh_thuoc_{tx}.json").write_text(json.dumps(thuoc))
        print(f"\n=== {ten}: {len(ids)} bo gen, {len(thuoc)} thuoc", flush=True)
        for nhan, ep, truy, cot in [
                ("gene", "sp_gene",
                 'and(in(genome_id,(%s)),eq(property,%%22Antibiotic%%20Resistance%%22),eq(source,NDARO))'
                 '&select(genome_id,gene,product)&limit(25000)',
                 None),
                ("mlst", "genome", 'in(genome_id,(%s))&select(genome_id,mlst,species)&limit(5000)', None)]:
            f = out / f"hh_{nhan}_{tx}.json"
            if f.exists():
                print(f"  {nhan}: da co", flush=True)
                continue
            rows, lo = [], 40 if nhan == "gene" else 200
            for i in range(0, len(ids), lo):
                rows += post(ep, truy % ",".join(ids[i:i + lo]))
                if (i // lo) % 25 == 0:
                    print(f"  {nhan}: {i + lo}/{len(ids)} bo gen, {len(rows)} dong", flush=True)
                    f.write_text(json.dumps(rows))
            f.write_text(json.dumps(rows))
            print(f"  {nhan}: xong, {len(rows)} dong", flush=True)


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", default="results/mic_bon_loai_20270127")
    main(ap.parse_args())
